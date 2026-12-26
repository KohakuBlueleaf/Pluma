#include "bolt/backend/read/lights.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bin_draws.hpp"
#include "lookup_counts.hpp"
#include "own_shadow.hpp"
#include "visible_bin.hpp"

namespace bolt {

    using namespace light_maps;

    // Every shadow segment is inside conv(x, bin). Reject an enclosing ball only on a
    // strict separating axis; failure to prove separation returns to the original map.
    bool LightMaps::separated(const std::array<Vec3, 3>& bin, Vec3 x, ReadStats* stats) const {
        for (const auto& b : excluded_) {
            if (stats) {
                ++stats->support_bounds;
            }
            const Vec3 c = b.centre;
            const Real scale =
                b.radius + std::max({length(c - x), length(c - bin[0]), length(c - bin[1]), length(c - bin[2])});
            const Real radius = b.radius + numerics().gather_in_face * scale;
            const auto apart = [&](Vec3 axis) {
                // A triple-cross axis can have a subnormal squared norm even
                // while its projections are nonzero. Never certify in that case.
                const Real axis2 = dot(axis, axis);
                if (!std::isnormal(axis2)) {
                    return false;
                }
                const Real r = radius * std::sqrt(axis2);
                if (!std::isnormal(r)) {
                    return false;
                }
                if (dot(x - c, axis) < 0) {
                    axis = -1 * axis;
                }
                return dot(x - c, axis) > r && dot(bin[0] - c, axis) > r && dot(bin[1] - c, axis) > r &&
                       dot(bin[2] - c, axis) > r;
            };
            bool ok = apart(x - c) || apart(cross(bin[1] - bin[0], bin[2] - bin[0]));
            for (int j = 0; j < 3 && !ok; ++j) {
                const Vec3 edge = bin[j] - x;
                ok = apart(cross(edge, bin[(j + 1) % 3] - x)) || apart(cross(edge, cross(c - x, edge)));
            }
            if (!ok) {
                return false;
            }
        }
        return true;
    }

    Colour LightMaps::direct(int e, const Answer& a, Vec3 xw, Colour weight, std::uint64_t key, ReadStats* stats,
                             const SkyEvent* sky, const std::vector<int>* only) const {
        const UnifiedCell& E = carrier_.cell(e);
        Colour total{};
        if (!E.rays.kernel) {
            return total;
        }
        // One event took the sources' emission term by the maps (counted here, wherever the event is: a camera's or a
        // reader's).
        if (stats != nullptr) {
            stats->arrival_map += 1;
        }
        const bool formed =
            direct_.form == DirectForm::SHARE || direct_.form == DirectForm::MARCH || direct_.form == DirectForm::LINES;
        BinTally tally;
        // The mean of the draws of a clipped bin's term (the key `dq`): the first with the event's key, each other
        // with a key of its own, so that the draws are independent; one draw is the term as it always was.
        const auto averaged = [&](const auto& draw) -> Colour {
            Colour sum = draw(key);
            for (int j = 1; j < direct_.queries; ++j) {
                sum = sum + draw(mix64(key ^ (0x445241570000ULL + static_cast<std::uint64_t>(j))));
            }
            return direct_.queries == 1 ? sum : (Real(1) / static_cast<Real>(direct_.queries)) * sum;
        };
        // What the beams of this event share of the receiver's opaque triangles (7.2, local shadows).
        EventShadows shadows;
        for (const int s : only != nullptr ? *only : cells_) {
            const UnifiedCell& S = carrier_.cell(s);
            BinWork work;
            if (formed) {
                work.t.assign(S.source.pencils.size(), Colour{});
                work.have.assign(S.source.pencils.size(), 0);
            }
            for (std::size_t k = 0; k < S.source.pencils.size(); ++k) {
                const SourcePencil& sp = S.source.pencils[k];
                const auto& bin = bins_[static_cast<std::size_t>(s)][k];
                const bool finite = bin.shaped && sp.shape == SourcePencil::Shape::HEMISPHERE;
                const bool recover = finite && edge_ramp_ && direct_.form == DirectForm::RAMP;
                const Vec3 xl = S.placement.to_local(xw);
                Vec3 target;
                Colour radiance{};
                if (sp.shape == SourcePencil::Shape::PARALLEL) {
                    // The point beyond the scene's sphere along the direction the light comes
                    // from; the radiance the irradiance on a surface across the lines.
                    const Vec3 look = -1.0 * sp.axis;
                    target = xl + (2.0 * sp.radius + length(xl - sp.centre)) * look;
                    radiance = sp.strength;
                } else {
                    const Vec3 d = sp.origin - xl;
                    const Real r2 = dot(d, d);
                    if (!(r2 > 0.0) && !recover) {
                        continue;
                    }
                    Real law = 1.0;
                    if (sp.shape == SourcePencil::Shape::CONE && sp.law) {
                        law = sp.law(dot(sp.axis, (-1.0 / std::sqrt(r2)) * d));
                    } else if (sp.shape == SourcePencil::Shape::HEMISPHERE && r2 > 0) {
                        // The hemisphere about the axis to the horizon: nothing behind it.
                        const Real cosine = dot(sp.axis, (-1.0 / std::sqrt(r2)) * d);
                        law = cosine > 0.0 ? (sp.law ? sp.law(cosine) : cosine) : Real(0.0);
                    }
                    target = sp.origin;
                    radiance = r2 > 0 ? (law / r2) * sp.strength : Colour{};
                }
                const bool dark = radiance.x <= 0 && radiance.y <= 0 && radiance.z <= 0;
                if (dark) {
                    // The hemisphere is a contract; a zero of its angular law is not.
                    if (!recover || wholly_positive(bin.vertex, xw, S.placement.to_world_direction(sp.axis))) {
                        continue;
                    }
                }
                const Vec3 pw = S.placement.to_world(target);
                std::vector<LitPolygon> pieces;
                const auto& face = maps_[static_cast<std::size_t>(s)][k]->pencil.views.front();
                const std::size_t budget = static_cast<std::size_t>(face.width) * face.height;
                const bool clipped = finite && complete_support_ && edge_ramp_ && direct_.form == DirectForm::RAMP &&
                                     opaque_support_.size() + excluded_.size() <= budget &&
                                     lit_pieces(bin.vertex, xw, opaque_support_, budget, pieces, stats, support_boxes_);
                // Only the surviving convex polygons can see an omitted cell.
                // A rejected fragment invalidates the whole certificate; never
                // mix a partial moment with the original full-bin fallback.
                bool resolved = clipped;
                if (clipped && !pieces.empty() && !separated(bin.vertex, xw, stats)) {
                    std::size_t work = budget;
                    for (const auto& piece : pieces) {
                        for (std::size_t j = 2; j < piece.size(); ++j) {
                            if (excluded_.size() > work || !separated({piece[0], piece[j - 1], piece[j]}, xw, stats)) {
                                resolved = false;
                                break;
                            }
                            work -= excluded_.size();
                        }
                        if (!resolved) {
                            break;
                        }
                    }
                }
                if (stats && finite && edge_ramp_ && direct_.form == DirectForm::RAMP) {
                    ++stats->support_requests;
                    stats->support_success += resolved;
                }
                if (resolved && pieces.empty()) {
                    continue;
                }
                // Keep the moment of every nonzero side/channel. Only its complement
                // needs a sample; a response on the opposite side proves nothing.
                Colour missing[2]{};
                bool needs_draw = false;
                const Vec3 horizon = E.placement.to_world_direction(a.visibility.shading_normal);
                const auto integrate = [&](const Vec3* visible, int count) {
                    Colour integral{};
                    missing[0] = missing[1] = {};
                    needs_draw = false;
                    const auto& v = bin.vertex;
                    const Real area = 0.5 * length(cross(v[1] - v[0], v[2] - v[0]));
                    const Vec3 axis = S.placement.to_world_direction(sp.axis);
                    const Vec3 normal = E.placement.to_world_direction(a.visibility.shading_normal);
                    if (!(area > 0)) {
                        throw std::invalid_argument("LightMaps: degenerate finite emitter bin");
                    }
                    const int sides = length(normal) > 0 ? 2 : 1;
                    for (int side = 0; side < sides; ++side) {
                        const Vec3 ns = side == 0 ? normal : -1 * normal;
                        Vec3 m{};
                        if (resolved) {
                            for (const LitPolygon& piece : pieces) {
                                for (std::size_t j = 2; j < piece.size(); ++j) {
                                    const Vec3 tri[] = {piece[0], piece[j - 1], piece[j]};
                                    m = m + bin_moment(tri, 3, xw, ns);
                                }
                            }
                        } else {
                            m = bin_moment(visible, count, xw, ns);
                        }
                        const Real measure = length(m);
                        Colour part{};
                        if (measure > 0 && !dark) {
                            const Vec3 d = (1 / measure) * m;
                            const Real cosine = -dot(axis, d);
                            if (cosine > 0) {
                                const Real law = sp.law ? sp.law(cosine) / cosine : Real(1);
                                const Toward toward{false, E.placement.to_local_direction(d)};
                                part = (measure * law / area) * sp.strength * E.rays.kernel(a.handle, toward).value;
                                integral = integral + part;
                            }
                        }
                        if (!recover || (part.x != 0 && part.y != 0 && part.z != 0)) {
                            continue;
                        }
                        if (sides == 2 && wholly_positive(v, xw, -1 * ns)) {
                            continue;
                        }
                        Colour rho{1, 1, 1};
                        if (E.abilities.has(Ability::ANALYTIC_KERNEL) && E.abilities.albedo) {
                            rho = E.abilities.albedo(a.handle);
                        }
                        const auto absent = [&](int ch) -> Real {
                            return part[ch] == 0 && sp.strength[ch] != 0 && weight[ch] != 0 && rho[ch] != 0;
                        };
                        missing[side] = {absent(0), absent(1), absent(2)};
                        const auto mask = missing[side];
                        needs_draw = needs_draw || mask.x != 0 || mask.y != 0 || mask.z != 0;
                    }
                    return integral;
                };
                const auto sample = [&](const Triangle3& triangle, Vec3 origin, Real share, std::uint64_t seed,
                                        bool query) -> Colour {
                    const Triangle3 v{triangle[0] - origin, triangle[1] - origin, triangle[2] - origin};
                    const AreaBase base = area_base(v);
                    const Vec3 axis = S.placement.to_world_direction(sp.axis);
                    // A pair is the smallest choice that lets the actual kernel
                    // steer a single visibility query. Tags separate all draws.
                    constexpr std::uint64_t tag = 0x4152454100ULL;
                    Colour values[2]{};
                    Vec3 points[2];
                    for (int i = 0; i < 2; ++i) {
                        const auto at = tag + 3 * i;
                        const auto draw =
                            area_point(v, base, keyed_uniform(seed, s, k, at), keyed_uniform(seed, s, k, at + 1),
                                       keyed_uniform(seed, s, k, at + 2));
                        const Vec3 y = xw + draw.delta;
                        points[i] = y;
                        const Vec3 delta = y - xw;
                        const Real r2 = dot(delta, delta);
                        if (!(r2 > 0)) {
                            continue;
                        }
                        const Real cosine = -dot(axis, (1 / std::sqrt(r2)) * delta);
                        if (!(cosine > 0)) {
                            continue;
                        }
                        const Colour mask = resolved ? missing[dot(horizon, delta) < 0 ? 1 : 0] : Colour{1, 1, 1};
                        const Real law = sp.law ? sp.law(cosine) : cosine;
                        const Toward toward{true, E.placement.to_local(y)};
                        values[i] = (share * law / r2 / draw.relative_pdf) * (mask * sp.strength) *
                                    E.rays.kernel(a.handle, toward).value;
                    }
                    if (stats) {
                        stats->area_proposals += 2;
                        ++stats->area_accepted;  // one output per pair, including a zero pair
                    }
                    if (!query) {
                        return Real(0.5) * values[0] + Real(0.5) * values[1];
                    }
                    // Conditional on the pair, probabilities proportional to
                    // |weight * value| minimize the RGB second-moment bound for
                    // transmission in [0,1]. Divide by twice the probability:
                    // expectation is the mean of the two transmitted values.
                    const auto score = [&](Colour value) {
                        const Colour z = weight * value;
                        return std::hypot(z.x, z.y, z.z);
                    };
                    const Real first = score(values[0]), second = score(values[1]);
                    if (first == 0 && second == 0) {
                        return {};
                    }
                    const int small = first < second ? 0 : 1;
                    const Real ratio = std::min(first, second) / std::max(first, second);
                    // The key has a discrete uniform grid. Round the smaller
                    // probability up to whole grid points, and use that same
                    // probability in the denominator even for tiny lobes.
                    const Real step = std::numeric_limits<Real>::epsilon() / 2;
                    const Real p = std::ceil((ratio / (1 + ratio)) / step) * step;
                    const int chosen = keyed_uniform(seed, s, k, tag + 6) < p ? small : 1 - small;
                    const Real probability = chosen == small ? p : 1 - p;
                    const auto& map = *maps_[static_cast<std::size_t>(s)][k];
                    const int target_cell = map.origin_cell.empty() ? -1 : map.origin_cell.front();
                    ++tally.lines;
                    const Colour trans = general_transmittance(carrier_, e, xw, points[chosen], target_cell, seed);
                    return (Real(0.5) / probability) * values[chosen] * trans;
                };
                if (recover && !resolved) {
                    // A centre ray (or patch of such rays) does not certify a finite
                    // light bin. Integrate the unproven support with real connections.
                    ++tally.summed;
                    ++tally.undecided;
                    if (stats) {
                        ++stats->area_draws;
                    }
                    const auto clipped_draw = [&](std::uint64_t key) -> Colour {
                        // This certificate and the default cosine pencil are both required:
                        // an arbitrary BSDF or angular emission law need not have this moment.
                        if (clipped && excluded_.size() == 1 && !sp.law &&
                            E.abilities.has(Ability::DIFFUSE_SURFACE_POINT) && E.abilities.diffuse_point) {
                            const auto diffuse = E.abilities.diffuse_point(a.handle);
                            const Vec3 axis = S.placement.to_world_direction(sp.axis);
                            const auto& v = bin.vertex;
                            if (diffuse && wholly_positive(v, xw, -1 * axis)) {
                                const Vec3 n = E.placement.to_world_direction(diffuse->law_normal);
                                const auto& ball = excluded_.front();
                                const Vec3 d = ball.centre - xw;
                                const Real scale =
                                    std::max({length(d), length(v[0] - xw), length(v[1] - xw), length(v[2] - xw)});
                                const Real slack = numerics().gather_in_face * (scale + length(xw));
                                const Vec3 face = cross(v[1] - v[0], v[2] - v[0]);
                                const Real full = length(face);
                                const Real span =
                                    std::max({length(v[1] - v[0]), length(v[2] - v[0]), length(v[2] - v[1])});
                                const Real precision = std::sqrt(std::numeric_limits<Real>::epsilon());
                                const bool stable = std::isnormal(dot(face, face)) && span > 0 &&
                                                    full / span > precision * std::max(scale, length(xw)) &&
                                                    std::abs(dot(face, v[0] - xw)) > full * slack;
                                std::optional<ProjectedDraw> draw;
                                if (stable) {
                                    const auto planes = cone_planes(d, ball.radius, slack, axis);
                                    const Vec3 geometric = E.placement.to_world_direction(diffuse->geometric_normal);
                                    draw = projected_draw(pieces, xw, n, geometric, axis, key, s, k, budget, stats,
                                                          planes);
                                }
                                if (draw) {
                                    const auto& map = *maps_[static_cast<std::size_t>(s)][k];
                                    const int target = map.origin_cell.empty() ? -1 : map.origin_cell.front();
                                    ++tally.lines;
                                    const auto trans = general_transmittance(carrier_, e, xw, draw->point, target, key);
                                    const Colour flux = draw->clear * Colour{1, 1, 1} + draw->measure * trans;
                                    return (2 / (PI * full)) * sp.strength * diffuse->reflectance * flux;
                                }
                            }
                        }
                        AreaPartition clear, rest;
                        if (clipped && excluded_.size() == 1 &&
                            split_support(bin.vertex, xw, excluded_[0].centre, excluded_[0].radius, pieces, budget,
                                          clear, rest, stats)) {
                            const auto& p = clear.choose(keyed_uniform(key, s, k, 0x434c454152ULL));
                            const auto& q = rest.choose(keyed_uniform(key, s, k, 0x52455354ULL));
                            const auto lit = sample(p, {}, clear.area, mix64(key ^ 0x434c454152ULL), false);
                            if (stats) {
                                ++stats->area_splits;
                            }
                            return lit + sample(q, {}, rest.area, key, true);
                        }
                        return sample(bin.vertex, xw, 1, key, true);
                    };
                    total = total + weight * averaged(clipped_draw);
                    continue;
                }
                // Dark before the material (7.3): a sky beam is not a finite light and has no draw to make, so
                // where its centre is proven dark and no penumbra reaches it, its transmittance is 0.
                const int sky_beam = sky_index_[static_cast<std::size_t>(s)][k];
                if (sky_beam >= 0 && sky != nullptr && sky->present()) {
                    const SkyVerdict dark_verdict = sky_verdict(*sky, sky_beam);
                    if (dark_verdict.clear && dark_verdict.centre < 0) {
                        if (stats != nullptr) {
                            ++stats->own_shadow.dark_skipped;
                        }
                        continue;
                    }
                }
                Colour term = finite ? integrate(bin.vertex.data(), 3)
                                     : E.rays.kernel(a.handle, Toward{true, E.placement.to_local(pw)}).value * radiance;
                const auto residual = [&](std::uint64_t key) -> Colour {
                    if (!needs_draw) {
                        return {};
                    }
                    // Select a fan by area on proven support; otherwise use the
                    // original triangle, never the map's approximate half-plane.
                    const Triangle3* domain = &bin.vertex;
                    Triangle3 selected{};
                    Real share = 1;
                    if (resolved) {
                        const auto twice = [](Vec3 p, Vec3 q, Vec3 r) {
                            const auto n = cross(q - p, r - p);
                            return std::hypot(n.x, n.y, n.z);
                        };
                        Real area = 0;
                        std::uint64_t index = 0;
                        for (const auto& poly : pieces) {
                            for (std::size_t j = 2; j < poly.size(); ++j) {
                                const Real part = twice(poly[0], poly[j - 1], poly[j]);
                                if (!(part > 0)) {
                                    continue;
                                }
                                area += part;
                                if (keyed_uniform(key, s, k, 0x5a45524f0000ULL + index++) * area < part) {
                                    selected = {poly[0], poly[j - 1], poly[j]};
                                }
                            }
                        }
                        if (!(area > 0)) {
                            return {};
                        }
                        const auto& v = bin.vertex;
                        share = area / twice(v[0], v[1], v[2]);
                        domain = &selected;
                    }
                    if (stats) {
                        ++stats->area_draws;
                    }
                    return sample(*domain, xw, share, key, !resolved);
                };
                if (term.x <= 0.0 && term.y <= 0.0 && term.z <= 0.0) {
                    if (needs_draw) {
                        ++tally.summed;
                        total = total + weight * averaged(residual);
                    }
                    continue;
                }
                // A bin of an area lamp: its term is read (the form's share is taken below).
                const bool is_bin = bins_[static_cast<std::size_t>(s)][k].group >= 0;
                if (is_bin) {
                    ++tally.summed;
                }
                if (resolved) {
                    total = total + weight * (term + averaged(residual));
                    continue;
                }
                Colour transmittance;
                const PatchState state =
                    patch_split_ > 0 ? patch_state(s, k, e, a, xw, key, stats) : PatchState::UNKNOWN;
                if (state == PatchState::LIT) {
                    ++stats->patch_lit;
                    transmittance = {1.0, 1.0, 1.0};
                } else if (state == PatchState::SHADOW) {
                    ++stats->patch_shadow;
                    total = total + weight * averaged(residual);
                    continue;
                } else {
                    if (patch_split_ > 0) {
                        ++stats->patch_mixed;
                    }
                    if (formed && is_bin) {
                        transmittance = bin_transmittance(s, k, e, a, xw, key, stats, work, tally);
                    } else {
                        SkyVerdict verdict;
                        const int beam = sky_index_[static_cast<std::size_t>(s)][k];
                        if (beam >= 0) {
                            if (sky != nullptr && sky->present()) {
                                verdict = sky_verdict(*sky, beam);
                            }
                            if (stats != nullptr) {
                                ++stats->sky.asked;
                                stats->sky.asked_covered += sky != nullptr && sky->present();
                                stats->sky.asked_centre += verdict.centre != 0;
                                stats->sky.asked_clear += verdict.clear;
                                stats->sky.asked_both += verdict.centre != 0 && verdict.clear;
                            }
                        }
                        PencilLookupCounts counts;
                        transmittance = visibility(s, k, e, a, xw, key, &counts, stats, false, verdict, &shadows);
                        add_lookup(stats, counts);
                    }
                }
                if (needs_draw) {
                    total = total + weight * averaged(residual);
                }
                if (transmittance.x <= 0.0 && transmittance.y <= 0.0 && transmittance.z <= 0.0) {
                    continue;
                }
                total = total + weight * term * transmittance;
            }
        }
        if (stats != nullptr) {
            stats->bin_visibility += tally.lines;
        }
        if (tally.summed > 0) {
            tally_summed_ += tally.summed;
            tally_cut_ += tally.cut;
            tally_undecided_ += tally.undecided;
            tally_lines_ += tally.lines;
        }
        return total;
    }

}  // namespace bolt
