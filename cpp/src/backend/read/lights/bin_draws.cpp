#include "bin_draws.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"

namespace bolt::light_maps {

    namespace {

        // A single uniform grid cannot select every positive sliver. Compare successive
        // blocks of the binary expansion only when the current block straddles p.
        bool projected_pick(Real p, std::uint64_t seed, int s, std::size_t k, std::uint64_t purpose) {
            constexpr int bits = std::numeric_limits<Real>::digits;
            while (p > 0) {
                const Real u = keyed_uniform(seed, s, k, purpose);
                if (u >= p) {
                    return false;
                }
                p = std::ldexp(p - u, bits);
                if (p >= 1) {
                    return true;
                }
                seed = mix64(seed);
            }
            return false;
        }

    }  // namespace

    bool split_support(const Triangle3& bin, Vec3 x, Vec3 centre, Real radius, const std::vector<LitPolygon>& pieces,
                       std::size_t budget, AreaPartition& clear, AreaPartition& rest, ReadStats* stats) {
        const Vec3 c = centre - x;
        const Real d = length(c);
        const Real scale = std::max({d, length(bin[0] - x), length(bin[1] - x), length(bin[2] - x)});
        // Include world endpoint rounding in the gap; otherwise a clear
        // interior sample can cross the tangent after x + delta rounds.
        const Real slack = numerics().gather_in_face * (scale + length(x));
        const Real enlarged = radius + 2 * slack;
        if (!(d > enlarged && slack > 0)) {
            return false;
        }
        const Vec3 axis = (1 / d) * c;
        const Vec3 middle = (Real(1) / 3) * ((bin[0] - x) + (bin[1] - x) + (bin[2] - x));
        const Vec3 ortho = middle - dot(middle, axis) * axis;
        const Real ratio = enlarged / d;
        if (!(length(ortho) > slack && ratio < 1)) {
            return false;
        }
        const Vec3 normal = std::sqrt(1 - ratio * ratio) * normalize(ortho) - ratio * axis;
        if (!(dot(c, normal) + (radius + slack) * length(normal) < 0)) {
            return false;
        }
        const Vec3 face = cross(bin[1] - bin[0], bin[2] - bin[0]);
        const Real full = length(face);
        // Do not change the proposal if a world-space visibility endpoint
        // cannot resolve even the shortest bin altitude. Clip relative to x.
        const Real span = std::max({length(bin[1] - bin[0]), length(bin[2] - bin[0]), length(bin[2] - bin[1])});
        const Real precision = std::sqrt(std::numeric_limits<Real>::epsilon());
        if (!(span > 0 && std::isnormal(dot(face, face)) && full / span > precision * std::max(scale, length(x)) &&
              std::abs(dot(face, bin[0] - x)) > full * slack)) {
            return false;
        }
        for (const auto& p : pieces) {
            LitPolygon relative;
            relative.reserve(p.size());
            for (Vec3 y : p) {
                relative.push_back(y - x);
            }
            if (stats) {
                stats->shadow_clip_edges += 2LL * p.size();
            }
            for (int side = 0; side < 2; ++side) {
                auto& part = side == 0 ? clear : rest;
                LitPolygon clipped(2 * p.size());
                const int n = clip_bin(relative.data(), static_cast<int>(p.size()), {},
                                       side == 0 ? normal : -1 * normal, 0, clipped.data());
                for (int i = 2; i < n; ++i) {
                    const Triangle3 tri{clipped[0], clipped[i - 1], clipped[i]};
                    const Vec3 cross_area = cross(tri[1] - tri[0], tri[2] - tri[0]);
                    const Real a = length(cross_area);
                    if (!(std::isnormal(dot(cross_area, cross_area)) &&
                          a > std::numeric_limits<Real>::epsilon() * full) ||
                        budget == 0) {
                        return false;
                    }
                    if (side == 0) {
                        for (Vec3 y : tri) {
                            if (!(dot(y - c, normal) > (radius + slack) * length(normal))) {
                                return false;
                            }
                        }
                    }
                    --budget;
                    part.area += a;
                    part.fan.push_back({tri, part.area});
                }
            }
        }
        if (!(clear.area > 0 && rest.area > 0 && clear.area + rest.area <= (1 + numerics().gather_in_face) * full)) {
            return false;
        }
        clear.area /= full;
        rest.area /= full;
        for (auto* part : {&clear, &rest}) {
            for (auto& t : part->fan) {
                t.end /= full;
            }
        }
        return true;
    }

    std::vector<Vec3> cone_planes(Vec3 c, Real radius, Real slack, Vec3 axis) {
        const Real d = length(c);
        const Real enlarged = radius + 2 * slack;
        if (!(d > enlarged && slack > 0)) {
            return {};
        }
        const Vec3 unit = (1 / d) * c;
        const Vec3 across = cross(unit, axis);
        if (!(length(across) > 0)) {
            return {};
        }
        const Vec3 u = normalize(across), v = cross(unit, u);
        const Real sine = enlarged / d;
        std::vector<Vec3> planes;
        // The two axes of the projected cross section and their bisectors.
        for (const Vec3 a : {u, v, u + v, u - v}) {
            for (const Real sign : {Real(-1), Real(1)}) {
                const Vec3 n = (sign * std::sqrt(1 - sine * sine)) * normalize(a) - sine * unit;
                if (dot(c, n) + (radius + slack) * length(n) < 0) {
                    planes.push_back(n);
                }
            }
        }
        return planes;
    }

    std::optional<ProjectedDraw> projected_draw(const std::vector<LitPolygon>& pieces, Vec3 x, Vec3 normal,
                                                Vec3 geometric, Vec3 axis, std::uint64_t key, int s, std::size_t k,
                                                std::size_t budget, ReadStats* stats, const std::vector<Vec3>& planes) {
        AreaPartition domain;
        Vec3 whole{}, moment{};
        Real height = std::numeric_limits<Real>::max();
        LitPolygon live, next;
        for (const auto& piece : pieces) {
            live.clear();
            for (Vec3 p : piece) {
                live.push_back(p - x);
            }
            const auto keep_positive = [&](Vec3 plane) {
                next.resize(2 * live.size());
                if (stats) {
                    stats->shadow_clip_edges += live.size();
                }
                next.resize(clip_bin(live.data(), static_cast<int>(live.size()), {}, plane, 0, next.data()));
                live.swap(next);
            };
            // Clip the domain itself, not just its moment. Both the clear complement
            // and the sampled fan must obey the diffuse point's two hemispheres.
            keep_positive(normal);
            if (geometric.x != normal.x || geometric.y != normal.y || geometric.z != normal.z) {
                keep_positive(geometric);
            }
            if (live.size() < 3) {
                continue;
            }
            for (std::size_t j = 2; j < live.size(); ++j) {
                const Triangle3 tri{live[0], live[j - 1], live[j]};
                whole = whole + bin_moment(tri.data(), 3, {}, normal);
            }
            for (Vec3 plane : planes) {
                if (live.size() < 3) {
                    break;
                }
                keep_positive(-1 * plane);
            }
            for (std::size_t j = 2; j < live.size(); ++j) {
                const Triangle3 tri{live[0], live[j - 1], live[j]};
                const Vec3 a = cross(tri[1] - tri[0], tri[2] - tri[0]);
                const Real area = std::hypot(a.x, a.y, a.z);
                if (!std::isnormal(area)) {
                    const auto same = [](Vec3 p, Vec3 q) { return p.x == q.x && p.y == q.y && p.z == q.z; };
                    if (same(tri[0], tri[1]) || same(tri[1], tri[2]) || same(tri[2], tri[0])) {
                        continue;
                    }
                    return std::nullopt;
                }
                domain.fan.push_back({tri, area});
                moment = moment + bin_moment(tri.data(), 3, {}, normal);
                for (Vec3 v : tri) {
                    height = std::min(height, -dot(axis, v));
                }
            }
        }
        const Real measure = dot(normal, moment), full = dot(normal, whole);
        if (!(full > 0 && std::isfinite(full))) {
            return std::nullopt;
        }
        if (domain.fan.empty()) {
            return std::nullopt;
        }
        if (!(std::isnormal(measure) && measure > 0 && height > 0 && full >= measure)) {
            return std::nullopt;
        }
        // Reservoir probabilities: introduce smaller fans last so that their
        // probability, not one minus their probability, is represented explicitly.
        std::sort(domain.fan.begin(), domain.fan.end(), [](const auto& a, const auto& b) { return a.end > b.end; });
        for (auto& fan : domain.fan) {
            domain.area += fan.end;
            fan.end /= domain.area;
            if (!(fan.end > 0)) {
                return std::nullopt;
            }
        }
        // The distance to the emitter plane bounds every distance from below.
        // Each attempt draws the whole domain anew. On exhaustion use the existing
        // independent full-support estimator, never a zero or the last rejected point.
        constexpr std::uint64_t tag = 0x50524f4a00000000ULL;
        for (std::size_t j = 0; j < budget; ++j) {
            const auto offset = tag + 4 * j;
            std::size_t index = domain.fan.size() - 1;
            const auto seed = mix64(key ^ offset);
            while (index > 0 && !projected_pick(domain.fan[index].end, seed, s, k, index)) {
                --index;
            }
            const auto& t = domain.fan[index].vertices;
            const Real u = std::sqrt(keyed_uniform(key, s, k, offset + 1));
            const Real v = keyed_uniform(key, s, k, offset + 2);
            const Vec3 delta = (1 - u) * t[0] + (u * (1 - v)) * t[1] + (u * v) * t[2];
            const Real r = length(delta);
            const Real ratio = height / r;
            const Real accept = (dot(normal, delta) / r) * ratio * ratio * ratio;
            if (stats) {
                ++stats->area_proposals;
            }
            const Vec3 point = x + delta;
            const Vec3 ray = point - x;
            if (dot(geometric, delta) > 0 && dot(normal, ray) > 0 && dot(geometric, ray) > 0 && dot(axis, ray) < 0 &&
                projected_pick(accept, key, s, k, offset + 3)) {
                if (stats) {
                    ++stats->area_accepted;
                }
                return ProjectedDraw{point, measure, full - measure};
            }
        }
        return std::nullopt;
    }

    bool wholly_positive(const Triangle3& vertices, Vec3 x, Vec3 axis) {
        return std::all_of(vertices.begin(), vertices.end(), [&](Vec3 v) {
            const Real scale = (length(v) + length(x)) * length(axis);
            return dot(axis, v - x) > 32 * std::numeric_limits<Real>::epsilon() * scale &&
                   scale >= std::numeric_limits<Real>::min();
        });
    }

    AreaBase area_base(const Triangle3& v) {
        AreaBase base{};
        Real low = 0;
        int a = 0, b = 1;
        for (int i = 0; i < 3; ++i) {
            const int j = (i + 1) % 3;
            const Real product = length(v[i]) * length(v[j]);
            if (!(product > 0)) {
                return {};
            }
            const Real cosine = dot(v[i], v[j]) / product;
            if (cosine < low) {
                low = cosine;
                a = i;
                b = j;
            }
        }
        const int c = 3 - a - b;
        const auto add = [&](Vec3 p, Vec3 q, Vec3 r, Real fraction) {
            const Vec3 distances{length(p), length(q), length(r)};
            if (!(distances.x > 0 && distances.y > 0 && distances.z > 0)) {
                return false;
            }
            const Vec3 inv{1 / distances.x, 1 / distances.y, 1 / distances.z};
            const Real lo = std::min({inv.x, inv.y, inv.z}), hi = std::max({inv.x, inv.y, inv.z});
            if (!(std::isnormal(lo * lo * lo) && std::isnormal(hi * hi * hi))) {
                return false;
            }
            const Real mass = fraction * inv.x * inv.y * inv.z;
            base.total += mass;
            base.pieces[base.count++] = {{inv.x * p, inv.y * q, inv.z * r}, inv, mass};
            return std::isnormal(mass) && std::isfinite(base.total);
        };
        if (low < 0) {
            const Vec3 axis = v[b] - v[a];
            if (dot(axis, v[c]) < 0) {
                std::swap(a, b);
            }
            const Real x = dot(axis, v[a]), y = dot(axis, v[b]), z = dot(axis, v[c]);
            const Real u = x / (x - y), w = x / (x - z);
            if (!(u > 0 && u < 1 && w > 0 && (w < 1 || z == 0))) {
                return {};
            }
            const Vec3 p = (1 - u) * v[a] + u * v[b], q = (1 - w) * v[a] + w * v[c];
            if (!add(v[a], p, q, u * w) || !add(p, v[b], v[c], 1 - u) || (w < 1 && !add(p, v[c], q, u * (1 - w)))) {
                return {};
            }
        } else if (!add(v[a], v[b], v[c], 1)) {
            return {};
        }
        // Fall back before drawing if a piece takes less than one ulp at unit mass.
        for (int j = 0; j < base.count; ++j) {
            if (base.pieces[j].mass / base.total < std::numeric_limits<Real>::epsilon()) {
                return {};
            }
        }
        return base;
    }

    AreaPoint area_point(const Triangle3& v, const AreaBase& base, Real pick, Real u, Real t) {
        const Real r = std::sqrt(u);
        const Vec3 b{1 - r, r * (1 - t), r * t};
        if (!base.count) {
            return {b.x * v[0] + b.y * v[1] + b.z * v[2], 1};
        }
        pick *= base.total;
        int j = 0;
        while (j + 1 < base.count && pick >= base.pieces[j].mass) {
            pick -= base.pieces[j++].mass;
        }
        const auto& p = base.pieces[j];
        const Vec3 z = b.x * p.direction[0] + b.y * p.direction[1] + b.z * p.direction[2];
        const Real d = dot(b, p.inverse);
        // Relative area Jacobian on the piece: prod(inv_i)/d^3. Its mass
        // includes both prod(inv_i) and the fraction of the triangle.
        return {(1 / d) * z, d * d * d / base.total};
    }

}  // namespace bolt::light_maps
