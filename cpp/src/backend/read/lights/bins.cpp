#include "bolt/backend/read/lights.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/core/numerics.hpp"
#include "lookup_counts.hpp"

namespace bolt {

    using namespace light_maps;

    namespace {

        // The share of a triangle's area where the linear function with the values f0, f1, f2 at its
        // corners is positive (exact).
        Real positive_fraction(Real f0, Real f1, Real f2) {
            Real v[3] = {f0, f1, f2};
            std::sort(v, v + 3, [](Real p, Real q) { return p > q; });
            const Real a = v[0], b = v[1], c = v[2];
            if (!(a > 0.0)) {
                return 0.0;
            }
            if (c >= 0.0) {
                return 1.0;
            }
            if (b <= 0.0) {
                return a * a / ((a - b) * (a - c));
            }
            return 1.0 - c * c / ((a - c) * (b - c));
        }

        // A transmittance that is 0 or 1 in all three channels (an opaque answer).
        bool is_hard(const Colour& t) {
            return t.x == t.y && t.y == t.z && (t.x == 0.0 || t.x == 1.0);
        }

    }  // namespace

    const char* direct_form_name(DirectForm form) {
        switch (form) {
            case DirectForm::POINT:
                return "point";
            case DirectForm::RAMP:
                return "ramp";
            case DirectForm::SHARE:
                return "share";
            case DirectForm::MARCH:
                return "march";
            case DirectForm::LINES:
                return "lines";
        }
        return "ramp";
    }

    bool direct_form_from_name(const std::string& name, DirectForm* form) {
        for (const DirectForm f :
             {DirectForm::POINT, DirectForm::RAMP, DirectForm::SHARE, DirectForm::MARCH, DirectForm::LINES}) {
            if (name == direct_form_name(f)) {
                *form = f;
                return true;
            }
        }
        return false;
    }

    // The bins of a cell's pencils. An emitter group's pencils are the centres of the p^2 congruent
    // triangles of its piece's edge subdivision, in the generator's order: for i, for j with i + j < p,
    // the triangle "up" (i, j) (corners (i, j), (i + 1, j), (i, j + 1) in the lattice of the piece's
    // edge vectors divided by p) and, when i + j + 1 < p, the triangle "down" (i, j) (corners
    // (i + 1, j), (i, j + 1), (i + 1, j + 1)). Two triangles share an edge when they are up (i, j) and
    // down (i, j), down (i, j - 1) or down (i - 1, j). The lattice's vectors are read from the centres
    // of up (0, 0), up (1, 0), up (0, 1) (the centre of up (i, j) is the corner (i, j) plus a third of
    // each vector). A group whose count is not p^2 has bins with no triangle and no neighbour.
    void LightMaps::make_bins(const UnifiedCell& cell, std::vector<Bin>& out) {
        const std::vector<SourcePencil>& pencils = cell.source.pencils;
        out.assign(pencils.size(), Bin{});
        for (std::size_t gi = 0; gi < cell.source.emitter_groups.size(); ++gi) {
            const EmitterGroup& g = cell.source.emitter_groups[gi];
            if (g.count == 0 || g.first + g.count > pencils.size()) {
                continue;
            }
            for (std::size_t q = 0; q < g.count; ++q) {
                out[g.first + q].group = static_cast<int>(gi);
            }
            const int n = static_cast<int>(g.count);
            const int p = static_cast<int>(std::lround(std::sqrt(static_cast<Real>(n))));
            if (p < 1 || p * p != n) {
                continue;
            }
            std::vector<int> up(static_cast<std::size_t>(p) * p, -1), down(static_cast<std::size_t>(p) * p, -1);
            int next = 0;
            for (int i = 0; i < p; ++i) {
                for (int j = 0; i + j < p; ++j) {
                    up[static_cast<std::size_t>(i) * p + j] = next++;
                    if (i + j + 1 < p) {
                        down[static_cast<std::size_t>(i) * p + j] = next++;
                    }
                }
            }
            if (p == 1 && g.points) {
                const auto split = g.points(2);
                if (split.size() == 4) {
                    const Vec3 u = cell.placement.to_world_direction(2 * (split[3].origin - split[0].origin));
                    const Vec3 w = cell.placement.to_world_direction(2 * (split[2].origin - split[0].origin));
                    const Vec3 base = cell.placement.to_world(pencils[g.first].origin) - (1.0 / 3.0) * (u + w);
                    out[g.first].vertex = {base, base + u, base + w};
                    out[g.first].shaped = length(cross(u, w)) > 0;
                }
            }
            if (next != n || p < 2) {
                continue;
            }
            const auto world = [&](int local) {
                return cell.placement.to_world(pencils[g.first + static_cast<std::size_t>(local)].origin);
            };
            const Vec3 o00 = world(up[0]);
            const Vec3 u = world(up[static_cast<std::size_t>(p)]) - o00;
            const Vec3 w = world(up[1]) - o00;
            const Vec3 p0 = o00 - (1.0 / 3.0) * (u + w);
            const auto corner = [&](int i, int j) { return p0 + static_cast<Real>(i) * u + static_cast<Real>(j) * w; };
            const auto link = [&](int a, int b) {
                Bin& A = out[g.first + static_cast<std::size_t>(a)];
                Bin& B = out[g.first + static_cast<std::size_t>(b)];
                for (int& slot : A.neighbour) {
                    if (slot < 0) {
                        slot = static_cast<int>(g.first) + b;
                        break;
                    }
                }
                for (int& slot : B.neighbour) {
                    if (slot < 0) {
                        slot = static_cast<int>(g.first) + a;
                        break;
                    }
                }
            };
            for (int i = 0; i < p; ++i) {
                for (int j = 0; i + j < p; ++j) {
                    const int a = up[static_cast<std::size_t>(i) * p + j];
                    Bin& A = out[g.first + static_cast<std::size_t>(a)];
                    A.shaped = true;
                    A.vertex = {corner(i, j), corner(i + 1, j), corner(i, j + 1)};
                    if (i + j + 1 < p) {
                        const int d = down[static_cast<std::size_t>(i) * p + j];
                        Bin& D = out[g.first + static_cast<std::size_t>(d)];
                        D.shaped = true;
                        D.vertex = {corner(i + 1, j), corner(i, j + 1), corner(i + 1, j + 1)};
                        link(a, d);
                    }
                    if (j >= 1) {
                        link(a, down[static_cast<std::size_t>(i) * p + (j - 1)]);
                    }
                    if (i >= 1) {
                        link(a, down[static_cast<std::size_t>(i - 1) * p + j]);
                    }
                }
            }
        }
    }

    Colour LightMaps::centre_transmittance(int s, std::size_t q, int e, const Answer& a, Vec3 xw, std::uint64_t key,
                                           ReadStats* stats, BinWork& work) const {
        if (work.have[q]) {
            return work.t[q];
        }
        Colour t{};
        const PatchState state = patch_split_ > 0 ? patch_state(s, q, e, a, xw, key, stats) : PatchState::UNKNOWN;
        if (state == PatchState::LIT) {
            t = {1.0, 1.0, 1.0};
        } else if (state != PatchState::SHADOW) {
            PencilLookupCounts counts;
            t = visibility(s, q, e, a, xw, key, &counts, stats);
            add_lookup(stats, counts);
        }
        work.t[q] = t;
        work.have[q] = 1;
        return t;
    }

    // The m x m regular lines from the event's point to the bin's points (the centres of the m^2
    // congruent triangles of the bin's own edge subdivision, each the same area), each the general
    // path's transmittance of its segment as a connection takes it; the mean of them.
    Colour LightMaps::bin_lines(int s, std::size_t k, int e, Vec3 xw, std::uint64_t key, BinTally& tally) const {
        const Bin& bin = bins_[static_cast<std::size_t>(s)][k];
        if (!bin.shaped) {
            return {1.0, 1.0, 1.0};
        }
        const PencilMap& map = *maps_[static_cast<std::size_t>(s)][k];
        const int target_cell = map.origin_cell.empty() ? -1 : map.origin_cell.front();
        const int m = direct_.lines;
        const Vec3 e1 = bin.vertex[1] - bin.vertex[0], e2 = bin.vertex[2] - bin.vertex[0];
        Colour sum{};
        long count = 0;
        const auto send = [&](Real u, Real v) {
            const Vec3 target = bin.vertex[0] + (u / static_cast<Real>(m)) * e1 + (v / static_cast<Real>(m)) * e2;
            sum = sum + general_transmittance(carrier_, e, xw, target, target_cell, key);
            ++count;
        };
        for (int i = 0; i < m; ++i) {
            for (int j = 0; i + j < m; ++j) {
                send(i + 1.0 / 3.0, j + 1.0 / 3.0);
                if (i + j + 1 < m) {
                    send(i + 2.0 / 3.0, j + 2.0 / 3.0);
                }
            }
        }
        tally.lines += count;
        return (1.0 / static_cast<Real>(count)) * sum;
    }

    Colour LightMaps::bin_transmittance(int s, std::size_t k, int e, const Answer& a, Vec3 xw, std::uint64_t key,
                                        ReadStats* stats, BinWork& work, BinTally& tally) const {
        const Numerics& num = numerics();
        const UnifiedCell& S = carrier_.cell(s);
        const Bin& bin = bins_[static_cast<std::size_t>(s)][k];
        const Colour t0 = centre_transmittance(s, k, e, a, xw, key, stats, work);
        if (!is_hard(t0)) {
            return t0;
        }
        const bool seen0 = t0.x > 0.5;
        const Vec3 centre = S.placement.to_world(S.source.pencils[k].origin);
        const Vec3 normal = carrier_.cell(e).placement.to_world_direction(a.visibility.geometric_normal);
        // Whether a neighbouring bin's map disagrees with this one's about the point.
        const auto disagrees = [&]() {
            for (const int q : bin.neighbour) {
                if (q < 0) {
                    continue;
                }
                const Colour tq = centre_transmittance(s, static_cast<std::size_t>(q), e, a, xw, key, stats, work);
                if (is_hard(tq) && (tq.x > 0.5) != seen0) {
                    return true;
                }
            }
            return false;
        };
        // A bin resolved by lines, in every form alike (the form `lines` and the undecided bins of the
        // others): counted undecided, its lines counted, and cut when the share that arrives is
        // fractional. A bin with no triangle keeps its centre.
        const auto by_lines = [&]() -> Colour {
            if (!bin.shaped) {
                return t0;
            }
            ++tally.undecided;
            const Colour mean = bin_lines(s, k, e, xw, key, tally);
            if (mean.x > 0.0 && mean.x < 1.0) {
                ++tally.cut;
            }
            return mean;
        };
        const auto share = [&](Real v) -> Colour {
            v = std::clamp<Real>(v, 0.0, 1.0);
            if (v > 0.0 && v < 1.0) {
                ++tally.cut;
            }
            return {v, v, v};
        };
        switch (direct_.form) {
            case DirectForm::SHARE: {
                const EdgeProbe pr = probe_edge(s, k, xw, normal);
                if (pr.kind == EdgeProbe::Kind::NONE) {
                    return t0;
                }
                if (pr.kind == EdgeProbe::Kind::UNDECIDED) {
                    return by_lines();
                }
                // The shadow edge on the bin's plane is the line (y - y_k) . n = -theta / kappa, n the
                // unit normal of the edge's image in the angular plane across the point's direction
                // (probe_edge: the inverse transpose of the lattice's map, n' . (J t) = 0 for a tangent t
                // of the edge, theta = across / |n'|). The lamp point moved by delta changes the angle of
                // the point from the edge by kappa n . delta (the point's direction turns by delta / d_x,
                // the blocker's by delta / d_b). The bin sees the point where that angle is positive.
                if (bin.shaped) {
                    const Real offset = pr.theta / pr.kappa;
                    return share(positive_fraction(dot(bin.vertex[0] - centre, pr.lit_ward) + offset,
                                                   dot(bin.vertex[1] - centre, pr.lit_ward) + offset,
                                                   dot(bin.vertex[2] - centre, pr.lit_ward) + offset));
                }
                // A bin of which only the spacing is known: a band of that width across the edge.
                return share(0.5 + pr.theta / (pr.kappa * S.source.pencils[k].spacing));
            }
            case DirectForm::MARCH: {
                if (!bin.shaped || !disagrees()) {
                    return t0;
                }
                const EdgeProbe pk = probe_edge(s, k, xw, normal);
                if (pk.kind != EdgeProbe::Kind::EDGE) {
                    return by_lines();
                }
                // Each centre's signed distance: positive where its map sees the point.
                const auto signed_angle = [](const EdgeProbe& p, bool seen) {
                    return seen ? std::abs(p.theta) : -std::abs(p.theta);
                };
                const Real here = signed_angle(pk, seen0);
                // The frame of the lamp's plane at the bin.
                const Vec3 b1 = normalize(bin.vertex[1] - bin.vertex[0]);
                const Vec3 rest = bin.vertex[2] - bin.vertex[0];
                const Vec3 b2 = normalize(rest - dot(rest, b1) * b1);
                // The linear field of the centres: the slope through the bin's centre and its
                // neighbours' (least squares, least norm where the neighbours do not span the plane).
                // The model has two unknowns (the gradient): it is fitted only from at least two
                // neighbours whose differences span the plane; with fewer it is not determined (a
                // minimum-norm slope knows one projection of the gradient and cannot keep an arbitrary
                // straight edge): the bin is undecided and goes to lines.
                Real mxx = 0.0, mxy = 0.0, myy = 0.0, rx = 0.0, ry = 0.0;
                int used = 0;
                for (const int q : bin.neighbour) {
                    if (q < 0) {
                        continue;
                    }
                    const std::size_t qi = static_cast<std::size_t>(q);
                    const Colour tq = centre_transmittance(s, qi, e, a, xw, key, stats, work);
                    if (!is_hard(tq)) {
                        continue;
                    }
                    const bool seen_q = tq.x > 0.5;
                    const EdgeProbe pq = probe_edge(s, qi, xw, normal);
                    if (pq.kind != EdgeProbe::Kind::EDGE) {
                        if (seen_q != seen0) {
                            return by_lines();
                        }
                        continue;
                    }
                    const Vec3 r = S.placement.to_world(S.source.pencils[qi].origin) - centre;
                    const Real dx = dot(r, b1), dy = dot(r, b2), dv = signed_angle(pq, seen_q) - here;
                    mxx += dx * dx;
                    mxy += dx * dy;
                    myy += dy * dy;
                    rx += dx * dv;
                    ry += dy * dv;
                    ++used;
                }
                const Real trace = mxx + myy;
                const Real det = mxx * myy - mxy * mxy;
                if (used < 2 || !(trace > 0.0) || !(det > num.march_singular * trace * trace)) {
                    return by_lines();
                }
                const Real gx = (myy * rx - mxy * ry) / det;
                const Real gy = (mxx * ry - mxy * rx) / det;
                const auto field = [&](const Vec3& corner) {
                    const Vec3 d = corner - centre;
                    return here + gx * dot(d, b1) + gy * dot(d, b2);
                };
                return share(positive_fraction(field(bin.vertex[0]), field(bin.vertex[1]), field(bin.vertex[2])));
            }
            case DirectForm::LINES: {
                if (!bin.shaped || !disagrees()) {
                    return t0;
                }
                return by_lines();
            }
            case DirectForm::POINT:
            case DirectForm::RAMP:
                break;
        }
        return t0;
    }

}  // namespace bolt
