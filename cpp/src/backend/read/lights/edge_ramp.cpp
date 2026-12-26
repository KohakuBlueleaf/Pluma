#include "bolt/backend/read/lights.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>

#include "bolt/core/numerics.hpp"
#include "own_shadow.hpp"

namespace bolt {

    using namespace light_maps;

    namespace {

        // Linearized parallel pencil: a square footprint at the nearest shadow edge's
        // blocker depth. Find the nearest edge in the square's maximum norm, then
        // integrate all lit cells under the footprint, not just that edge's half-plane.
        // This remains a single-depth approximation when several blockers overlap.
        // The cells of the map it reads, by the ring search of the nearest change and by the integral over
        // the footprint, are added to the statistics when the call ends.
        struct EdgeReads {
            ReadStats* stats;
            long long search = 0, area = 0;
            bool searching = true;
            ~EdgeReads() {
                if (stats != nullptr) {
                    stats->edge_search_reads += search;
                    stats->edge_area_reads += area;
                }
            }
        };

        Real ramp_by_edge(const PencilMap& map, std::size_t vw, Real fi, Real fj, Real depth, Real cell_size,
                          Real width, Real nearest, bool point_lit, int w, int h, Vec3 xw, Vec3 normal,
                          const UnifiedCell& receiver, int receiver_id, const Answer& event, bool classify_only,
                          ReadStats* stats, EventShadows* shadows) {
            EdgeReads reads{stats};
            const PencilView& pv = map.pencil.views[vw];
            // The distance along the line of cell (x, y) to the receiver's PLANE (through the point,
            // with its normal): a cell whose first meeting is nearer than that is a blocker; the
            // receiver's own surface, tilted against the lines, is nearer in some cells and farther
            // in others and is not. Without a usable normal the plane is the point's depth.
            const Real across_normal = dot(pv.forward, normal);
            const bool planar = std::abs(across_normal) > numerics().edge_normal_usable;
            const auto plane_depth = [&](int x, int y) -> Real {
                if (!planar) {
                    return depth;
                }
                const Vec3 start = pv.start(x, y);
                return dot(xw - start, normal) / across_normal;
            };
            const Real tol = numerics().edge_depth_tolerance * std::abs(depth);
            if (!(cell_size > 0 && depth > 0 && width > 0)) {
                return -1.0;
            }
            const Real reach = Real(0.5) * depth * width;
            // The edge field stores Euclidean distances; include the corners.
            if ((nearest - 1.5) * cell_size >= std::sqrt(Real(2)) * reach) {
                return -1.0;
            }
            const int i = static_cast<int>(std::floor(fi + 0.5)), j = static_cast<int>(std::floor(fj + 0.5));
            const int limit = static_cast<int>(std::min(Real(std::max(w, h)), std::ceil(reach / cell_size) + 2));
            // The point's own cell must hold the state the point has (an unsure cell resolved by a
            // line against the map's meeting is not one continuous surface with its neighbours).
            if (i < 0 || i >= w || j < 0 || j >= h ||
                (map.at(vw, i, j).distance >= plane_depth(i, j) - tol) != point_lit) {
                return -1.0;
            }
            const auto lit_for = [&](int x, int y) {
                ++(reads.searching ? reads.search : reads.area);
                return map.at(vw, x, y).distance >= plane_depth(x, y) - tol;
            };
            Real best = std::numeric_limits<Real>::infinity(), best_blocker = 0.0;
            for (int r = 0; r <= limit; ++r) {
                if (static_cast<Real>(r) - 1.5 > best) {
                    break;
                }
                for (int oy = -r; oy <= r; ++oy) {
                    const int y = j + oy;
                    if (y < 0 || y >= h) {
                        continue;
                    }
                    const bool edge_row = oy == -r || oy == r;
                    for (int ox = -r; ox <= r; ox += (edge_row || r == 0) ? 1 : 2 * r) {
                        const int x = i + ox;
                        if (x < 0 || x >= w) {
                            continue;
                        }
                        const bool here = lit_for(x, y);
                        // The boundary with the right neighbour (vertical, at x + 1/2) and with the
                        // lower one (horizontal, at y + 1/2).
                        for (int side = 0; side < 2; ++side) {
                            const int nx = x + (side == 0 ? 1 : 0), ny = y + (side == 1 ? 1 : 0);
                            if (nx >= w || ny >= h) {
                                continue;
                            }
                            const bool other = lit_for(nx, ny);
                            if (other == here) {
                                continue;
                            }
                            // The distance from the point to the boundary's segment.
                            const Real bx = side == 0 ? x + 0.5 : x, by = side == 0 ? y : y + 0.5;
                            Real d1, d2;
                            if (side == 0) {
                                d1 = std::abs(fi - bx);
                                d2 = std::max<Real>(0.0, std::abs(fj - by) - 0.5);
                            } else {
                                d1 = std::abs(fj - by);
                                d2 = std::max<Real>(0.0, std::abs(fi - bx) - 0.5);
                            }
                            const Real dist = std::max(d1, d2);
                            if (dist < best) {
                                best = dist;
                                const int sx = here ? nx : x, sy = here ? ny : y;
                                best_blocker = plane_depth(sx, sy) - map.at(vw, sx, sy).distance;
                            }
                        }
                    }
                }
            }
            reads.searching = false;
            if (!std::isfinite(best)) {
                return -1.0;
            }
            const Real half = (Real(0.5) * best_blocker * width) / cell_size;
            // Outside the recorded footprint the map has no visibility samples.
            // Return the original point answer rather than renormalize a partial box.
            if (!(best < half && fi - half >= -0.5 && fj - half >= -0.5 && fi + half <= w - 0.5 &&
                  fj + half <= h - 0.5)) {
                return -1.0;
            }
            const auto overlap = [half](Real delta) {
                return std::max(Real(0), std::min(half, delta + Real(0.5)) - std::max(-half, delta - Real(0.5)));
            };
            const int x0 = std::max(0, static_cast<int>(std::floor(fi - half + 0.5)));
            const int x1 = std::min(w, static_cast<int>(std::ceil(fi + half + 0.5)));
            const int y0 = std::max(0, static_cast<int>(std::floor(fj - half + 0.5)));
            const int y1 = std::min(h, static_cast<int>(std::ceil(fj + half + 0.5)));
            Real lit = 0, area = 0;
            for (int y = y0; y < y1; ++y) {
                const Real dy = overlap(y - fj);
                Real row = 0, extent = 0;
                for (int x = x0; x < x1; ++x) {
                    const Real dx = overlap(x - fi);
                    extent += dx;
                    if (lit_for(x, y)) {
                        row += dx;
                    }
                }
                lit += row * dy;
                area += extent * dy;
            }
            const Real share = area > 0 ? lit / area : Real(-1);
            const auto& abilities = receiver.abilities;
            // A classification probe uses the patch centre, not event.point.
            // Leave it fractional so that the actual event is evaluated.
            if (classify_only || point_lit || map.at(vw, i, j).cell < 0 || !(share > 0 && share < 1) ||
                event.kind != Answer::Kind::EVENT || !abilities.has(Ability::LENDS_TRIANGLES) ||
                !abilities.has(Ability::PASSES_UNCHANGED) ||
                abilities.triangles.size() > static_cast<std::size_t>(w) * h) {
                return share;
            }
            OwnShadowCounts spare;
            OwnShadowCounts& counts = stats != nullptr ? stats->own_shadow : spare;
            ++counts.requests;
            ShadowMask mask;
            EventShadows own;
            local_shadows(receiver, pv, event, width, shadows != nullptr ? *shadows : own, mask, counts);
            if (mask.cones == 0) {
                return share;
            }
            ++counts.with_cones;
            counts.cones += mask.cones;
            // The mask's samples are the footprint's directions that the receiver's own triangles block. When
            // the map's first meeting is the receiver itself, the map has that layer in its share already: the
            // share is bounded by the part left open. Else the lit part of the blocked samples, the only ones
            // read in the map, is taken from the share.
            const bool same = map.at(vw, i, j).cell == receiver_id;
            int blocked = 0;
            for (int row = 0; row < MASK_SIDE; ++row) {
                const std::uint16_t bits = mask.rows[static_cast<std::size_t>(row)];
                if (same) {
                    blocked += std::popcount(bits);
                    continue;
                }
                const int y = std::clamp(
                    static_cast<int>(std::floor(fj + 2 * half * ShadowMask::sample_at(row) + Real(0.5))), 0, h - 1);
                for (std::uint16_t rest = bits; rest != 0; rest &= static_cast<std::uint16_t>(rest - 1)) {
                    const Real u = ShadowMask::sample_at(std::countr_zero(rest));
                    const int x = std::clamp(static_cast<int>(std::floor(fi + 2 * half * u + Real(0.5))), 0, w - 1);
                    ++counts.mask_reads;
                    blocked += lit_for(x, y);
                }
            }
            const Real taken = Real(blocked) / (MASK_SIDE * MASK_SIDE);
            if (same) {
                return std::min(share, 1 - taken);
            }
            // An area is not negative: the share is the exact integral over the map's squares and the part
            // taken is sampled at MASK_SIDE^2 places, so it can exceed the share (docs/implementation/read.md 7.2).
            if (taken > share) {
                ++counts.floored;
                counts.floor_excess.add(taken - share);
                return 0;
            }
            return share - taken;
        }

    }  // namespace

    // The share of the pencil's directions that see the point (1 lit, 0 shadow): the pencil's node
    // stands for a width of directions, and turning the direction by delta moves a shadow's edge on
    // the receiver by d_b delta (d_b the blocker's distance from the point), so a point at the signed
    // distance t from one axis-aligned edge sees clamp(1/2 + t / (d_b width), 0, 1) of the node.
    // For a parallel pencil, multiple edges instead divide the same footprint. The edge and the
    // blocker's depth are the map's: the nearest cell whose first meeting changes (the field of the
    // constructor), and its depth. Where no change is within the ramp, or the nearest change is not a
    // blocker of this point, the map's own answer.
    Real LightMaps::ramp(const std::vector<EdgeField>& fields, const PencilMap& map, const SourcePencil& sp, Vec3 xw,
                         Real t, int receiver, const Answer& event, bool classify_only, ReadStats* stats,
                         EventShadows* shadows) const {
        // The view that holds the point, its lattice cell, the point's distance along its line and
        // the length of one lattice cell in the units the width is given in: PARALLEL across the
        // lines (the width an angle, the blocker's depth multiplies it); a point's cube in angle at
        // the cell (the width a length on the emitter; the shift of the angular position of the
        // blocker's edge against the point's is spacing x (1 / d_b - 1 / d_x)).
        const bool parallel = sp.shape == SourcePencil::Shape::PARALLEL;
        std::size_t vw = fields.size();
        int i = 0, j = 0;
        Real depth = 0.0, cell_size = 0.0;
        for (std::size_t k = 0; k < fields.size() && vw == fields.size(); ++k) {
            const PencilView& v = map.pencil.views[k];
            if (parallel) {
                const Vec3 foot = xw - dot(xw - v.origin, v.forward) * v.forward - v.origin;
                const Real a = dot(foot, v.ax) / dot(v.ax, v.ax), b = dot(foot, v.ay) / dot(v.ay, v.ay);
                i = static_cast<int>(std::floor(v.index_i(a) + 0.5));
                j = static_cast<int>(std::floor(v.index_j(b) + 0.5));
                depth = dot(xw - v.origin, v.forward);
                cell_size = v.step_a() * length(v.ax);
            } else {
                const Vec3 d = xw - v.origin;
                const Real f = dot(d, v.forward);
                if (!(f > 0.0)) {
                    continue;
                }
                const Real a = dot(d, v.ax) / (f * dot(v.ax, v.ax)), b = dot(d, v.ay) / (f * dot(v.ay, v.ay));
                if (!v.in_face(a, b)) {
                    continue;
                }
                i = static_cast<int>(std::floor(v.index_i(a) + 0.5));
                j = static_cast<int>(std::floor(v.index_j(b) + 0.5));
                depth = length(d);
                // The angle one lattice cell spans at the point: its tangent-plane length over
                // 1 + the squared tangent-plane distance of the point.
                const Real ua = a * length(v.ax), ub = b * length(v.ay);
                cell_size = v.step_a() * length(v.ax) / (1.0 + ua * ua + ub * ub);
            }
            if (i >= 0 && i < v.width && j >= 0 && j < v.height) {
                vw = k;
            }
        }
        if (vw == fields.size()) {
            return t;
        }
        const EdgeField& f = fields[vw];
        if (parallel) {
            const PencilView& pv = map.pencil.views[vw];
            const Vec3 foot = xw - dot(xw - pv.origin, pv.forward) * pv.forward - pv.origin;
            const Real fi = pv.index_i(dot(foot, pv.ax) / dot(pv.ax, pv.ax));
            const Real fj = pv.index_j(dot(foot, pv.ay) / dot(pv.ay, pv.ay));
            const std::size_t at0 = static_cast<std::size_t>(j) * f.width + i;
            if (f.partner[at0] < 0) {
                return t;
            }
            const Real nearest =
                std::sqrt(static_cast<Real>(f.dx[at0]) * f.dx[at0] + static_cast<Real>(f.dy[at0]) * f.dy[at0]);
            const UnifiedCell& cell = carrier_.cell(receiver);
            const Vec3 normal = cell.placement.to_world_direction(event.visibility.geometric_normal);
            const Real share = ramp_by_edge(map, vw, fi, fj, depth, cell_size, sp.width, nearest, t > 0.5, f.width,
                                            f.height, xw, normal, cell, receiver, event, classify_only, stats, shadows);
            return share < 0.0 ? t : share;
        }
        const std::size_t at = static_cast<std::size_t>(j) * f.width + i;
        if (f.partner[at] < 0) {
            return t;
        }
        const Real tol = numerics().edge_depth_tolerance * std::abs(depth);
        const PencilHit& own = map.at(vw, i, j);
        const PencilView& view = map.pencil.views[vw];
        // The cell across the nearest change: the nearest source cell itself when its first
        // meeting differs from this cell's, else its partner.
        const int sx = i + f.dx[at], sy = j + f.dy[at];
        const PencilHit& at_src = map.at(vw, sx, sy);
        const bool src_differs = surface_changes(view, own, i, j, at_src, sx, sy);
        const PencilHit& across = src_differs ? at_src : map.at(vw, f.partner[at] % f.width, f.partner[at] / f.width);
        const Real cells = std::sqrt(static_cast<Real>(f.dx[at]) * f.dx[at] + static_cast<Real>(f.dy[at]) * f.dy[at]) +
                           (src_differs ? Real(-0.5) : Real(0.5));
        const Real away = std::max<Real>(0.0, cells) * cell_size;
        // The blocker: for a lit point the nearer first meeting across the change, for a shadowed
        // point its own cell's first meeting (the change must then be to a cell that is lit for it).
        const bool across_lit = across.distance >= depth - tol;
        Real blocker;
        if (t > 0.5) {
            if (across_lit) {
                return t;
            }
            blocker = across.distance;
        } else {
            if (!across_lit || own.distance >= depth - tol) {
                return t;
            }
            blocker = own.distance;
        }
        // First order holds while the blocker is farther from the point's origin than the patch the
        // point stands for is wide (numerics().edge_first_order spacings): a blocker nearer than that moves
        // its edge by more than the linear law covers, and the map's hard edge is kept.
        if (!parallel && blocker < numerics().edge_first_order * sp.spacing) {
            return t;
        }
        const Real span = parallel ? (depth - blocker) * sp.width : sp.spacing * (1.0 / blocker - 1.0 / depth);
        if (!(span > 0.0) || away >= 0.5 * span) {
            return t;
        }
        const Real signed_t = t > 0.5 ? away : -away;
        return std::clamp<Real>(0.5 + signed_t / span, 0.0, 1.0);
    }

}  // namespace bolt
