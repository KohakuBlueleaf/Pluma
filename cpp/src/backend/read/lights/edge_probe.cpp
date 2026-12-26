#include "bolt/backend/read/lights.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/numerics.hpp"

namespace bolt {

    // The edge of the map of pencil k of cell s as the point xw sees it (see EdgeProbe). The cells of
    // the view that holds the point are lit for it when what their line first meets is not nearer than
    // the point's plane (the receiver's, through the point with its normal; the point's own distance
    // where the plane is not usable), shadow when nearer. The edge is the boundary between a lit and
    // a shadow cell, half way between their centres: the nearest piece of it is found by rings from the
    // point's cell, the boundary's pieces near it are fitted by a straight line (the staircase of the
    // cells averages out), and the signed distance from the point to that line, in cells, is turned to
    // an angle at the point (the cell's angular size along the line's normal). The shadow cell next to
    // the nearest piece gives the blocker's distance d_b, AT THE EDGE; nothing of the point's own depth
    // or the receiver's enters the edge or the blocker, so both sides of an edge find the same one.
    LightMaps::EdgeProbe LightMaps::probe_edge(int s, std::size_t k, Vec3 xw, Vec3 normal) const {
        EdgeProbe out;
        const UnifiedCell& S = carrier_.cell(s);
        const SourcePencil& sp = S.source.pencils[k];
        const auto& fields = edges_[static_cast<std::size_t>(s)];
        if (k >= fields.size() || fields[k].empty() || !(sp.spacing > 0.0)) {
            return out;
        }
        const PencilMap& map = *maps_[static_cast<std::size_t>(s)][k];
        const Bin& bin = bins_[static_cast<std::size_t>(s)][k];
        const Numerics& num = numerics();
        const Real first = num.edge_first_order;
        const Real nearest_blocker = first * sp.spacing;
        if (!(nearest_blocker > 0.0)) {
            return out;
        }
        // The view that holds the point and its lattice coordinates.
        const std::size_t nv = map.pencil.views.size();
        std::size_t vw = nv;
        Real a = 0.0, b = 0.0;
        for (std::size_t q = 0; q < nv && vw == nv; ++q) {
            const PencilView& v = map.pencil.views[q];
            if (v.kind != PencilKind::PERSPECTIVE) {
                continue;
            }
            const Vec3 d = xw - v.origin;
            const Real f = dot(d, v.forward);
            if (!(f > 0.0)) {
                continue;
            }
            const Real qa = dot(d, v.ax) / (f * dot(v.ax, v.ax)), qb = dot(d, v.ay) / (f * dot(v.ay, v.ay));
            if (!v.in_face(qa, qb)) {
                continue;
            }
            const int i = static_cast<int>(std::floor(v.index_i(qa) + 0.5));
            const int j = static_cast<int>(std::floor(v.index_j(qb) + 0.5));
            if (i >= 0 && i < v.width && j >= 0 && j < v.height) {
                vw = q;
                a = qa;
                b = qb;
            }
        }
        if (vw == nv) {
            return out;
        }
        const PencilView& pv = map.pencil.views[vw];
        const EdgeField& f = fields[k][vw];
        const int w = pv.width, h = pv.height;
        const Real fi = pv.index_i(a), fj = pv.index_j(b);
        const int ci = std::clamp(static_cast<int>(std::floor(fi + 0.5)), 0, w - 1);
        const int cj = std::clamp(static_cast<int>(std::floor(fj + 0.5)), 0, h - 1);
        if (f.partner.empty() || f.partner[static_cast<std::size_t>(cj) * w + ci] < 0) {
            return out;
        }
        // The angular size of a step of the lattice in the direction (di, dj) of the index plane at the
        // point, and the unit vector of that angular displacement.
        const Vec3 direction = pv.forward + a * pv.ax + b * pv.ay;
        const Real direction_length = length(direction);
        const Vec3 unit = (1.0 / direction_length) * direction;
        const auto angular = [&](Real di, Real dj, Vec3* axis) -> Real {
            const Vec3 moved = (pv.step_a() * di) * pv.ax + (pv.step_b() * dj) * pv.ay;
            const Vec3 turned = moved - dot(moved, unit) * unit;
            const Real len = length(turned);
            if (axis != nullptr && len > 0.0) {
                *axis = (1.0 / len) * turned;
            }
            return len / direction_length;
        };
        const Real lambda_min = std::min(angular(1.0, 0.0, nullptr), angular(0.0, 1.0, nullptr));
        if (!(lambda_min > 0.0)) {
            return out;
        }
        // The half extent of the bin across (the farthest corner from its centre).
        const Vec3 centre = S.placement.to_world(sp.origin);
        Real extent = 0.5 * sp.spacing;
        if (bin.shaped) {
            extent = 0.0;
            for (const Vec3& vtx : bin.vertex) {
                extent = std::max(extent, length(vtx - centre));
            }
        }
        // The widest band any blocker the first-order law admits can have, in cells: a window of the
        // search. A change of any kind farther than it is no edge of this bin's.
        const int limit =
            std::min(static_cast<int>(std::ceil(extent / nearest_blocker / lambda_min)) + 2, std::max(w, h));
        const Real nearest = std::sqrt(static_cast<Real>(f.dx[static_cast<std::size_t>(cj) * w + ci]) *
                                           f.dx[static_cast<std::size_t>(cj) * w + ci] +
                                       static_cast<Real>(f.dy[static_cast<std::size_t>(cj) * w + ci]) *
                                           f.dy[static_cast<std::size_t>(cj) * w + ci]);
        if (nearest - 1.5 >= static_cast<Real>(limit)) {
            return out;
        }
        // Lit or shadow for the point.
        const Vec3 rel = xw - pv.origin;
        const Real depth_x = length(rel);
        const Real tol = numerics().edge_depth_tolerance * std::abs(depth_x);
        const Real rel_normal = dot(rel, normal);
        const auto plane_depth = [&](int x, int y) -> Real {
            const Real across_normal = dot(pv.direction(x, y), normal);
            return std::abs(across_normal) > num.edge_normal_usable ? rel_normal / across_normal : depth_x;
        };
        const auto lit_for = [&](int x, int y) { return map.at(vw, x, y).distance >= plane_depth(x, y) - tol; };
        // The nearest boundary piece: the pair of its lit and its shadow cell, and its nearest point.
        Real best = std::numeric_limits<Real>::infinity(), px = 0.0, py = 0.0;
        int lit_x = 0, lit_y = 0, dark_x = 0, dark_y = 0;
        for (int r = 0; r <= limit; ++r) {
            if (static_cast<Real>(r) - 1.5 > best) {
                break;
            }
            for (int oy = -r; oy <= r; ++oy) {
                const int y = cj + oy;
                if (y < 0 || y >= h) {
                    continue;
                }
                const bool edge_row = oy == -r || oy == r;
                for (int ox = -r; ox <= r; ox += (edge_row || r == 0) ? 1 : 2 * r) {
                    const int x = ci + ox;
                    if (x < 0 || x >= w) {
                        continue;
                    }
                    const bool here = lit_for(x, y);
                    for (int side = 0; side < 2; ++side) {
                        const int nx = x + (side == 0 ? 1 : 0), ny = y + (side == 1 ? 1 : 0);
                        if (nx >= w || ny >= h || lit_for(nx, ny) == here) {
                            continue;
                        }
                        // The nearest point of the boundary's piece (a unit segment half way between
                        // the two cells' centres) to the point (fi, fj).
                        const Real qx = side == 0 ? x + 0.5 : std::clamp<Real>(fi, x - 0.5, x + 0.5);
                        const Real qy = side == 0 ? std::clamp<Real>(fj, y - 0.5, y + 0.5) : y + 0.5;
                        const Real dist = std::hypot(fi - qx, fj - qy);
                        if (dist < best) {
                            best = dist;
                            px = qx;
                            py = qy;
                            lit_x = here ? x : nx;
                            lit_y = here ? y : ny;
                            dark_x = here ? nx : x;
                            dark_y = here ? ny : y;
                        }
                    }
                }
            }
        }
        if (!std::isfinite(best)) {
            return out;
        }
        // The straight line through the boundary pieces near the nearest one (total least squares of
        // their middles), its normal turned toward the lit cell; else the nearest piece's own axis.
        const Real axis_i = static_cast<Real>(lit_x - dark_x), axis_j = static_cast<Real>(lit_y - dark_y);
        Real ni = axis_i, nj = axis_j;
        Real across = (fi - 0.5 * (lit_x + dark_x)) * axis_i + (fj - 0.5 * (lit_y + dark_y)) * axis_j;
        {
            const int x_lo = std::max(0, static_cast<int>(std::floor(px - num.edge_fit_radius)) - 1);
            const int x_hi = std::min(w - 1, static_cast<int>(std::ceil(px + num.edge_fit_radius)) + 1);
            const int y_lo = std::max(0, static_cast<int>(std::floor(py - num.edge_fit_radius)) - 1);
            const int y_hi = std::min(h - 1, static_cast<int>(std::ceil(py + num.edge_fit_radius)) + 1);
            const auto each_piece = [&](const auto& visit) {
                for (int y = y_lo; y <= y_hi; ++y) {
                    for (int x = x_lo; x <= x_hi; ++x) {
                        const bool here = lit_for(x, y);
                        if (x + 1 < w && lit_for(x + 1, y) != here &&
                            std::hypot(x + 0.5 - px, static_cast<Real>(y) - py) <= num.edge_fit_radius) {
                            visit(x + 0.5, static_cast<Real>(y));
                        }
                        if (y + 1 < h && lit_for(x, y + 1) != here &&
                            std::hypot(static_cast<Real>(x) - px, y + 0.5 - py) <= num.edge_fit_radius) {
                            visit(static_cast<Real>(x), y + 0.5);
                        }
                    }
                }
            };
            long count = 0;
            Real sum_i = 0.0, sum_j = 0.0;
            each_piece([&](Real mi, Real mj) {
                ++count;
                sum_i += mi;
                sum_j += mj;
            });
            if (count >= 3) {
                const Real mean_i = sum_i / static_cast<Real>(count), mean_j = sum_j / static_cast<Real>(count);
                Real sii = 0.0, sij = 0.0, sjj = 0.0;
                each_piece([&](Real mi, Real mj) {
                    sii += (mi - mean_i) * (mi - mean_i);
                    sij += (mi - mean_i) * (mj - mean_j);
                    sjj += (mj - mean_j) * (mj - mean_j);
                });
                sii /= static_cast<Real>(count);
                sij /= static_cast<Real>(count);
                sjj /= static_cast<Real>(count);
                const Real spread = 0.5 * (sii + sjj) + std::hypot(0.5 * (sii - sjj), sij);
                const Real turn = 0.5 * std::atan2(2.0 * sij, sii - sjj);
                Real fit_i = -std::sin(turn), fit_j = std::cos(turn);
                const Real axis_length = std::hypot(axis_i, axis_j);
                if (dot(Vec2{fit_i, fit_j}, Vec2{axis_i, axis_j}) < 0.0) {
                    fit_i = -fit_i;
                    fit_j = -fit_j;
                }
                if (spread >= num.edge_fit_spread &&
                    dot(Vec2{fit_i, fit_j}, Vec2{axis_i, axis_j}) >= num.edge_fit_agree * axis_length) {
                    ni = fit_i;
                    nj = fit_j;
                    across = (fi - mean_i) * fit_i + (fj - mean_j) * fit_j;
                }
            }
        }
        // (the axis of a pair of neighbouring cells and the fitted normal are unit vectors)
        // THE EDGE'S IMAGE. The lattice index (i, j) goes to the angular displacement at the point by the
        // linear map J = [ja jb] (ja, jb the angular vectors of one step along i and along j, in the plane
        // across the point's direction). A tangent t of the edge in the index plane goes to J t; the
        // edge's NORMAL does not go to J n (a map that is not a similarity bends angles) but to the
        // inverse transpose, n' = J (J^T J)^{-1} n, the vector of the angular plane with J^T n' = n. Then
        //     n' . (J t) = (J^T n') . t = n . t = 0,
        // so n' is perpendicular to the image of the edge. The edge in the angular plane is the line
        // n' . phi = const; the signed distance of the point (phi = 0) from it is across / |n'| (the
        // distance across the lattice's cells, `across`, is n . (point - edge) in the index plane), and
        // the unit normal in the angular plane, lit side positive, is lit_ward = n' / |n'|. With J a
        // similarity of scale lambda, |n'| = 1 / lambda and this is across x lambda along J n.
        const Vec3 step_i = pv.step_a() * pv.ax, step_j = pv.step_b() * pv.ay;
        const Vec3 ja = (1.0 / direction_length) * (step_i - dot(step_i, unit) * unit);
        const Vec3 jb = (1.0 / direction_length) * (step_j - dot(step_j, unit) * unit);
        const Real g_aa = dot(ja, ja), g_ab = dot(ja, jb), g_bb = dot(jb, jb);
        const Real gram = g_aa * g_bb - g_ab * g_ab;
        const Real blocker = map.at(vw, dark_x, dark_y).distance;
        out.kind = EdgeProbe::Kind::UNDECIDED;
        if (!(gram > 0.0)) {
            return out;
        }
        const Vec3 image = (g_bb * ni - g_ab * nj) / gram * ja + (g_aa * nj - g_ab * ni) / gram * jb;
        const Real image_length = length(image);
        if (!(image_length > 0.0)) {
            return out;
        }
        const Vec3 lit_ward = (1.0 / image_length) * image;
        const Real lambda = 1.0 / image_length;
        if (!(lambda > 0.0) || !std::isfinite(blocker) || blocker < nearest_blocker || !(depth_x - blocker > tol)) {
            return out;
        }
        out.theta = across * lambda;  // across / |n'|
        out.lit_ward = lit_ward;
        out.blocker = blocker;
        out.kappa = 1.0 / blocker - 1.0 / depth_x;
        // THE BAND: the lamp point moved across the bin moves the edge by up to kappa x extent in angle.
        // Where the point is inside it, the cells along the normal through the point must change state
        // once (one edge); a second change within the band is a second edge (a slit, a thin blocker),
        // and a band that leaves the view is one the view cannot say.
        const Real band = out.kappa * extent / lambda;
        if (std::abs(across) < band + 1.0) {
            const int reach = std::min(static_cast<int>(std::ceil(band)) + 1, 2 * limit + 2);
            int changes = 0;
            bool before = false;
            for (int q = -reach; q <= reach; ++q) {
                const int x = static_cast<int>(std::floor(fi + q * ni + 0.5));
                const int y = static_cast<int>(std::floor(fj + q * nj + 0.5));
                if (x < 0 || x >= w || y < 0 || y >= h) {
                    return out;
                }
                const bool state = lit_for(x, y);
                if (q > -reach && state != before) {
                    ++changes;
                }
                before = state;
            }
            if (changes > 1) {
                return out;
            }
        }
        out.kind = EdgeProbe::Kind::EDGE;
        return out;
    }

}  // namespace bolt
