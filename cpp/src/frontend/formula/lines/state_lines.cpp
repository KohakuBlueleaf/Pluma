#include "state_lines.hpp"

#include <algorithm>
#include <limits>
#include <utility>

#include "bolt/frontend/formula/formula_constants.hpp"

namespace bolt::detail::tables {

    using formula_constants::SELF_HIT;

    void StateLines::follow(long a, Collector& c) const {
        const int patch_index = cell_.patches.patch_of_arriving(static_cast<int>(a));
        const Patch& P = cell_.patches.patch(patch_index);
        const int l = cell_.patches.leaving_of(static_cast<int>(a));
        const int side = elements_.directions_of(cell_.nin + l);
        if (elements_.points_of(l) == 0) {
            return;
        }
        const Real measure = cell_.patches.state_measure(l);
        const int squares = P.uniform ? cell_.K * cell_.K : 1;
        const int own_square = static_cast<int>(a) - cell_.patches.arriving_first(patch_index);
        std::vector<std::pair<Real, int>> hits;
        std::vector<Crossing> crossings;
        const Real reach = cell_.geometry.reach();
        Real area = 0.0;
        for (const int fi : P.fragments) {
            const Fragment& fr = cell_.patches.fragments()[static_cast<std::size_t>(fi)];
            area += fragment_counts(P, fr) ? fr.area : Real(0.0);
        }
        const int points = elements_.points_of(l);
        Real before = 0.0;
        std::size_t next = 0;
        const Fragment* last = nullptr;
        for (int j = 0; j < points; ++j) {
            // The fragment the point's place on the cumulative area falls in.
            const Real target = (static_cast<Real>(j) + 0.5) / static_cast<Real>(points) * area;
            const Fragment* chosen = nullptr;
            for (; next < P.fragments.size(); ++next) {
                const Fragment& fr = cell_.patches.fragments()[static_cast<std::size_t>(P.fragments[next])];
                if (!fragment_counts(P, fr)) {
                    continue;
                }
                chosen = last = &fr;
                if (before + fr.area >= target) {
                    break;
                }
                before += fr.area;
            }
            if (chosen == nullptr) {
                chosen = last;  // rounding at the end of the area
            }
            if (chosen == nullptr) {
                continue;
            }
            const Fragment& fr = *chosen;
            const Piece& source_piece = cell_.pieces[static_cast<std::size_t>(fr.piece)];
            const Frame side_frame =
                P.side > 0 ? source_piece.frame
                           : Frame{source_piece.frame.t1, -1.0 * source_piece.frame.t2, -1.0 * source_piece.frame.m};
            const Vec3 q = fr.centroid;
            for (int k = 0; k < squares; ++k) {
                const int square = P.uniform ? k : own_square;
                const int iu = square % cell_.K, iv = square / cell_.K;
                for (int b = 0; b < side; ++b) {
                    for (int aa = 0; aa < side; ++aa) {
                        const Vec2 sq{(iu + (aa + DIRECTION_SHIFT.x) / side) / cell_.K,
                                      (iv + (b + DIRECTION_SHIFT.y) / side) / cell_.K};
                        const Vec3 d = face_square_direction(P.uniform ? side_frame : P.frame, sq, true);
                        const Real w = measure / static_cast<Real>(squares) / static_cast<Real>(points) /
                                       (static_cast<Real>(side) * side);
                        if (!(dot(d, side_frame.m) > 0.0)) {
                            c.sinks.push_back(
                                {source_of(cell_, End{Kind::LEAVE, l}), w, places_.leave_moment(l, q, d, w)});
                            c.below_weight += w;
                            continue;
                        }
                        c.lines += 1;
                        RayExit exit;
                        const bool leaves = ray_exit(cell_.geometry, q, d, exit);
                        const Real tmax =
                            leaves ? std::max<Real>(exit.distance, 0.0) : std::numeric_limits<Real>::infinity();
                        content_.tree.all_hits(q, d, tmax, &hits);
                        crossings.clear();
                        for (const auto& [t, j2] : hits) {
                            // THE SURFACE THE LINE STARTS ON cannot be met again: a piece is flat, and
                            // a line that leaves the plane of its piece never returns to it, nor to a
                            // piece of the same plane (another triangle of the face). A body's back is
                            // another piece (the facets of a ball are flat pieces: the line inside
                            // meets the OTHER facets), so excluding the plane excludes only what is
                            // impossible. In single precision the test finds such a piece at a
                            // rounding distance (1e-8 and the like), which no threshold of one value
                            // for both types separates; it is counted, and not a crossing.
                            if (cell_.pieces[static_cast<std::size_t>(j2)].plane ==
                                cell_.pieces[static_cast<std::size_t>(fr.piece)].plane) {
                                c.own_plane_hits += t > SELF_HIT * reach ? 1 : 0;
                                continue;
                            }
                            if (t <= SELF_HIT * reach) {
                                continue;  // another plane's surface at the point the line starts on
                                           // (a contact)
                            }
                            crossings.push_back(
                                {t, j2, dot(d, cell_.pieces[static_cast<std::size_t>(j2)].frame.m) < 0.0});
                        }
                        if (leaves) {
                            const int through = walk_.through_piece(exit, d);
                            if (through >= 0) {
                                crossings.push_back({exit.distance, through, false});
                            }
                        }
                        walk_.along(
                            c, {End{Kind::LEAVE, l}, q, d, w, -1, nullptr, leaves, exit, fr.piece, P.side, patch_index},
                            crossings);
                    }
                }
            }
        }
    }

}  // namespace bolt::detail::tables
