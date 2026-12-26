#include "entry_lines.hpp"

#include <algorithm>
#include <array>
#include <limits>

#include "bolt/core/for_all.hpp"
#include "bolt/core/query_counts.hpp"

namespace bolt::detail::tables {

    EntryLines::EntryLines(const TabledCell& cell, const Elements& elements, const Content& content,
                           const Places& places, const LineWalk& walk)
        : cell_(cell), elements_(elements), content_(content), places_(places), walk_(walk) {
        // Dense parallel bundles can share one projection. Keep large triangle sets
        // and sparse positions on the tree rather than scanning a mostly empty view.
        if (BOLT_RASTER_CONSTRUCTION && !elements_.later() && cell_.counts.l_d == 1 && !content_.members.empty() &&
            content_.members.size() <= 32) {
            project();
        }
    }

    Vec3 EntryLines::direction(int face, int square, int a, int b, int side) const {
        const Vec2 sq{(square % cell_.K + (a + DIRECTION_SHIFT.x) / side) / cell_.K,
                      (square / cell_.K + (b + DIRECTION_SHIFT.y) / side) / cell_.K};
        return face_square_direction(places_.face_frame(face), sq, false);
    }

    void EntryLines::project() {
        offsets_.resize(cell_.nin);
        views_.resize(cell_.geometry.faces.size() * cell_.K * cell_.K);
        for (int i = 0; i < cell_.nin; ++i) {
            const auto ref = cell_.entries.in_ref[i];
            const int face = cell_.entries.pieces[ref.piece].face;
            auto& view = views_[face * cell_.K * cell_.K + ref.square];
            offsets_[i] = view.size();
            for (const auto& pos : elements_.positions_of(i)) {
                view.push_back({cell_.geometry.faces[face].point(pos.st), {}, false, {}});
            }
        }
        for_all(views_.size(), 1, [&](std::size_t number) {
            const int k = static_cast<int>(number);
            auto& view = views_[k];
            if (view.size() < content_.members.size()) {
                view.clear();
                return;
            }
            const auto d = direction(k / (cell_.K * cell_.K), k % (cell_.K * cell_.K), 0, 0, cell_.counts.l_d);
            for (auto& s : view) {
                s.leaves = ray_exit(cell_.geometry, s.origin, d, s.exit);
            }
            content_.tree.raster_entries(d, view);
        });
        if (auto* counts = query_counts()) {
            auto bytes = offsets_.capacity() * sizeof(std::size_t) + views_.capacity() * sizeof(views_[0]);
            for (const auto& view : views_) {
                bytes += view.capacity() * sizeof(TriangleTree::EntrySample);
                for (const auto& sample : view) {
                    bytes += sample.hits.capacity() * sizeof(TriangleTree::Layers::value_type);
                }
            }
            counts->entry_capacity = std::max(counts->entry_capacity, static_cast<long long>(bytes));
        }
    }

    void EntryLines::follow(long i, Collector& c) const {
        const Real pi_over = PI / static_cast<Real>(cell_.K * cell_.K);
        const int side = elements_.directions_of(static_cast<int>(i));
        const EntryRef ref = cell_.entries.in_ref[static_cast<std::size_t>(i)];
        const EntryPiece& pc = cell_.entries.pieces[static_cast<std::size_t>(ref.piece)];
        const FaceGeometry& face = cell_.geometry.faces[static_cast<std::size_t>(pc.face)];
        const auto* view = views_.empty() ? nullptr : &views_[pc.face * cell_.K * cell_.K + ref.square];
        const auto& positions = elements_.positions_of(static_cast<int>(i));
        const bool paired = BOLT_RASTER_CONSTRUCTION && side == 1 && positions.size() == 2 && !content_.tree.empty();
        std::array<TriangleTree::Layers, 2> layers;
        std::array<RayExit, 2> exits;
        std::array<bool, 2> leaves_at{};
        std::vector<Crossing> crossings;
        for (std::size_t jpos = 0; jpos < positions.size(); ++jpos) {
            const Position2& pos = positions[jpos];
            const Vec3 q = face.point(pos.st);
            const int start_patch = cell_.patches.in_face_patch(ref.piece, pos.st);
            const int start_piece = start_patch >= 0 ? cell_.patches.in_face_piece(ref.piece, pos.st) : -1;
            for (int b = 0; b < side; ++b) {
                for (int a = 0; a < side; ++a) {
                    const Vec3 d = direction(pc.face, ref.square, a, b, side);
                    const Real w = pos.weight * pi_over / (static_cast<Real>(side) * side);
                    c.lines += 1;
                    const auto limit = [&](Vec3 origin, int j) {
                        leaves_at[j] = ray_exit(cell_.geometry, origin, d, exits[j]);
                        return leaves_at[j] ? std::max<Real>(exits[j].distance, 0)
                                            : std::numeric_limits<Real>::infinity();
                    };
                    const auto* sample = view && !view->empty() ? &(*view)[offsets_[i] + jpos] : nullptr;
                    // Consume layers in the scalar path's contribution order, including ties.
                    if (!sample && !paired) {
                        content_.tree.all_hits(q, d, limit(q, 0), &layers[0]);
                    } else if (!sample && jpos == 0) {
                        const Vec3 other = face.point(positions[1].st);
                        content_.tree.paired_hits({q, other}, d, {limit(q, 0), limit(other, 1)}, layers);
                    }
                    const auto j = paired ? jpos : 0;
                    const auto& hits = sample ? sample->hits : layers[j];
                    const RayExit& exit = sample ? sample->exit : exits[j];
                    const bool leaves = sample ? sample->leaves : leaves_at[j];
                    crossings.clear();
                    if (start_patch >= 0) {
                        crossings.push_back({0.0, start_piece, true});
                    }
                    for (const auto& [t, j] : hits) {
                        crossings.push_back({t, j, dot(d, cell_.pieces[static_cast<std::size_t>(j)].frame.m) < 0.0});
                    }
                    if (leaves) {
                        const int through = walk_.through_piece(exit, d);
                        if (through >= 0) {
                            crossings.push_back({exit.distance, through, false});
                        }
                    }
                    Line entering;
                    entering.start = Line::Start::ENTER;
                    entering.face = pc.face;
                    entering.st = pos.st;
                    entering.direction = d;
                    entering.key = static_cast<std::uint64_t>(i);

                    walk_.along(
                        c,
                        {End{Kind::IN, static_cast<int>(i)}, q, d, w, start_patch, &entering, leaves, exit, -1, 0, -1},
                        crossings);
                }
            }
        }
    }

}  // namespace bolt::detail::tables
