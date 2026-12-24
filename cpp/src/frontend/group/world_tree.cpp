#include "bolt/frontend/group/world_tree.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <numeric>

#include "bolt/core/numerics.hpp"

namespace bolt {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();
        // A node in another is at most this share of it by the longest side, half with some room; none has fewer cells
        // than the least.
        constexpr Real SMALLER = 0.55;
        constexpr std::size_t LEAST = 4;

        struct Box {
            Vec3 lo{INF, INF, INF}, hi{-INF, -INF, -INF};
            void take(const Box& b) {
                lo = {std::min(lo.x, b.lo.x), std::min(lo.y, b.lo.y), std::min(lo.z, b.lo.z)};
                hi = {std::max(hi.x, b.hi.x), std::max(hi.y, b.hi.y), std::max(hi.z, b.hi.z)};
            }
            bool touches(const Box& b) const {
                return lo.x <= b.hi.x && b.lo.x <= hi.x && lo.y <= b.hi.y && b.lo.y <= hi.y && lo.z <= b.hi.z &&
                       b.lo.z <= hi.z;
            }
        };

        class Maker {
        public:
            Maker(const GroupCounts& counts, std::vector<UnifiedCell>* cells) : counts_(counts), cells_(*cells) {
                for (std::size_t c = 0; c < cells_.size(); ++c) {
                    const UnifiedCell& cell = cells_[c];
                    Box b;
                    for (const FaceGeometry& face : cell.geometry.faces) {
                        for (const Vec2 st : face.polygon) {
                            const Vec3 p = cell.placement.to_world(face.point(st));
                            b.take({p, p});
                        }
                    }
                    boxes_.push_back(b);
                    if (cell.geometry.has_region()) {
                        all_.push_back(static_cast<int>(c));
                        if (!cell.source.present() && cell.rays.present()) {
                            order_.push_back(static_cast<int>(c));
                        }
                    }
                }
                made_.parent.assign(cells_.size(), -1);
                made_.node.assign(cells_.size(), 0);
            }

            // First which boxes make nodes, then the nodes: the cells may not move once one is pointed to.
            ScaleTree make() {
                if (!order_.empty()) {
                    divide(0, order_.size(), -1, INF);
                }
                cells_.reserve(cells_.size() + nodes_.size());
                const std::size_t leaves = cells_.size();
                for (const Node& n : nodes_) {
                    std::vector<const UnifiedCell*> members;
                    for (const int c : n.members) {
                        members.push_back(&cells_[static_cast<std::size_t>(c)]);
                    }
                    const int number = static_cast<int>(cells_.size());
                    cells_.push_back(group_when_asked(std::move(members), n.box.lo, n.box.hi, counts_, nullptr));
                    made_.node.push_back(1);
                    made_.parent.push_back(n.parent < 0 ? -1 : static_cast<int>(leaves) + n.parent);
                    // (A node comes after the one it lies in, so the last to name a cell is the nearest.)
                    for (const int c : n.members) {
                        made_.parent[static_cast<std::size_t>(c)] = number;
                    }
                }
                return std::move(made_);
            }

        private:
            struct Node {
                Box box;
                int parent = -1;
                std::vector<int> members;
            };

            Real at(int c, int axis, bool high) const {
                const Box& b = boxes_[static_cast<std::size_t>(c)];
                return (high ? b.hi : b.lo)[axis];
            }

            // Whether no cell but those of the range touches the box.
            bool alone(const Box& box, std::size_t begin, std::size_t end) {
                std::size_t touching = 0;
                const Vec3 mine = box.hi - box.lo;
                for (const int c : all_) {
                    // (Wider than the interface's own test, by which two faces share a part: a node that opens then
                    // changes no neighbour's entries.)
                    const Box& other = boxes_[static_cast<std::size_t>(c)];
                    const Vec3 theirs = other.hi - other.lo;
                    const Real pad = 4 * numerics().shared_plane_gap *
                                     std::max({mine.x, mine.y, mine.z, theirs.x, theirs.y, theirs.z});
                    touching += Box{box.lo - pad * Vec3{1, 1, 1}, box.hi + pad * Vec3{1, 1, 1}}.touches(other) ? 1 : 0;
                }
                return touching == end - begin;
            }

            // Where planes across an axis part the cells: the most even of them; else the middle of the longest axis.
            std::size_t parted(std::size_t begin, std::size_t end, const Box& box) {
                std::size_t best = 0, best_off = end - begin;
                int best_axis = -1;
                // (Of planes as even, one across the longer side, so that nodes stay compact.)
                const Vec3 size = box.hi - box.lo;
                std::array<int, 3> axes{0, 1, 2};
                std::stable_sort(axes.begin(), axes.end(), [&](int a, int b) { return size[a] > size[b]; });
                for (const int axis : axes) {
                    sort(begin, end, axis);
                    Real reach = -INF;
                    for (std::size_t k = begin; k + 1 < end; ++k) {
                        reach = std::max(reach, at(order_[k], axis, true));
                        const std::size_t left = k + 1 - begin, right = end - k - 1;
                        const std::size_t off = left > right ? left - right : right - left;
                        if (reach < at(order_[k + 1], axis, false) && off < best_off) {
                            best = k + 1;
                            best_off = off;
                            best_axis = axis;
                        }
                    }
                }
                if (best_axis >= 0) {
                    sort(begin, end, best_axis);
                    return best;
                }
                sort(begin, end, axes.front());
                return begin + (end - begin) / 2;
            }
            void sort(std::size_t begin, std::size_t end, int axis) {
                std::sort(order_.begin() + static_cast<std::ptrdiff_t>(begin),
                          order_.begin() + static_cast<std::ptrdiff_t>(end), [&](int a, int b) {
                              return std::pair(at(a, axis, false), a) < std::pair(at(b, axis, false), b);
                          });
            }

            void divide(std::size_t begin, std::size_t end, int parent, Real above) {
                const std::size_t count = end - begin;
                if (count < LEAST) {
                    return;
                }
                Box box;
                for (std::size_t k = begin; k < end; ++k) {
                    box.take(boxes_[static_cast<std::size_t>(order_[k])]);
                }
                const Vec3 d = box.hi - box.lo;
                const Real side = std::max({d.x, d.y, d.z});
                if (side <= SMALLER * above && alone(box, begin, end)) {
                    nodes_.push_back({box,
                                      parent,
                                      {order_.begin() + static_cast<std::ptrdiff_t>(begin),
                                       order_.begin() + static_cast<std::ptrdiff_t>(end)}});
                    parent = static_cast<int>(nodes_.size()) - 1;
                    above = side;
                }
                const std::size_t middle = parted(begin, end, box);
                divide(begin, middle, parent, above);
                divide(middle, end, parent, above);
            }

            const GroupCounts counts_;
            std::vector<UnifiedCell>& cells_;
            std::vector<Box> boxes_;
            std::vector<int> all_, order_;
            std::vector<Node> nodes_;
            ScaleTree made_;
        };

    }  // namespace

    ScaleTree add_nodes(const GroupCounts& counts, std::vector<UnifiedCell>* cells) {
        return Maker(counts, cells).make();
    }

}  // namespace bolt
