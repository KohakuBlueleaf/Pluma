#include "bolt/frontend/group/world_tree.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <numeric>

#include "bolt/core/numerics.hpp"

namespace bolt {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();
        // A node is parted until so many parts stand, for an open one leaves its others standing; what has fewer cells
        // than the least is no node, and its cells stand.
        constexpr std::size_t PARTS = 4, LEAST = 4;
        // So many cells that no plane parts are joined from below; more are halved first (the work grows with the
        // cube).
        constexpr std::size_t JOINED = 128;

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
                        if ((!cell.source.present() || cell.source.emit) && cell.rays.present()) {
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
                    put(divide(0, order_.size()), -1);
                }
                cells_.reserve(cells_.size() + nodes_.size());
                const std::size_t leaves = cells_.size();
                AlikeGroups alike;
                for (const Node& n : nodes_) {
                    std::vector<const UnifiedCell*> members;
                    for (const int c : n.members) {
                        members.push_back(&cells_[static_cast<std::size_t>(c)]);
                    }
                    const int number = static_cast<int>(cells_.size());
                    cells_.push_back(
                        group_when_asked(std::move(members), n.box.lo, n.box.hi, counts_, nullptr, &alike));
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
            // Cells that lie together, and the parts they fall into (none: a cell).
            struct Part {
                Box box;
                std::vector<int> cells, parts;
            };

            Real at(int c, int axis, bool high) const {
                const Box& b = boxes_[static_cast<std::size_t>(c)];
                return (high ? b.hi : b.lo)[axis];
            }

            // The box less the gap that two boxes which touch may overlap by.
            static bool reaches_into(const Box& box, const Box& other) {
                const Vec3 size = box.hi - box.lo, theirs = other.hi - other.lo;
                const Real pad =
                    numerics().shared_plane_gap * std::max({size.x, size.y, size.z, theirs.x, theirs.y, theirs.z});
                return Box{box.lo + pad * Vec3{1, 1, 1}, box.hi - pad * Vec3{1, 1, 1}}.touches(other);
            }
            // Whether the part can be a node: it has the cells, and no other cell reaches into its box; one may stand
            // against it.
            bool can_stand(const Part& part) const {
                if (part.cells.size() < LEAST) {
                    return false;
                }
                std::vector<char> mine(boxes_.size());
                for (const int c : part.cells) {
                    mine[static_cast<std::size_t>(c)] = 1;
                }
                return std::none_of(all_.begin(), all_.end(), [&](int c) {
                    return mine[static_cast<std::size_t>(c)] == 0 &&
                           reaches_into(part.box, boxes_[static_cast<std::size_t>(c)]);
                });
            }

            // Where planes across an axis part the cells: the most even of them; else the middle of the longest axis,
            // and `by_plane` is false.
            std::size_t parted(std::size_t begin, std::size_t end, const Box& box, bool* by_plane) {
                std::size_t best = 0, best_off = end - begin;
                int best_axis = -1;
                // (Of planes as even, one across the longer side, so that nodes stay compact.)
                const Vec3 size = box.hi - box.lo;
                std::array<int, 3> axes{0, 1, 2};
                std::stable_sort(axes.begin(), axes.end(), [&](int a, int b) { return size[a] > size[b]; });
                for (const int axis : axes) {
                    sort(begin, end, axis);
                    Real reach = -INF;
                    const Real pad = numerics().shared_plane_gap * std::max({size.x, size.y, size.z});
                    for (std::size_t k = begin; k + 1 < end; ++k) {
                        reach = std::max(reach, at(order_[k], axis, true));
                        const std::size_t left = k + 1 - begin, right = end - k - 1;
                        const std::size_t off = left > right ? left - right : right - left;
                        if (reach <= at(order_[k + 1], axis, false) + pad && off < best_off) {
                            best = k + 1;
                            best_off = off;
                            best_axis = axis;
                        }
                    }
                }
                *by_plane = best_axis >= 0;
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

            int add(Part part) {
                parts_.push_back(std::move(part));
                return static_cast<int>(parts_.size()) - 1;
            }
            Part part_of(const std::vector<int>& of) const {
                Part whole;
                for (const int k : of) {
                    const Part& p = parts_[static_cast<std::size_t>(k)];
                    whole.box.take(p.box);
                    whole.cells.insert(whole.cells.end(), p.cells.begin(), p.cells.end());
                }
                whole.parts = of;
                return whole;
            }

            // The cells of the range as a part, with its parts in turn.
            int divide(std::size_t begin, std::size_t end) {
                if (end - begin == 1) {
                    const int c = order_[begin];
                    return add({boxes_[static_cast<std::size_t>(c)], {c}, {}});
                }
                Box box;
                for (std::size_t k = begin; k < end; ++k) {
                    box.take(boxes_[static_cast<std::size_t>(order_[k])]);
                }
                bool by_plane = false;
                const std::size_t middle = parted(begin, end, box, &by_plane);
                if (!by_plane && end - begin <= JOINED) {
                    std::vector<int> cells;
                    for (std::size_t k = begin; k < end; ++k) {
                        cells.push_back(divide(k, k + 1));
                    }
                    return joined(std::move(cells));
                }
                const int left = divide(begin, middle), right = divide(middle, end);
                return add(part_of({left, right}));
            }

            // Two parts at a time become one, those with the smallest box about both that no other part reaches into.
            int joined(std::vector<int> of) {
                const auto box = [&](int k) -> const Box& { return parts_[static_cast<std::size_t>(k)].box; };
                struct Pair {
                    Real surface;
                    std::size_t a, b;
                };
                while (of.size() > 1) {
                    std::vector<Pair> pairs;
                    for (std::size_t a = 0; a < of.size(); ++a) {
                        for (std::size_t b = a + 1; b < of.size(); ++b) {
                            Box both = box(of[a]);
                            both.take(box(of[b]));
                            const Vec3 e = both.hi - both.lo;
                            pairs.push_back({e.x * e.y + e.y * e.z + e.z * e.x, a, b});
                        }
                    }
                    std::stable_sort(pairs.begin(), pairs.end(),
                                     [](const Pair& p, const Pair& q) { return p.surface < q.surface; });
                    const auto free = std::find_if(pairs.begin(), pairs.end(), [&](const Pair& p) {
                        Box both = box(of[p.a]);
                        both.take(box(of[p.b]));
                        for (std::size_t k = 0; k < of.size(); ++k) {
                            if (k != p.a && k != p.b && reaches_into(both, box(of[k]))) {
                                return false;
                            }
                        }
                        return true;
                    });
                    if (free == pairs.end()) {
                        break;
                    }
                    const int both = add(part_of({of[free->a], of[free->b]}));
                    of[free->a] = both;
                    of.erase(of.begin() + static_cast<std::ptrdiff_t>(free->b));
                }
                return of.size() == 1 ? of.front() : add(part_of(of));
            }

            // Makes a node of the part, or, where it cannot stand, of its parts.
            void put(int number, int parent) {
                const Part& part = parts_[static_cast<std::size_t>(number)];
                if (!can_stand(part)) {
                    for (const int p : part.parts) {
                        put(p, parent);
                    }
                    return;
                }
                nodes_.push_back({part.box, parent, part.cells});
                parent = static_cast<int>(nodes_.size()) - 1;
                // Its largest part falls into its own until there are enough.
                std::vector<int> stand = part.parts;
                const auto cells = [&](int k) { return parts_[static_cast<std::size_t>(k)].cells.size(); };
                while (stand.size() < PARTS) {
                    const auto widest =
                        std::max_element(stand.begin(), stand.end(), [&](int a, int b) { return cells(a) < cells(b); });
                    if (cells(*widest) < 2) {
                        break;
                    }
                    const std::vector<int> its = parts_[static_cast<std::size_t>(*widest)].parts;
                    stand.erase(widest);
                    stand.insert(stand.end(), its.begin(), its.end());
                }
                for (const int p : stand) {
                    put(p, parent);
                }
            }

            const GroupCounts counts_;
            std::vector<UnifiedCell>& cells_;
            std::vector<Box> boxes_;
            std::vector<int> all_, order_;
            std::vector<Part> parts_;
            std::vector<Node> nodes_;
            ScaleTree made_;
        };

    }  // namespace

    ScaleTree add_nodes(const GroupCounts& counts, std::vector<UnifiedCell>* cells) {
        return Maker(counts, cells).make();
    }

}  // namespace bolt
