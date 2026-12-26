#include "event_ways.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

#include "one_surface.hpp"

namespace bolt::front {

    namespace {

        // The events halved along the widest side of their box again and again, down to LEAF of them.
        class Tree {
        public:
            explicit Tree(const std::vector<EventWay>& events) : events_(events), order_(events.size()) {
                std::iota(order_.begin(), order_.end(), 0);
                nodes_.resize(2 * (std::size_t(1) << depth(events.size())));
#pragma omp parallel
#pragma omp single
                build(1, 0, order_.size());
                for (const int k : order_) {
                    sorted_.push_back(events[static_cast<std::size_t>(k)]);
                }
            }
            // The events as the tree holds them, and the number of each.
            const std::vector<EventWay>& sorted() const { return sorted_; }
            int number(std::size_t k) const { return order_[k]; }

            // Calls each(event) for all of the leaves whose box lies nearer to x than `most()`, the near ones first.
            template <class Most, class Each> void about(Vec3 x, const Most& most, const Each& each) const {
                visit(1, 0, order_.size(), x, most, each);
            }

        private:
            static constexpr std::size_t LEAF = 16;
            struct Box {
                Vec3 low{}, high{};
            };
            static int depth(std::size_t n) {
                int out = 0;
                for (; n > LEAF; n = (n + 1) / 2) {
                    ++out;
                }
                return out;
            }
            static Real off(const Box& b, Vec3 x) {
                Real sum = 0;
                for (int k = 0; k < 3; ++k) {
                    const Real d = std::max({Real(0), b.low[k] - x[k], x[k] - b.high[k]});
                    sum += d * d;
                }
                return sum;
            }
            void build(std::size_t node, std::size_t first, std::size_t last) {
                const auto point = [&](int k) { return events_[static_cast<std::size_t>(k)].point; };
                if (first == last) {
                    return;
                }
                Box& box = nodes_[node];
                box.low = box.high = point(order_[first]);
                for (std::size_t k = first; k < last; ++k) {
                    const Vec3 x = point(order_[k]);
                    box.low = {std::min(box.low.x, x.x), std::min(box.low.y, x.y), std::min(box.low.z, x.z)};
                    box.high = {std::max(box.high.x, x.x), std::max(box.high.y, x.y), std::max(box.high.z, x.z)};
                }
                if (last - first <= LEAF) {
                    return;
                }
                const Vec3 wide = box.high - box.low;
                const int axis = wide.x >= wide.y && wide.x >= wide.z ? 0 : wide.y >= wide.z ? 1 : 2;
                const std::size_t middle = first + (last - first + 1) / 2;
                const auto at = [&](std::size_t k) { return order_.begin() + static_cast<std::ptrdiff_t>(k); };
                std::nth_element(at(first), at(middle), at(last), [&](int a, int b) {
                    return std::pair(point(a)[axis], a) < std::pair(point(b)[axis], b);
                });
#pragma omp task if (last - first > 4096)
                build(2 * node, first, middle);
                build(2 * node + 1, middle, last);
#pragma omp taskwait
            }
            template <class Most, class Each>
            void visit(std::size_t node, std::size_t first, std::size_t last, Vec3 x, const Most& most,
                       const Each& each) const {
                if (last - first <= LEAF) {
                    for (std::size_t k = first; k < last; ++k) {
                        each(sorted_[k]);
                    }
                    return;
                }
                const std::size_t middle = first + (last - first + 1) / 2;
                const Real left = off(nodes_[2 * node], x), right = off(nodes_[2 * node + 1], x);
                for (const bool one : {left <= right, left > right}) {
                    if ((one ? left : right) < most()) {
                        visit(one ? 2 * node : 2 * node + 1, one ? first : middle, one ? middle : last, x, most, each);
                    }
                }
            }

            const std::vector<EventWay>& events_;
            std::vector<int> order_;
            std::vector<Box> nodes_;
            std::vector<EventWay> sorted_;
        };

    }  // namespace

    std::vector<Real> mean_ways(const std::vector<EventWay>& events, int count, Real facing) {
        std::vector<Real> out(events.size());
        if (events.empty()) {
            return out;
        }
        const Tree tree(events);
#pragma omp parallel
        {
            std::vector<std::pair<Real, Real>> nearest;  // the square of the way, as it counts, and `near`: a heap
#pragma omp for schedule(dynamic, 256)
            for (std::size_t k = 0; k < events.size(); ++k) {
                const EventWay& e = tree.sorted()[k];
                nearest.clear();
                const Real far = static_cast<Real>(count) * e.pixel;
                const auto most = [&] {
                    return nearest.size() < static_cast<std::size_t>(count) ? far * far : nearest.front().first;
                };
                tree.about(e.point, most, [&](const EventWay& other) {
                    const Vec3 way = other.point - e.point;
                    const Real on = 1 - off_surface(way, e.normal, other.normal, facing);
                    if (!(dot(other.normal, e.normal) > facing) || !(on > 0)) {
                        return;
                    }
                    const Real counts = dot(way, way) / (on * on);
                    if (&other != &e && !(counts < most())) {
                        return;
                    }
                    if (nearest.size() == static_cast<std::size_t>(count)) {
                        std::pop_heap(nearest.begin(), nearest.end());
                        nearest.pop_back();
                    }
                    nearest.push_back({counts, other.near});
                    std::push_heap(nearest.begin(), nearest.end());
                });
                const Real end = most();
                Real sum = 0, whole = 0;
                for (const auto& [way, near] : nearest) {
                    const Real w = 1 - way / end;
                    // (One that touches another surface has an infinite `near`, and without a weight no say.)
                    sum += w > 0 ? w * near : Real(0);
                    whole += w;
                }
                out[static_cast<std::size_t>(tree.number(k))] = whole / sum;
            }
        }
        return out;
    }

}  // namespace bolt::front
