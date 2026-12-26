#include "event_ways.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <memory>
#include <utility>

#include "bolt/core/by_width.hpp"
#include "one_surface.hpp"

namespace bolt::front {

    namespace {

        // Memory that no thread has touched yet.
        using Array = std::unique_ptr<Real[]>;
        Array array(std::size_t n) {
            return std::make_unique_for_overwrite<Real[]>(n);
        }

        // The events by quantity, in the order of the tree.
        struct Arrays {
            explicit Arrays(std::size_t n)
                : x(array(n)), y(array(n)), z(array(n)), a(array(n)), b(array(n)), c(array(n)), near(array(n)),
                  pixel(array(n)) {}
            Vec3 point(std::size_t k) const { return {x[k], y[k], z[k]}; }
            Vec3 normal(std::size_t k) const { return {a[k], b[k], c[k]}; }
            Array x, y, z, a, b, c, near, pixel;
        };

        // The most events of a leaf.
        constexpr std::size_t LEAF = 16;

        // The square of the way from x, with the normal n, to each of some events, as it counts; infinity for one that
        // is on another surface.
        BOLT_BY_WIDTH void ways_as_they_count(const Real* __restrict px, const Real* __restrict py,
                                              const Real* __restrict pz, const Real* __restrict pa,
                                              const Real* __restrict pb, const Real* __restrict pc, int count, Vec3 x,
                                              Vec3 n, Real facing, Real* __restrict to) {
            for (int k = 0; k < count; ++k) {
                const Vec3 way = Vec3{px[k], py[k], pz[k]} - x, normal{pa[k], pb[k], pc[k]};
                const Real on = 1 - off_surface(way, n, normal, facing), square = dot(way, way) / (on * on);
                to[k] = (dot(normal, n) > facing) & (on > 0) ? square : std::numeric_limits<Real>::infinity();
            }
        }

        // The events halved along the widest side of their box again and again, down to LEAF of them.
        class Tree {
        public:
            explicit Tree(const std::vector<EventWay>& events)
                : size_(events.size()), at_(std::make_unique_for_overwrite<At[]>(size_)),
                  nodes_(2 * (std::size_t(1) << depth(size_))), sorted_(size_) {
#pragma omp parallel for schedule(static)
                for (std::size_t k = 0; k < size_; ++k) {
                    at_[k] = {events[k].point, static_cast<int>(k)};
                }
#pragma omp parallel
#pragma omp single
                build(1, 0, size_);
#pragma omp parallel for schedule(static)
                for (std::size_t k = 0; k < size_; ++k) {
                    const EventWay& e = events[static_cast<std::size_t>(at_[k].number)];
                    sorted_.x[k] = e.point.x;
                    sorted_.y[k] = e.point.y;
                    sorted_.z[k] = e.point.z;
                    sorted_.a[k] = e.normal.x;
                    sorted_.b[k] = e.normal.y;
                    sorted_.c[k] = e.normal.z;
                    sorted_.near[k] = e.near;
                    sorted_.pixel[k] = e.pixel;
                }
            }
            // The events as the tree holds them, and the number of each.
            const Arrays& sorted() const { return sorted_; }
            int number(std::size_t k) const { return at_[k].number; }

            // Calls each(first, last) for all of the leaves whose box lies nearer to x than `most()`, the near ones
            // first.
            template <class Most, class Each> void about(Vec3 x, const Most& most, const Each& each) const {
                visit(1, 0, size_, x, most, each);
            }

        private:
            struct At {
                Vec3 point;
                int number;
            };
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
            static Box both(const Box& a, const Box& b) {
                return {{std::min(a.low.x, b.low.x), std::min(a.low.y, b.low.y), std::min(a.low.z, b.low.z)},
                        {std::max(a.high.x, b.high.x), std::max(a.high.y, b.high.y), std::max(a.high.z, b.high.z)}};
            }
            Box box_of(std::size_t first, std::size_t last) const {
                Box out{at_[first].point, at_[first].point};
                for (std::size_t k = first; k < last; ++k) {
                    out = both(out, {at_[k].point, at_[k].point});
                }
                return out;
            }
            void build(std::size_t node, std::size_t first, std::size_t last) {
                if (first == last) {
                    return;
                }
                const Box box = nodes_[node] = box_of(first, last);
                if (last - first <= LEAF) {
                    return;
                }
                const Vec3 wide = box.high - box.low;
                const int axis = wide.x >= wide.y && wide.x >= wide.z ? 0 : wide.y >= wide.z ? 1 : 2;
                const std::size_t middle = first + (last - first + 1) / 2;
                std::nth_element(&at_[first], &at_[middle], &at_[first] + (last - first),
                                 [axis](const At& a, const At& b) {
                                     return std::pair(a.point[axis], a.number) < std::pair(b.point[axis], b.number);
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
                    each(first, last);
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

            const std::size_t size_;
            std::unique_ptr<At[]> at_;
            std::vector<Box> nodes_;
            Arrays sorted_;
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
                const Arrays& all = tree.sorted();
                const Vec3 x = all.point(k), n = all.normal(k);
                nearest.clear();
                const Real far = static_cast<Real>(count) * all.pixel[k];
                const auto most = [&] {
                    return nearest.size() < static_cast<std::size_t>(count) ? far * far : nearest.front().first;
                };
                tree.about(x, most, [&](std::size_t first, std::size_t last) {
                    std::array<Real, LEAF> counts;
                    ways_as_they_count(&all.x[first], &all.y[first], &all.z[first], &all.a[first], &all.b[first],
                                       &all.c[first], static_cast<int>(last - first), x, n, facing, counts.data());
                    for (std::size_t other = first; other < last; ++other) {
                        const Real way = counts[other - first];
                        if (other != k && !(way < most())) {
                            continue;
                        }
                        if (nearest.size() == static_cast<std::size_t>(count)) {
                            std::pop_heap(nearest.begin(), nearest.end());
                            nearest.pop_back();
                        }
                        nearest.push_back({way, all.near[other]});
                        std::push_heap(nearest.begin(), nearest.end());
                    }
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
