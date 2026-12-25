// Places by where they stand (docs/read_halves.md 4d): those that reach a point, and the bound of a place's distance by
// what the others see.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <vector>

#include "bolt/core/keyed.hpp"
#include "bolt/core/vec.hpp"

namespace bolt::front {

    // The places by where they stand: each in the cells it reaches of the level whose cells are at least as wide as
    // it is, so in eight at most.
    class Index {
    public:
        Index(Vec3 low, Real size) : low_(low), size_(size) {}

        void clear() {
            used_ = {};
            cells_.clear();
        }

        void add(Vec3 point, Real radius, int number) {
            int level = 0;
            while (level < DEEPEST && size_ > 0 && size_ / static_cast<Real>(2 << level) >= 2 * radius) {
                ++level;
            }
            used_[static_cast<std::size_t>(level)] = true;
            const std::array<int, 3> from = cell_of(point - radius * Vec3{1, 1, 1}, level),
                                     to = cell_of(point + radius * Vec3{1, 1, 1}, level);
            for (int k = from[2]; k <= to[2]; ++k) {
                for (int j = from[1]; j <= to[1]; ++j) {
                    for (int i = from[0]; i <= to[0]; ++i) {
                        cells_[key(level, {i, j, k})].push_back(number);
                    }
                }
            }
        }
        // Calls each(number) for all that may reach x.
        template <class Each> void about(Vec3 x, Each each) const {
            for (int level = 0; level <= DEEPEST; ++level) {
                if (!used_[static_cast<std::size_t>(level)]) {
                    continue;
                }
                const auto found = cells_.find(key(level, cell_of(x, level)));
                if (found != cells_.end()) {
                    std::for_each(found->second.begin(), found->second.end(), each);
                }
            }
        }

    private:
        static constexpr int DEEPEST = 18;
        std::array<int, 3> cell_of(Vec3 x, int level) const {
            const int n = 1 << level;
            const auto along = [&](Real v) {
                const Real u = size_ > 0 ? v / size_ * static_cast<Real>(n) : Real(0);
                // (A place that reaches everywhere has no ends.)
                return !(u > 0) ? 0 : u >= static_cast<Real>(n) ? n - 1 : static_cast<int>(u);
            };
            const Vec3 r = x - low_;
            return {along(r.x), along(r.y), along(r.z)};
        }
        static std::uint64_t key(int level, std::array<int, 3> c) {
            return (((((static_cast<std::uint64_t>(level) << 19) | static_cast<std::uint64_t>(c[0])) << 19) |
                     static_cast<std::uint64_t>(c[1]))
                    << 19) |
                   static_cast<std::uint64_t>(c[2]);
        }
        Vec3 low_{};
        Real size_ = 0;
        std::array<bool, DEEPEST + 1> used_{};
        std::unordered_map<std::uint64_t, std::vector<int>> cells_;
    };

    // Some places as a tree of boxes, with the least distance in each and the extent of its normals.
    class BoundTree {
    public:
        struct Item {
            Vec3 point{}, normal{};
            Real own = 0;
        };
        explicit BoundTree(std::vector<Item> items) : items_(std::move(items)) {
            // By where the normals look first: a wall and the floor before it bound each other in nothing.
            std::array<std::vector<Item>, 6> sides;
            for (const Item& i : items_) {
                const Vec3 n = i.normal;
                int axis = 0;
                for (int k = 1; k < 3; ++k) {
                    axis = std::abs(n[k]) > std::abs(n[axis]) ? k : axis;
                }
                sides[static_cast<std::size_t>(2 * axis + (n[axis] < 0 ? 1 : 0))].push_back(i);
            }
            items_.clear();
            for (const std::vector<Item>& side : sides) {
                const std::size_t first = items_.size();
                items_.insert(items_.end(), side.begin(), side.end());
                if (!side.empty()) {
                    roots_.push_back(build(first, items_.size()));
                }
            }
        }
        std::size_t size() const { return items_.size(); }
        const std::vector<Item>& items() const { return items_; }

        // The least of `most` and own + |x - point| over the places whose normal makes a cosine above `facing` with n.
        Real bound(Vec3 x, Vec3 n, Real facing, Real most) const {
            for (const int root : roots_) {
                most = visit(root, x, n, facing, most);
            }
            return most;
        }

    private:
        struct Box {
            Vec3 low{}, high{};
            void open(Vec3 x) { low = high = x; }
            void take(Vec3 x) {
                low = {std::min(low.x, x.x), std::min(low.y, x.y), std::min(low.z, x.z)};
                high = {std::max(high.x, x.x), std::max(high.y, x.y), std::max(high.z, x.z)};
            }
        };
        struct Node {
            Box points, normals;
            Real own = 0;
            std::size_t first = 0, last = 0;
            int left = -1, right = -1;
        };
        int build(std::size_t first, std::size_t last) {
            Node node;
            node.first = first;
            node.last = last;
            node.points.open(items_[first].point);
            node.normals.open(items_[first].normal);
            node.own = items_[first].own;
            for (std::size_t k = first; k < last; ++k) {
                node.points.take(items_[k].point);
                node.normals.take(items_[k].normal);
                node.own = std::min(node.own, items_[k].own);
            }
            const auto number = static_cast<int>(nodes_.size());
            nodes_.push_back(node);
            constexpr std::size_t LEAF = 8;
            if (last - first > LEAF) {
                const Vec3 size = node.points.high - node.points.low;
                const int axis = size.x >= size.y && size.x >= size.z ? 0 : size.y >= size.z ? 1 : 2;
                const std::size_t middle = (first + last) / 2;
                std::nth_element(items_.begin() + static_cast<std::ptrdiff_t>(first),
                                 items_.begin() + static_cast<std::ptrdiff_t>(middle),
                                 items_.begin() + static_cast<std::ptrdiff_t>(last),
                                 [axis](const Item& a, const Item& b) { return a.point[axis] < b.point[axis]; });
                const int left = build(first, middle), right = build(middle, last);
                nodes_[static_cast<std::size_t>(number)].left = left;
                nodes_[static_cast<std::size_t>(number)].right = right;
            }
            return number;
        }
        static Real away(const Box& b, Vec3 x) {
            const auto along = [](Real v, Real low, Real high) { return std::max({low - v, v - high, Real(0)}); };
            return length(
                Vec3{along(x.x, b.low.x, b.high.x), along(x.y, b.low.y, b.high.y), along(x.z, b.low.z, b.high.z)});
        }
        Real visit(int number, Vec3 x, Vec3 n, Real facing, Real most) const {
            const Node& node = nodes_[static_cast<std::size_t>(number)];
            Real turn = 0;  // the largest cosine a normal in the box can make
            for (int k = 0; k < 3; ++k) {
                turn += std::max(n[k] * node.normals.low[k], n[k] * node.normals.high[k]);
            }
            if (!(turn > facing) || !(node.own + away(node.points, x) < most)) {
                return most;
            }
            if (node.left < 0) {
                for (std::size_t k = node.first; k < node.last; ++k) {
                    const Item& i = items_[k];
                    if (i.own < most && dot(n, i.normal) > facing) {
                        most = std::min(most, i.own + length(x - i.point));
                    }
                }
                return most;
            }
            const Node &a = nodes_[static_cast<std::size_t>(node.left)],
                       &b = nodes_[static_cast<std::size_t>(node.right)];
            const bool left = a.own + away(a.points, x) <= b.own + away(b.points, x);
            most = visit(left ? node.left : node.right, x, n, facing, most);
            return visit(left ? node.right : node.left, x, n, facing, most);
        }

        std::vector<Item> items_;
        std::vector<Node> nodes_;
        std::vector<int> roots_;
    };

    // The places that stand so far, in trees that grow: a new one is joined with those that are no larger.
    class Bounds {
    public:
        void add(std::vector<BoundTree::Item> items) {
            while (!trees_.empty() && trees_.back().size() <= items.size()) {
                const std::vector<BoundTree::Item>& last = trees_.back().items();
                items.insert(items.end(), last.begin(), last.end());
                trees_.pop_back();
            }
            if (!items.empty()) {
                trees_.emplace_back(std::move(items));
            }
        }
        Real bound(Vec3 x, Vec3 n, Real facing, Real most) const {
            return std::accumulate(trees_.begin(), trees_.end(), most,
                                   [&](Real m, const BoundTree& t) { return t.bound(x, n, facing, m); });
        }

    private:
        std::vector<BoundTree> trees_;
    };

}  // namespace bolt::front
