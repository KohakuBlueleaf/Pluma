#include "bolt/geometry/box_tree.hpp"

#include <algorithm>
#include <numeric>
#include <utility>

namespace bolt {

    BoxTree::BoxTree(std::vector<Box3> boxes) : boxes_(std::move(boxes)), members_(boxes_.size()) {
        std::iota(members_.begin(), members_.end(), 0);
        if (!boxes_.empty()) {
            build(0, static_cast<int>(boxes_.size()));
        }
    }

    void BoxTree::build(int begin, int end) {
        constexpr int LEAF = 4;  // a structural count
        const std::size_t id = nodes_.size();
        nodes_.emplace_back();
        Box3 box = empty_box();
        for (int k = begin; k < end; ++k) {
            const Box3& b = boxes_[static_cast<std::size_t>(members_[static_cast<std::size_t>(k)])];
            widen(&box, b.lo);
            widen(&box, b.hi);
        }
        nodes_[id].box = box;
        if (end - begin <= LEAF) {
            nodes_[id].first = begin;
            nodes_[id].count = end - begin;
            return;
        }
        const Vec3 size = box.hi - box.lo;
        const int axis = size.x >= size.y && size.x >= size.z ? 0 : size.y >= size.z ? 1 : 2;
        const auto centre = [&](int m) {
            const Box3& b = boxes_[static_cast<std::size_t>(m)];
            return b.lo[axis] + b.hi[axis];
        };
        const int middle = (begin + end) / 2;
        std::nth_element(members_.begin() + begin, members_.begin() + middle, members_.begin() + end,
                         [&](int a, int b) {
                             const Real ca = centre(a), cb = centre(b);
                             return ca != cb ? ca < cb : a < b;
                         });
        build(begin, middle);
        nodes_[id].second = static_cast<int>(nodes_.size());
        build(middle, end);
    }

}  // namespace bolt
