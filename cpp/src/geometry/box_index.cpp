#include "bolt/geometry/box_index.hpp"

#include <algorithm>
#include <limits>

namespace bolt {

    namespace {

        constexpr int LEAF = 4;

        bool meet(const Box3& a, const Box3& b) {
            return a.lo.x <= b.hi.x && b.lo.x <= a.hi.x && a.lo.y <= b.hi.y && b.lo.y <= a.hi.y && a.lo.z <= b.hi.z &&
                   b.lo.z <= a.hi.z;
        }

    }  // namespace

    Box3 empty_box() {
        constexpr Real most = std::numeric_limits<Real>::max();
        return {{most, most, most}, {-most, -most, -most}};
    }

    void widen(Box3* box, Vec3 p) {
        box->lo = {std::min(box->lo.x, p.x), std::min(box->lo.y, p.y), std::min(box->lo.z, p.z)};
        box->hi = {std::max(box->hi.x, p.x), std::max(box->hi.y, p.y), std::max(box->hi.z, p.z)};
    }

    Box3 padded(Box3 box, Real pad) {
        return {box.lo - Vec3{pad, pad, pad}, box.hi + Vec3{pad, pad, pad}};
    }

    BoxIndex::BoxIndex(std::vector<Box3> boxes) : boxes_(std::move(boxes)), members_(boxes_.size()) {
        for (std::size_t k = 0; k < members_.size(); ++k) {
            members_[k] = static_cast<int>(k);
        }
        if (!members_.empty()) {
            nodes_.reserve(2 * members_.size());
            build(0, static_cast<int>(members_.size()));
        }
    }

    int BoxIndex::build(int begin, int end) {
        const int index = static_cast<int>(nodes_.size());
        nodes_.push_back({});
        Node node;
        node.box = empty_box();
        for (int k = begin; k < end; ++k) {
            const Box3& b = boxes_[static_cast<std::size_t>(members_[static_cast<std::size_t>(k)])];
            widen(&node.box, b.lo);
            widen(&node.box, b.hi);
        }
        if (end - begin <= LEAF) {
            node.first = begin;
            node.count = end - begin;
        } else {
            const Vec3 span = node.box.hi - node.box.lo;
            const int axis = span.x >= span.y && span.x >= span.z ? 0 : (span.y >= span.z ? 1 : 2);
            const auto centre = [&](int m) {
                const Box3& b = boxes_[static_cast<std::size_t>(m)];
                return b.lo[axis] + b.hi[axis];
            };
            const int mid = (begin + end) / 2;
            std::nth_element(members_.begin() + begin, members_.begin() + mid, members_.begin() + end,
                             [&](int a, int b) {
                                 const Real ca = centre(a), cb = centre(b);
                                 return ca < cb || (ca == cb && a < b);
                             });
            node.first = build(begin, mid);
            node.second = build(mid, end);
        }
        nodes_[static_cast<std::size_t>(index)] = node;
        return index;
    }

    void BoxIndex::meeting(const Box3& box, std::vector<int>* out) const {
        out->clear();
        if (nodes_.empty()) {
            return;
        }
        std::vector<int> open{0};
        while (!open.empty()) {
            const Node& n = nodes_[static_cast<std::size_t>(open.back())];
            open.pop_back();
            if (!meet(n.box, box)) {
                continue;
            }
            if (n.count == 0) {
                open.push_back(n.first);
                open.push_back(n.second);
                continue;
            }
            for (int k = n.first; k < n.first + n.count; ++k) {
                const int m = members_[static_cast<std::size_t>(k)];
                if (meet(boxes_[static_cast<std::size_t>(m)], box)) {
                    out->push_back(m);
                }
            }
        }
        std::sort(out->begin(), out->end());
    }

}  // namespace bolt
