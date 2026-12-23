// An index over boxes: a tree of them. It only culls and never decides: what it gives is every box that
// meets the one asked for, in increasing order.
#pragma once

#include <vector>

#include "bolt/core/vec.hpp"

namespace bolt {

    struct Box3 {
        Vec3 lo, hi;
    };
    // The box of points; of none, one that meets nothing.
    Box3 empty_box();
    void widen(Box3* box, Vec3 p);
    Box3 padded(Box3 box, Real pad);

    class BoxIndex {
    public:
        explicit BoxIndex(std::vector<Box3> boxes);

        // The boxes that meet `box` (closed), in increasing index.
        void meeting(const Box3& box, std::vector<int>* out) const;

    private:
        struct Node {
            Box3 box;
            // A leaf: members [first, first + count); else count 0 and the two children.
            int first = 0, count = 0, second = 0;
        };
        int build(int begin, int end);

        std::vector<Box3> boxes_;
        std::vector<int> members_;
        std::vector<Node> nodes_;
    };

}  // namespace bolt
