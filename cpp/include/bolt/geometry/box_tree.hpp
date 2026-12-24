// A tree over boxes that a question of any shape walks: the question says which boxes it may meet, and is given the
// members of the leaves among them.
#pragma once

#include <vector>

#include "bolt/geometry/box_index.hpp"

namespace bolt {

    class BoxTree {
    public:
        BoxTree() = default;
        explicit BoxTree(std::vector<Box3> boxes);

        // Gives `take` each box of a leaf for which `meets` (const Box3&) holds, by its number, until `take` answers
        // true; whether it did.
        template <class Meets, class Take> bool any(const Meets& meets, const Take& take) const {
            int stack[64], top = 0;  // (Each split halves, so the depth is a logarithm.)
            if (!nodes_.empty()) {
                stack[top++] = 0;
            }
            while (top > 0) {
                const Node& n = nodes_[static_cast<std::size_t>(stack[--top])];
                if (!meets(n.box)) {
                    continue;
                }
                if (n.count == 0) {
                    stack[top++] = n.second;
                    stack[top++] = static_cast<int>(&n - nodes_.data()) + 1;
                    continue;
                }
                for (int k = n.first; k < n.first + n.count; ++k) {
                    const int member = members_[static_cast<std::size_t>(k)];
                    if ((n.count == 1 || meets(boxes_[static_cast<std::size_t>(member)])) && take(member)) {
                        return true;
                    }
                }
            }
            return false;
        }

    private:
        struct Node {
            Box3 box;
            // A leaf: members [first, first + count); else count 0, and the children: the next node and `second`.
            int first = 0, count = 0, second = 0;
        };
        void build(int begin, int end);

        std::vector<Box3> boxes_;
        std::vector<int> members_;
        std::vector<Node> nodes_;
    };

}  // namespace bolt
