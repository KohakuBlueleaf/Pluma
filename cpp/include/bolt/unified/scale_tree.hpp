// A tree over cells: some of them stand for all that lies in their box (docs/gaze.md 13).
#pragma once

#include <vector>

namespace bolt {

    struct ScaleTree {
        // By cell: the node it lies in, itself a cell with a higher number, or -1; and whether it is a node.
        std::vector<int> parent;
        std::vector<char> node;

        bool is_node(int c) const {
            return static_cast<std::size_t>(c) < node.size() && node[static_cast<std::size_t>(c)] != 0;
        }
        // Whether the cell stands in a cut where the nodes marked in `open` are open: all it lies in are, and it is
        // not.
        bool stands(int c, const std::vector<char>& open) const {
            if (is_node(c) && open[static_cast<std::size_t>(c)] != 0) {
                return false;
            }
            for (int p = parent[static_cast<std::size_t>(c)]; p >= 0; p = parent[static_cast<std::size_t>(p)]) {
                if (open[static_cast<std::size_t>(p)] == 0) {
                    return false;
                }
            }
            return true;
        }
    };

}  // namespace bolt
