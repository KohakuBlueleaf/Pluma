// The groups of a whole world (docs/gaze.md 13): a tree over its cells, each node a group that is made when it is first
// asked.
#pragma once

#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/unified/scale_tree.hpp"

namespace bolt {

    // Appends the nodes to `cells`, which must not move afterwards: a node keeps where its members stand. A node holds
    // cells without a source alone, and no other cell touches its box. A node in another is at most about half as
    // long, and none has fewer than four cells.
    ScaleTree add_nodes(const GroupCounts& counts, std::vector<UnifiedCell>* cells);

}  // namespace bolt
