// The finds of a look counted into the terms of its relations (docs/gaze.md 4).
#pragma once

#include <vector>

#include "bolt/backend/gaze/types.hpp"

namespace bolt::gaze {

    // The part of an entry's measure that a point found on an out-entry, for `count` points alike; `slot` the
    // entry's place in the list.
    struct MeasureFound {
        int slot = -1;
        Port out;
        Real measure = 0;
        int count = 1;
    };

    // Adds to relations[slot].seen one term an out-entry found, in the order of the cells and entries. The sums do
    // not depend on the order of `found`.
    void gather(const std::vector<MeasureFound>& found, std::vector<Relation>* relations);

}  // namespace bolt::gaze
