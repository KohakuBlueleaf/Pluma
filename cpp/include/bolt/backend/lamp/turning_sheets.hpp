// The sources without extent as lattices over the cells that turn light, for the light no line of a read finds behind
// a full solve (carry/unfound_light.hpp).
#pragma once

#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/unfound_light.hpp"

namespace bolt {

    // For each view of each point, spot or sun, and each cell that may turn a line, a sheet over the cell's region as
    // the source sees it: `side` cells along the longer side of the rectangle round it. Its light is that whose first
    // event is in this cell, so the lattices follow the mirrors and panes and not the size of the world.
    std::vector<UnfoundSheet> turning_sheets(const Carrier& carrier, int side);

}  // namespace bolt
