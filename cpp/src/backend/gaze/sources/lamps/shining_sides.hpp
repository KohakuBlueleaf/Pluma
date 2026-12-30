// The sides of a lamp's region as the lines to it aim at them (docs/gaze.md 7).
#pragma once

#include <vector>

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // Of a side the part that holds all it sends of the lamp's emission, and the mean radiance of that part (the
    // largest channel).
    struct ShiningSide {
        int face = -1;
        Polygon polygon;
        Real radiance = 0;
    };

    // None for a side that sends nothing. Of a lamp whose own lines bring its light every side whole and alike, for it
    // has to be found wherever its light leaves.
    std::vector<ShiningSide> shining_sides(const UnifiedCell& lamp, const Asset& asset);

}  // namespace bolt::gaze
