// What a read is told of the lamps of the world, to take a few of them at an event and not all, and of the sky. The
// read owns this form; whoever knows them fills it: the full solve with the index alone, the gaze with what its faces
// saw too.
#pragma once

#include <unordered_map>
#include <vector>

#include "bolt/backend/carry/source_index.hpp"

namespace bolt::front {

    class SkySeen;

    struct LampIndex {
        // Of the carrier the read is given; it must outlive the read.
        const SourceIndex* index = nullptr;
        // By cell: the lamps' cells that its faces were seen to see, ascending. A cell that is not here, or a lamp
        // that is missing, is no statement: every lamp is drawn from the index as well.
        std::unordered_map<int, std::vector<int>> seen;
        // Where the sky stands open to each cell; null: its draws go by its own brightness alone.
        const SkySeen* sky = nullptr;
        // The lamps are drawn however few of them there are here: they were where the beams landed, in a world that
        // showed more of them, and what a line left of a lamp's light there has to be asked for in the same way.
        bool drawn = false;
    };

}  // namespace bolt::front
