// The straight light of the sources that no look brings (docs/gaze.md 7): connections from points of a
// face to points of the faces by which a lamp's cell sends its emission, and to the sky.
#pragma once

#include <array>
#include <set>
#include <vector>

#include "bolt/backend/gaze/sources.hpp"
#include "near_lamps.hpp"

namespace bolt::gaze {

    // What the connections of all faces found.
    struct Connections {
        struct Laid {
            Port in;
            Colour flux{};
            // With GazeCounts::history the same by its history (docs/gaze.md 11).
            std::array<Colour, SOLVED> apart{};
            // What of it is the sky's.
            Colour sky{};
        };
        std::vector<Laid> laid;  // each in-entry once: the sum of its connections
        std::set<int> taken;     // the source cells that gave light
        std::set<int> by_lines;  // those drawn whose own lines bring their light
        long tested = 0;         // the segments followed
    };

    // For every face as many draws as its demand holds `counts.source_price`. The sums do not depend on the threads,
    // and no term is lost in them, however many there are.
    Connections connect(World& world, const Region& region, const NearLamps& lamps, const GazeCounts& counts);

}  // namespace bolt::gaze
