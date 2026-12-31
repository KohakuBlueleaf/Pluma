// The straight light of the sources that no look brings (docs/gaze.md 7): connections from points of a face to points
// of the faces by which a lamp's cell sends its emission, for every piece to all lamps met (COVER), and to the sky.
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
        std::vector<Laid> laid;  // to be added up: an in-entry can be there more than once
        std::set<int> taken;     // the source cells that gave light
        std::set<int> by_lines;  // those met whose own lines bring their light
        long tested = 0;         // the segments followed
        LampLedger lamps;
    };

    // For every piece its lines to the lamps `met`, one for `line_worth` of what they are worth there (0: for what they
    // are worth at all pieces together over the lines that all demand holds, one for `counts.source_price`), and for
    // every face as many to the sky as its own demand holds. The sums do not depend on the threads, and no term is lost
    // in them, however many there are.
    Connections connect(World& world, const Region& region, const NearLamps& lamps, const std::set<int>& met,
                        const GazeCounts& counts, Real line_worth);
    // The lines to the lamps `late` alone.
    Connections connect_late(World& world, const Region& region, const NearLamps& lamps, const std::set<int>& late,
                             const GazeCounts& counts, Real line_worth);

}  // namespace bolt::gaze
