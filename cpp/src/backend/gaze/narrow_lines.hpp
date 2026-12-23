// The lines of the sources without extent (docs/gaze.md 7): how many, and where they go, follows what
// the cells in the solve ask for; a line stands for a tile of its source's measure.
#pragma once

#include "bolt/backend/gaze/sources.hpp"
#include "light_line.hpp"

namespace bolt::gaze {

    // What the lines were; their light goes to the taker.
    struct NarrowLight {
        Colour emitted{};
        // `pilots`: the lines that only decided where the others go; the segments are of both.
        long lines = 0, pilots = 0, segments = 0;
        // Sources::unfound and Sources::unfound_entered.
        std::vector<UnfoundLanding> unfound;
        std::vector<std::pair<Port, Colour>> unfound_entered;
    };
    // Takes some lines of a source cell. They come in one order whatever the threads, a bounded number at a time,
    // so that no run holds all its lines at once.
    using TakeLines = std::function<void(int source, const std::vector<LightLine>& lines)>;

    // `world` and `region` as find_sources has them; `met` the cells in the solve; `by_lines` the lamps that
    // have extent and whose light only their own lines bring.
    NarrowLight narrow_lines(World& world, const Region& region, const MetCellOf& met, const std::set<int>& by_lines,
                             const GazeCounts& counts, const TakeLines& take);

}  // namespace bolt::gaze
