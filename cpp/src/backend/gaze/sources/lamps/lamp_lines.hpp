// The lines of the faces' pieces to the lamps (docs/gaze.md 7, COVER), and the light they bring.
#pragma once

#include "../points/connection_start.hpp"
#include "../points/connections.hpp"

namespace bolt::gaze {

    // `line_worth` as `connect` has it.
    Connections connect_lamps(World& world, const Region& region, const std::vector<StartFace>& faces,
                              const GazeCounts& counts, Real line_worth);

}  // namespace bolt::gaze
