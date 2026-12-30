// The connections of the faces to the sky (docs/gaze.md 7): a draw for every `counts.source_price` of the demand on a
// face, from a point drawn by area along a direction drawn by the sky's own law.
#pragma once

#include "connection_start.hpp"
#include "connections.hpp"

namespace bolt::gaze {

    Connections connect_sky(World& world, const Region& region, const std::vector<StartFace>& faces,
                            const GazeCounts& counts);

}  // namespace bolt::gaze
