// Whether the places of the Quill read can bring the light of the sky (docs/read_halves.md 4d).
#pragma once

#include "bolt/backend/read/front/places/places.hpp"
#include "bolt/unified/unified_cell.hpp"

namespace bolt::front {

    // The empty space has a sky, and nothing in it is so small and bright that the directions of a place would find it
    // by chance: nothing is brighter than what some even directions about it find, by the bound that names a piece.
    bool sky_fits_places(const UnifiedCell& empty, const PlaceCounts& counts);

}  // namespace bolt::front
