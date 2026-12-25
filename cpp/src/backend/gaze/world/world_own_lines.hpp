// What a lamp's own lines lay in its own cell before they leave it (docs/gaze.md 7).
#pragma once

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // The lines of the cell's source, through the cell alone to their first broad events and no further: laid after the
    // response on the private unknowns (`first`, added) and on asset->emitted_out (added), and kept by history in
    // asset->own_incident and asset->own_landed. The cell is bound to asset->entries; `counts` as in add_turned.
    void follow_own_lines(const UnifiedCell& cell, const FieldBuildCounts& counts, Asset* asset,
                          std::vector<std::vector<Colour>>* first);

}  // namespace bolt::gaze
