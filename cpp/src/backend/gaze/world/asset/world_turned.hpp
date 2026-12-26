// The light that a cell's own sharp surfaces turn onto its broad ones (docs/gaze.md 2).
#pragma once

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // Adds to `asset->broad` the blocks IN -> PRIVATE and IN -> OUT of that light, and fills
    // turned_incident and turned_missed: lines of light from every in-entry whose first_rays is above 0,
    // from its first event along the ray lines through the cell alone, each event's row taken, to the
    // exit. The lines of an entry are weighted, a channel at a time, to carry first_rays together. `lines`:
    // the counts of positions and directions and the key. Returns, by in-entry, the part of first_rays that
    // leaves the cell again by its ray lines alone, by the largest channel of each line there.
    // (The light of a private unknown needs no such block: a part that states first_rays holds the whole
    // response to light from inside, field_part.hpp.)
    std::vector<Real> add_turned(const CellGeometry& geometry, const FieldBuildCounts& lines, Asset* asset);

}  // namespace bolt::gaze
