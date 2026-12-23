// A cell's operator split into what is broad and what passes, with the shares and sums of docs/gaze.md 2.
#pragma once

#include <memory>

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // The asset of `cell` (its number in the world, for the messages) on `entries`, which the asset keeps:
    // the cell is bound to them.
    std::shared_ptr<const Asset> make_asset(const UnifiedCell& cell, int number, CellEntries entries,
                                            const FieldBuildCounts& builder);

}  // namespace bolt::gaze
