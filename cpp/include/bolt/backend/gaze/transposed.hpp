// The transpose of a cell's blocks on the demand of its unknowns (docs/gaze.md 6).
#pragma once

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // A number a channel for every unknown of a cell, by the cell's own numbering: x on the
    // in-entries, y and z on the out-entries (docs/gaze.md 2), p by private set.
    struct CellDemand {
        std::vector<Colour> in, out, through;
        std::vector<std::vector<Colour>> sets;
    };

    // Zero on every unknown of the asset's cell.
    CellDemand no_demand(const Asset& asset);

    // to.in += O^T y + S^T p + K^T z and to.sets += E^T y + M^T p for `from` = (y, z, p); `from.in`
    // is not read. A block with no demand on its rows is not touched. Returns the multiply-adds, a colour each. Throws
    // std::invalid_argument for a block in the APPLY format, which has no transpose, and for one that does not go from
    // IN or PRIVATE to OUT or PRIVATE. A block with a PRODUCT set is a read's row and is left out.
    long add_transposed(const Asset& asset, const CellDemand& from, CellDemand* to);

}  // namespace bolt::gaze
