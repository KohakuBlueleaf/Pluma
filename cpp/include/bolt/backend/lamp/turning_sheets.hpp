// The sources without extent as lattices over the cells that turn light, for the light no line of a read finds behind
// a full solve (carry/unfound/unfound_light.hpp).
#pragma once

#include <cstdint>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/unfound/unfound_light.hpp"

namespace bolt {

    // For each view of each point, spot or sun, and each cell that may turn a line, a sheet over the cell's region as
    // the source sees it: `side` cells along the longer side of the rectangle round it. Its light is that whose first
    // event is in this cell, so the lattices follow the mirrors and panes and not the size of the world.
    std::vector<UnfoundSheet> turning_sheets(const Carrier& carrier, int side);

    // The cells of the carrier that may turn a line.
    std::vector<int> turning_cells(const Carrier& carrier);

    // The sheets over the cell `turning` for points of the emitting piece `piece` of a lamp, a cell of the carrier
    // (Source::emitter_groups), the middles of points x points equal parts of it, appended (docs/read_halves.md 3c).
    // The tiles of the points lie apart. `stream`: of the numbers drawn for the tiles.
    void add_lamp_sheets(const Carrier& carrier, int lamp, std::size_t piece, int turning, int points, int side,
                         std::uint64_t stream, std::vector<UnfoundSheet>* out);

    // The pencils of a cell's source (Source::pencils) that have no extent: its points, spots and suns. None where the
    // cell has a source without extent that is not among them.
    std::vector<std::size_t> pencils_without_extent(const UnifiedCell& cell);

    // The sheets over the cell `turning` for the pencil `pencil` of the source of cell `source`, which has no extent:
    // `copies` of each, which share its light, their tiles set off against each other, appended. For the light by one
    // lobe, of which each takes a line of its own (take_lobes).
    void add_bare_sheets(const Carrier& carrier, int source, std::size_t pencil, int turning, int copies, int side,
                         std::uint64_t stream, std::vector<UnfoundSheet>* out);

    // The sheets from the `first` on are for the light by one lobe (UnfoundSheet::lobe): each point they start at (each
    // copy, of a source without extent) takes a line of the lobe of its own, evenly among all; `key` keys where the row
    // of them begins.
    void take_lobes(std::vector<UnfoundSheet>* sheets, std::size_t first, std::uint64_t key);

}  // namespace bolt
