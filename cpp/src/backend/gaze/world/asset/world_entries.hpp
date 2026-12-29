// The entries of one cell from the cell and those that touch it (docs/gaze.md 1).
#pragma once

#include <array>
#include <compare>
#include <cstdint>
#include <functional>
#include <map>
#include <vector>

#include "bolt/backend/gaze/world.hpp"
#include "bolt/backend/interface/interface.hpp"
#include "../space/world_pieces.hpp"
#include "../space/world_space.hpp"

namespace bolt::gaze {

    // The piece of another cell's face that is the same piece: `rank` its number, in that cell's own order,
    // among the pieces of the part the two faces share; cell -1: an exposed piece.
    struct OtherSide {
        int cell = -1, face = -1, rank = -1;
    };
    // The part a face of the cell shares with a face of another.
    struct SharedPart {
        int face = -1, other_cell = -1, other_face = -1;
        auto operator<=>(const SharedPart&) const = default;
    };

    struct CutCell {
        CellEntries entries;
        // By piece: the same piece on the other side (world cells). By shared part: its pieces.
        std::vector<OtherSide> across;
        std::map<SharedPart, std::vector<int>> shared_pieces;
        // The pieces by place.
        PieceGrid places;
        // The cells that share a part with this one, and those the small interface was made over.
        std::vector<int> touching;
        int cells_used = 0;
    };

    // What touches a face: the cells (SpaceIndex::facing), and the lines they cut it by, their cells numbered as
    // the world does.
    struct FaceContacts {
        std::vector<int> cells;
        std::vector<ContactLine> lines;
    };
    FaceContacts contacts_of(const Carrier& carrier, const SpaceIndex& space, CellFace face);

    // The cells the small interface of a cell is made over: a piece of the cell is cut by the grids and the lines of
    // the two faces of its part. So it is the cell, the cells that touch it and, of those that touch a face it
    // stands on, only the ones that decide a line through the part it covers there (a line runs from its first
    // contact to its last, which can lie far off on both sides). In the world's order, which decides the sides of a
    // part and the order of the pieces. `contacts`: contacts_of, by face.
    std::vector<int> cells_that_cut(const Carrier& carrier, int cell,
                                    const std::function<const FaceContacts&(CellFace)>& contacts);
    // The cell's cut by those cells; nothing else of the world enters.
    CutCell cut_by(const Carrier& carrier, int cell, const std::vector<int>& cells, int cut_side);
    // All that a cell gives to an interface, its place included, as two words that differ where a bit of it does.
    std::array<std::uint64_t, 2> placed_geometry(const UnifiedCell& cell);

}  // namespace bolt::gaze
