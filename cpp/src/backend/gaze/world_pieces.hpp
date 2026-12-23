// The pieces of a cell's faces by place: a grid cell, then its polygons.
#pragma once

#include <vector>

#include "bolt/unified/entries.hpp"

namespace bolt::gaze {

    class PieceGrid {
    public:
        PieceGrid() = default;
        // `shared`: by piece, whether it lies on a shared part.
        PieceGrid(const CellGeometry& geometry, const CellEntries& entries, std::vector<char> shared);
        bool shared(int piece) const { return shared_[static_cast<std::size_t>(piece)] != 0; }

        // The piece of the face `face` that holds its point st, the nearest within numerics().entry_settle of a
        // grid cell's side where rounding left it on none; -1: none (a blocked place, a dropped piece).
        int at(int face, Vec2 st) const;
        // The piece that is the whole of the grid cell (iu, iv), or -1.
        int whole(int face, int iu, int iv) const;

    private:
        struct Square {
            int first = 0, count = 0;
            bool whole = false;
        };
        struct FaceGrid {
            int nu = 1, nv = 1;
            std::size_t first = 0;  // of its squares
        };
        const Square& square(const FaceGrid& f, int iu, int iv) const {
            return squares_[f.first + static_cast<std::size_t>(iu + f.nu * iv)];
        }
        std::vector<FaceGrid> faces_;
        std::vector<Square> squares_;
        std::vector<int> pieces_;
        std::vector<ConvexSet> polygons_;  // by piece
        std::vector<char> shared_;
    };

}  // namespace bolt::gaze
