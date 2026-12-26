// A pixel as a bundle of lines where it meets cells that let light through in part (Ability::PASSES_IN_PART): each goes
// through them by itself, before one goes on for all (docs/read_halves.md 4c).
#pragma once

#include <functional>
#include <memory>
#include <vector>

#include "bolt/backend/carry/camera.hpp"
#include "bolt/backend/carry/carrier.hpp"

namespace bolt {

    struct PixelCut {
        // The lines a side of the square: as many as such a cell has places a side.
        static constexpr int SIDE = 8;
        // Where a line enters such a cell.
        struct Entered {
            int cell = -1, face = -1;
            Vec2 st{};
        };
        // One line, by its place in the pixel's coordinates [-1/2, 1/2]^2 (right, down), and the cells it goes through
        // before it meets anything that is not one of them and that stops or turns it, from the front to the back.
        struct Way {
            Vec2 at{};
            std::vector<Entered> through;
        };
        std::vector<Way> ways;
        Vec3 eye{};
        // The vector of the place (x, y) of the pixel is ahead + x right + y down; `forward` is the picture's normal.
        Vec3 ahead{}, right{}, down{}, forward{};
        int inside = -1;  // the cell the eye stands in

        Vec3 toward(Vec2 at) const { return ahead + at.x * right + at.y * down; }
    };

    class PixelCutter {
    public:
        using CellAsked = std::function<const UnifiedCell&(int cell)>;

        // `camera`: its pixels are the squares. Notes which pixels each such cell may reach.
        PixelCutter(const Carrier& carrier, const CarryCamera& camera);
        bool empty() const { return cells_.empty(); }
        // Whether any such cell stands near the pixel.
        bool near(int i, int j) const {
            return !cells_.empty() && !tiles_[static_cast<std::size_t>(i / TILE + across_ * (j / TILE))].empty();
        }
        // The lines of pixel (i, j): a lattice, shifted by a number of the pixel's own; null where none meets such a
        // cell.
        std::shared_ptr<const PixelCut> cut(int i, int j, const CellAsked& asked) const;

    private:
        struct Side {
            int face = -1;
            Vec3 normal{}, point{};
            std::vector<Vec3> corners;  // in the world, less the eye
        };
        struct Open {
            int cell = -1;
            Real nearest = 0;         // along the picture's normal
            std::vector<Side> sides;  // those the eye sees
        };
        // Those that a line from the eye goes through.
        std::vector<PixelCut::Entered> met_by(Vec3 direction, const CellAsked& asked) const;

        // The pixels a side of a tile.
        static constexpr int TILE = 16;

        const Carrier& carrier_;
        const int width_, height_;
        PixelCut frame_;  // of the whole picture: `ahead` is its upper left corner's vector
        std::vector<Open> cells_;
        std::vector<char> is_open_;  // by cell
        // By tile of the picture: the places in cells_.
        int across_ = 0;
        std::vector<std::vector<int>> tiles_;
    };

}  // namespace bolt
