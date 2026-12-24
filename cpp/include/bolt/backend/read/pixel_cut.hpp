// A pixel as an area where it meets cells that let light through in part and answer for an area (RayPart::area): its
// square on the picture is cut by the faces of their regions, exactly, before a line goes on (docs/read_halves.md 4c).
#pragma once

#include <functional>
#include <memory>
#include <vector>

#include "bolt/backend/carry/camera.hpp"
#include "bolt/backend/carry/carrier.hpp"

namespace bolt {

    struct PixelCut {
        // A face of such a cell, by which every line of a region enters it.
        struct Entered {
            int cell = -1, face = -1;
        };
        // A convex part of the square, in the pixel's coordinates [-1/2, 1/2]^2 (right, down), with its area, and the
        // cells its lines go through, from the front to the back.
        struct Region {
            std::vector<Vec2> polygon;
            Real area = 0;
            std::vector<Entered> through;
        };
        std::vector<Region> regions;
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
        // The square of pixel (i, j), cut by the cells that stand before what the line through its middle meets first
        // beside them; null where none does.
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
        // How far along the picture's normal the line first meets something that is not one of the cells.
        Real stopped_at(Vec3 direction, const CellAsked& asked) const;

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
