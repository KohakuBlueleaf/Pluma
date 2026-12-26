// The first faces that a face's lines of one direction meet (docs/gaze.md 4), by a raster with depth on a regular
// lattice of the face's points.
#pragma once

#include <cstdint>
#include <unordered_map>
#include <vector>

#include "bolt/backend/gaze/world.hpp"
#include "../sources/points/piece_points.hpp"
#include "../world/space/world_pieces.hpp"

namespace bolt::gaze {

    // A point of the lattice: its place on the face, its piece, and what its line meets first.
    struct LookPoint {
        Vec2 st;
        int piece = -1;
        // The face met (cell -1: none, the sky) and the point's place in it.
        int cell = -1, face = -1;
        Vec2 there;
        // The piece met there (-1: none holds the point).
        int piece_there = -1;
        bool shared = false;  // whether its piece lies on a shared part
    };

    // `side`: the points a side of a grid cell of the face; at a `level` above 0, of a block of 2^level x 2^level of
    // them, whose pieces have their points together (docs/gaze.md 13).
    struct RasterLevel {
        int side = 1, level = 0;
    };

    class FaceRaster {
    public:
        // For several levels at once, each with points of its own: a region is drawn once for all of them.
        FaceRaster(World& world, Face face, const std::vector<RasterLevel>& levels);

        // By piece: the first of its group (grouped_pieces) in the n-th of the levels.
        const std::vector<int>& groups(std::size_t n) const { return lattices_[n].groups; }

        // Finds the first faces along the direction out of the cell `outward` (in the cell's frame) for the points of
        // the pieces marked in asked[n] (by piece) for the n-th level, side x side a piece, each for an equal part of
        // it: a lattice shifted by `shift` in [0, 1)^2 of its spacing, on the face for the pieces that fill their grid
        // cell and in the piece's own area for the others. The same for groups and their blocks; the pieces of a group
        // are marked alike.
        void along(Vec3 outward, Vec2 shift, const std::vector<std::vector<char>>& asked);
        // What was found for a level, the same whatever other levels there are; valid until the next call.
        const std::vector<LookPoint>& points(std::size_t n) const { return lattices_[n].points; }

        long regions_drawn() const { return regions_drawn_; }

    private:
        // An affine function of the face's (s, t).
        struct Affine {
            Real at = 0, by_s = 0, by_t = 0;
            Real operator()(Vec2 st) const { return at + by_s * st.x + by_t * st.y; }
        };
        struct Front {
            Affine depth;
            int face = -1;
        };
        struct Partial {
            int piece = -1;  // the first of the group
            PiecePoints points;
            std::vector<int> pieces;  // by polygon of the points
        };
        struct Lattice {
            std::vector<int> groups;
            int merged = 1;                    // the grid cells a side of a block
            int across = 0, up = 0, side = 0;  // the lattice's points along s and t, and a side of a block
            Real per_s = 0, per_t = 0;         // the points of the lattice on a side of the whole face
            std::vector<int> blocks;           // the first piece of the group that fills the block, or -1
            std::vector<Partial> partial;  // the pieces that do not fill their grid cell, the groups not their block
            // The points: those of the lattice first, by `at` (or -1), then those of the partial pieces.
            std::vector<int> at;
            std::vector<LookPoint> points;
            std::size_t of_lattice = 0;
            std::vector<Real> depth;
            Real farthest = 0;  // of the depths
        };
        Lattice lattice(const RasterLevel& of) const;
        void place(Lattice* on, Vec2 shift, const std::vector<char>& asked) const;
        // Whether the region is the first that any point meets so far.
        bool draw(int cell, Vec3 d);
        // The same of one lattice's points in the box of the region's shadow.
        bool draw_on(Lattice* on, int cell, Vec2 lo, Vec2 hi) const;
        bool test(Lattice* on, int point, int cell) const;
        void locate(Lattice* on, Vec3 d);
        // A face met, asked of the world once: its cell's place, its own axes with their squares, its pieces.
        struct Landing {
            const Placement* at = nullptr;
            const PieceGrid* places = nullptr;
            Vec3 origin{}, eu{}, ev{};
            Real uu = 0, vv = 0;
        };
        const Landing& landing(int cell, int face);

        World& world_;
        const Face face_;
        const UnifiedCell& cell_;
        const FaceGeometry& geometry_;
        const PieceGrid& places_;
        Vec3 origin_{}, eu_{}, ev_{}, normal_{};
        // By piece: the piece on the other side of a shared part.
        std::vector<World::PieceAcross> other_side_;
        std::vector<Lattice> lattices_;
        std::unordered_map<std::uint64_t, Landing> landings_;
        Vec2 shift_;
        // The planes of the region in hand: those a line enters by, those it leaves by, those along it.
        std::vector<Front> front_;
        std::vector<Affine> back_, beside_;
        long regions_drawn_ = 0;
    };

}  // namespace bolt::gaze
