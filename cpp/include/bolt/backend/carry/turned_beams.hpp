// Beams of light between four lines that came the same way, where they land: what an event under them is given
// (docs/read_halves.md 3c).
#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/core/vec.hpp"

namespace bolt {

    // The four corners in their order round it, in the world: where they landed, the unit direction each came by and
    // the geometric normal there.
    struct TurnedBeam {
        int cell = -1;
        std::array<Vec3, 4> at, along, normal;
        Colour flux{};
        // Of a parallelogram the parts of its two sides, the first from corner 0 to 1, over which the light falls to
        // nothing at both ends, over the rest of the side (0: none, it is even up to the border).
        Vec2 fall{};
        // No four lines say how the surface between the corners bends.
        bool alone = false;
        // Only what is wide at the event answers to it: what a narrow lobe sends on of it is a beam of its own where it
        // lands.
        bool goes_on = false;
    };

    // The beams by where they lie. Neighbours that share two corners share the wall between them, so a sheet of beams
    // covers its receiver without a gap and without an overlap.
    class TurnedBeams {
    public:
        struct Light {
            // Toward the light, and the irradiance across the beam.
            Vec3 toward;
            Colour irradiance;
            // TurnedBeam::goes_on.
            bool goes_on = false;
        };

        TurnedBeams() = default;
        TurnedBeams(int cells, std::vector<TurnedBeam> beams);
        bool empty() const { return beams_.empty(); }
        // The light of every beam over the point x of a surface of the cell, whose geometric normal there is `normal`,
        // appended to `out`. `matt`: the surface answers by the cosine alone, so what counts is the light on it, which
        // a beam's middle direction gives as well as the one at x.
        void at(int cell, Vec3 x, Vec3 normal, bool matt, std::vector<Light>* out) const;

        // A rectangle of a surface: its middle, its two sides from there, and its normal.
        struct Rectangle {
            Vec3 middle, along, across, normal;
        };
        // The beams that may lie over some of the rectangle, for so many places on it that ask for the same ones
        // together; nothing where that is no less work than to ask for each place.
        std::optional<std::vector<int>> over(int cell, const Rectangle& on, long places) const;
        // As `at`, of the beams `among` alone.
        void at(std::span<const int> among, Vec3 x, Vec3 normal, bool matt, std::vector<Light>* out) const;

    private:
        struct Box {
            Vec3 lo, hi;
        };
        // A beam as a place is held against it.
        struct Shape {
            // The middle; the walls through two corners along the light: seen from it, wall.x is `at` or more within
            // them; and the normal of the plane of the corners, and how far off it the surface between them may lie,
            // by the bend their normals show.
            Vec3 origin;
            std::array<Vec3, 4> wall;
            std::array<Real, 4> at{};
            Vec3 normal;
            Real bend = 0;
            // No place of it is farther from the middle.
            Real radius = 0;
            Vec2 fall{};
            // As if all came by the middle direction, evenly.
            Light middle;
            Vec3 area;
        };
        // A box of space cut in half across `axis`, the half below the next node and the other `other` nodes on; a leaf
        // (axis -1) names the beams that may lie over some of it.
        struct Node {
            int axis = -1, other = 0;
            Real cut = 0;
            std::size_t first = 0, count = 0;
        };
        static Shape shape_of(const TurnedBeam& beam);
        // Whether the beam lies over none of the box, some or all of it.
        enum class Covers { NONE, SOME, ALL };
        static Covers covers(const Shape& shape, const Box& box);
        struct Index {
            std::vector<Node> nodes;
            std::vector<int> named;
        };
        // `above`: how many beams the last boxes it was cut out of held, the nearest first.
        static constexpr std::size_t IDLE = 3;
        using Above = std::array<std::size_t, IDLE>;
        Index build(const Box& box, const std::vector<int>& beams, Above above) const;

        std::vector<TurnedBeam> beams_;
        std::vector<Shape> shapes_;
        // By cell: the index of its beams, and the box round them.
        std::vector<Index> index_;
        std::vector<Box> boxes_;
    };

}  // namespace bolt
