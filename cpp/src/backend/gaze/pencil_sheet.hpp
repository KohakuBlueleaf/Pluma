// The lines of a source without extent as a square of equal measure: every part of the square stands
// for the same share of the pencil's solid angle (a point, a spot) or area (a directional light).
#pragma once

#include <algorithm>
#include <utility>
#include <vector>

#include "bolt/unified/unified_cell.hpp"

namespace bolt::gaze {

    // A square tile of a sheet: its corner of least coordinates and its side.
    struct SheetTile {
        Vec2 corner;
        Real side = 1;
        Vec2 at(Vec2 u) const { return {corner.x + side * u.x, corner.y + side * u.y}; }
    };

    // A convex polygon of the world that wants lines: the faces by which light enters a cell.
    struct Wanted {
        std::vector<Vec3> corners;
        Vec3 normal{};  // outward: light enters against it
        // The lines it asks for.
        Real lines = 0;
        // The largest share of the light entering by it that a sharp surface sends on.
        Real turns = 0;
    };

    class PencilSheet {
    public:
        // The sheets of a pencil of the cell, in the world: two for a sphere of directions, else one. Of
        // parallel lines those through the sphere (`centre`, `radius`, world) that is to be lit.
        static std::vector<PencilSheet> of(const SourcePencil& pencil, const Placement& placement, Vec3 centre,
                                           Real radius);

        // The line that stands for a tile, by the number pairs u and v: where it starts, its direction, and
        // the flux of the whole tile. Its place is drawn in proportion to the pencil's angular law; `v` turns
        // a line of a sun with a width.
        struct SheetLine {
            Vec3 origin{}, direction{};
            Colour flux{};
        };
        SheetLine line(const SheetTile& tile, Vec2 u, Vec2 v) const;

        // Where the line at a place of the square starts, and its direction.
        std::pair<Vec3, Vec3> at(Vec2 u) const {
            return from_point_ ? std::pair{origin_, direction(u)} : std::pair{place(u) - back_ * axis_, axis_};
        }

        // The measure of the whole square, and the measure a wanted polygon takes of it; 0 where the
        // lines do not come from its outer side.
        Real measure() const { return measure_; }
        // The largest channel of the flux a unit of the measure stands for, where the angular law is 1.
        Real strength() const { return std::max({strength_.x, strength_.y, strength_.z}); }
        Real measure_of(const Wanted& wanted) const;
        // The measure of the square on the longest side of the polygon as the lines see it.
        Real longest_square(const Wanted& wanted) const;
        // Whether a line of the tile can meet the polygon (true also for some tiles near it).
        bool meets(const SheetTile& tile, const Wanted& wanted) const;
        // Where the lines start; none for a directional light.
        bool from_point() const { return from_point_; }
        Vec3 origin() const { return origin_; }
        // Whether a line from elsewhere can go the way of one of its lines: a sun with a width.
        bool can_be_met() const { return width_ > 0; }

    private:
        Vec3 direction(Vec2 u) const;
        Vec3 place(Vec2 u) const;

        bool from_point_ = true;
        Vec3 origin_{}, t1_{}, t2_{}, axis_{}, law_axis_{};
        // From a point: 1 - cos of the cone's half angle. Parallel: the radius of the disc.
        Real opening_ = 0, radius_ = 0, measure_ = 0;
        // Of a sun with a width: 1 - cos of its half angle, and how far its lines leave their place on the
        // way through the sphere.
        Real width_ = 0, astray_ = 0, back_ = 0;
        Real law_at(Vec3 d) const;
        std::function<Real(Real)> law_;
        Colour strength_{};
    };

}  // namespace bolt::gaze
