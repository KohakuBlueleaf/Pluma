// A convex polygon of a face as a point sees it: its solid angle, and points of it drawn evenly by solid angle
// (docs/gaze.md 7).
#pragma once

#include <vector>

#include "bolt/unified/unified_cell.hpp"
#include "bolt/unified/entries.hpp"
#include "bolt/unified/geometry.hpp"

namespace bolt::gaze {

    // The solid angle of a convex polygon (face coordinates) from x, in the frame of the face's cell, seen from the
    // side the face's normal points to; from the other side, or from its plane, 0.
    Real solid_angle_of(const FaceGeometry& face, const Polygon& polygon, Vec3 x);

    class SeenPolygon {
    public:
        SeenPolygon(const FaceGeometry& face, const Polygon& polygon, Vec3 x);

        Real solid_angle() const { return up_to_.empty() ? Real(0) : up_to_.back(); }
        // The point (face coordinates) that the numbers give; the solid angle must be above 0.
        Vec2 at(Real t, Vec2 u) const;

    private:
        const FaceGeometry* face_;
        const Polygon* polygon_;
        Vec3 x_;
        // The triangles of the fan from the first corner: twice the area times the distance of the plane, and the
        // solid angle of them and those before.
        std::vector<Real> volume_, up_to_;
    };

    // The directions from the world point x to the first n points of a pattern on a piece of the cell's face, even by
    // solid angle and turned by `turn` (three numbers of [0, 1)); returns the piece's solid angle (0: none are added).
    Real directions_to(const UnifiedCell& cell, const EntryPiece& piece, Vec3 x, int n, Vec3 turn,
                       std::vector<Vec3>* directions);

}  // namespace bolt::gaze
