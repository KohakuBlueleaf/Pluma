// Points uniform on a position piece (its polygons as one fan of triangles).
#pragma once

#include <vector>

#include "bolt/geometry/polygon.hpp"

namespace bolt::gaze {

    class PiecePoints {
    public:
        explicit PiecePoints(const ConvexSet& polygons);
        // The point of the numbers (u, v) in [0, 1)^2, by an area-preserving map: strata of u are strata of
        // the area. (Meaningless for a piece with no area.) `polygon`: which of the polygons holds it.
        Vec2 at(Real u, Real v, int* polygon = nullptr) const;
        // The area in the face's (s, t).
        Real area() const { return before_.empty() ? Real(0) : before_.back(); }

    private:
        struct Triangle {
            Vec2 a, b, c;
            int polygon = 0;
        };
        std::vector<Triangle> triangles_;
        std::vector<Real> before_;  // the area up to the end of each triangle
    };

}  // namespace bolt::gaze
