// The cuts of a face (docs/implementation/interface.md 3, cuts): the segments in which one-sided surfaces cross its
// plane.
#pragma once

#include "bolt/geometry/polygon.hpp"

namespace bolt {

    // A segment of a face's plane, in the face's (s, t), and the side its surface looks to: the surface's normal laid
    // into the plane, a unit vector by its parts along the directions of eu and ev.
    struct SurfaceCut {
        Vec2 a, b, front;
    };

    // Shortens the cut to its stretch inside a convex polygon; false where there is none.
    bool hold(SurfaceCut& cut, const Polygon& convex);

}  // namespace bolt
