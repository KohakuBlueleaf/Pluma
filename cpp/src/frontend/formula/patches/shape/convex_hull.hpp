// The convex hull of points about a patch's plane.
#pragma once

#include <vector>

#include "bolt/core/frame.hpp"

namespace bolt::detail {

    // The vertices of the convex hull of the points (Andrew's monotone chain on their coordinates in the
    // patch's plane, `at`: the offsets from its centroid along t1 and t2), as the points themselves: exact for
    // the coordinates given (a point inside the hull or on one of its edges is dropped; the points that
    // coincide to the rounding of their coordinates, 4 eps of the largest, are one). A point or a segment gives
    // its one or its two ends.
    std::vector<Vec3> convex_hull(const std::vector<Vec3>& points, Vec3 centroid, const Frame& frame);

}  // namespace bolt::detail
