// The two sides of the cuts of a part (docs/implementation/interface.md 3, cuts and the raster).
// Private to backend/interface.
#pragma once

#include <vector>

#include "bolt/geometry/plane.hpp"
#include "bolt/geometry/surface_cut.hpp"

namespace bolt::interface_build {

    // The cuts in the coordinates of plane `from` carried to those of plane `to` (the same plane).
    std::vector<SurfaceCut> carry(const std::vector<SurfaceCut>& cuts, const PlaneCoords& from, const PlaneCoords& to);

    // Where a part lies behind the nearest of `cuts` (all in the face's (s, t), each held to the part here): the
    // squares that meet the part, of a raster of side x side over the bounding rectangle of the face's polygon, whose
    // centres do. Empty where no cut crosses the part.
    ConvexSet behind_cuts(const std::vector<SurfaceCut>& cuts, const ConvexSet& part, const Polygon& face,
                          const PlaneCoords& plane, int side);

}  // namespace bolt::interface_build
