// The cuts of a cell's faces (docs/implementation/interface.md 3, cuts; 5.1, geometry): where the cell's own one-sided
// triangles cross a face's plane.
#pragma once

#include <vector>

#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/geometry/surface_cut.hpp"
#include "bolt/scene/types.hpp"

namespace bolt {

    // By face of `region`: the cuts, within the face's polygon, of the one-sided triangles of which the cell owns a
    // piece. A triangle that meets the plane in an edge gives one; one that lies in it or touches it with a corner
    // gives none.
    std::vector<std::vector<SurfaceCut>> surface_cuts(const Scene& scene, const std::vector<Piece>& pieces,
                                                      const Region& region);

}  // namespace bolt
