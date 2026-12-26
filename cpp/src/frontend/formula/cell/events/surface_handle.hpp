// The handle of a cell's own event at a place on one of its pieces.
#pragma once

#include "../../geometry/formula_geometry.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/unified/unified_cell.hpp"

namespace bolt::detail {

    // The handle of the cell's own event on the piece `piece` at `point` (a point of the piece,
    // `side` the unit normal of the side the line leaves from), made from the piece itself and
    // never from the fragment alone: the base cell's answer to a probe that meets the piece
    // there. A surface lying in a face is met by a line entering by its face at the point's face
    // coordinates (the cell's answer at an entry is that surface, at distance 0); any other by a
    // line from `reach` above the side, back along the normal. The tries: the place with the
    // piece's own reach, the place with a hundredth of it (an occluder nearer than the reach),
    // the piece's centroid with the reach (a place at the border of its triangle, which a
    // rounding puts outside), and the piece's FRONT at its centroid (the handle of a leaving
    // line does not name the side: the base cell skips the piece's plane). False when none meets
    // the piece (a hole of a partly covered surface at all of them).
    bool surface_handle(const RayPart& base, const CellGeometry& geometry, const Piece& piece, int index, Vec3 point,
                        Vec3 side, Real reach, Handle* handle, int& probes);

}  // namespace bolt::detail
