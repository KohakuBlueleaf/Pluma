// The supports of the patches' reconstructions: which patches lie in the reach of one another.
#pragma once

#include <vector>

#include "../formula_patches.hpp"
#include "open_surface.hpp"

namespace bolt::detail {

    // The weight's reach of a surface patch is its own size in each of its two axes: its
    // support is the ellipse about its centroid, in its tangent plane, whose semi-axes are
    // twice the farther side of its fragments along its t1 and t2 (out to its neighbours'
    // centroids); a box's is the disc of its radius. `support_norm2` is the squared norm
    // of a point's offset in those units (the weight is nonzero below 1).
    Real support_norm2(const Patch& q, Vec3 point);

    // Two surface patches' supports meet: the distance of their centroids is less than the
    // sum of their extents along the line joining them.
    bool supports_meet(const Patch& a, const Patch& b);

    // The support of the reconstruction of every surface patch (9.3): the patch itself, the
    // patches that share an edge with it and those one more shared edge away, whose discs
    // meet its disc (the diagonal ones). Never a patch that is merely near: two patches on
    // the two sides of a thin wall or of a contact line are near and are not neighbours.
    // With `dark` (by patch: 1 where no light can ever arrive, see fix_support) a support
    // holds only patches of its own kind, and never reaches through a patch of the other
    // kind: light is discontinuous at the border of what can be lit and what cannot. And a lit patch's
    // support holds only the patches joined to it by OPEN surface within the reach: two patches (one hop or
    // two hops of the shared edges) are in each other's support when their supports meet along the shortest
    // path over open surface between their centroids (a straight segment where it is open, around a covered
    // part's corners where it is not: through a slit's opening within the reach it is in, around a wall
    // beyond it is out). `covered` is empty where nothing is covered.
    void build_support_of(std::vector<Patch>& patches, const std::vector<std::vector<int>>& adjacent,
                          const std::vector<char>* dark, const CoveredParts* covered);

}  // namespace bolt::detail
