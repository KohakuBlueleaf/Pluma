// The convex hull of two flat convex polygons, and what has a part inside it (docs/implementation/readers.md 7.1, "What
// neighbours know of a lamp").
#pragma once

#include <array>
#include <span>
#include <vector>

#include "bolt/geometry/box_index.hpp"
#include "bolt/unified/geometry.hpp"

namespace bolt::front {

    class Shaft {
    public:
        // Of the polygon `a` (also one point, or two) in the plane across `na`, and `b` in the plane across `nb`. What
        // is in front of either plane by no more than `touch` lies in that plane; what reaches in from another side by
        // no more than that at `b`, and by as much less as the hull is narrower on the way to `a`, only touches it.
        Shaft(std::span<const Vec3> a, Vec3 na, std::span<const Vec3> b, Vec3 nb, Real touch);
        // Of `a` and of the convex cone of directions whose edges are `far` (in their order, three at least), none of
        // which falls below the plane of `a`: without end.
        Shaft(std::span<const Vec3> a, Vec3 na, std::span<const Vec3> far, Real touch);

        // The same in the frame of a cell.
        Shaft in(const Placement& frame) const;

        // False only where nothing of the box, or of the hull of the points, is inside.
        bool meets(const Box3& box) const;
        bool meets(std::span<const Vec3> points) const;
        // Whether the triangle has a part inside.
        bool holds_part_of(const std::array<Vec3, 3>& triangle) const;

    private:
        // The half-space normal . (x - origin_) <= offset, and tilted . (x - origin_) < inside without what only
        // touches.
        struct Side {
            Vec3 normal{};
            Real offset = 0;
            Vec3 tilted{};
            Real inside = 0;
        };
        // `along`: how the width of a touch grows towards `b`; null for the planes of the two.
        void bounded_by(Vec3 normal, const Vec3* along);
        void take_box();

        Vec3 origin_{};
        Real touch_ = 0, whole_ = 0;
        std::vector<Vec3> corners_;  // from the origin
        std::vector<Vec3> far_;      // directions
        std::vector<Side> sides_;
        Box3 box_;
    };

}  // namespace bolt::front
