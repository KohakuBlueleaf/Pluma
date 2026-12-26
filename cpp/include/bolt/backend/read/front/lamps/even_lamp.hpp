// A lamp whose light is all given by flat polygons of even radiance, and what such a polygon sends to a point in closed
// form (docs/implementation/readers.md 7.1, "What neighbours know of a lamp").
#pragma once

#include <span>
#include <vector>

#include "bolt/unified/unified_cell.hpp"

namespace bolt::front {

    // Whether every point the source's connection gives is one a line can reach: a lamp with extent and nothing else.
    bool has_extent_alone(const Source& source);

    // In the world; the corners counter-clockwise about the normal, on the side it sends light to.
    struct EvenFlat {
        std::vector<Vec3> corners;
        Vec3 normal{};
        Colour radiance{};
    };

    // The polygons of the cell's source; none where they are not all of its light, or not even. Triangles that lie in
    // one plane, are equally bright and make a convex polygon together are one.
    std::vector<EvenFlat> even_flats(const UnifiedCell& cell);

    // Puts a triangle to the first of the polygons that lies in its plane, sends as much and stays convex with it, or
    // behind them as one of its own.
    void join(std::vector<EvenFlat>* flats, const std::vector<Vec3>& triangle, Vec3 normal, Colour radiance);
    // A polygon of a cell's frame in the world.
    EvenFlat placed(EvenFlat flat, const Placement& placement);

    // The integral of the direction over the solid angle in which x sees the convex polygon above the planes across
    // `normal` and `ground` through x (Lambert's sum over the edges). The polygon turns to x the side it sends light
    // to.
    Vec3 seen_moment(std::span<const Vec3> corners, Vec3 x, Vec3 normal, Vec3 ground);

    // The irradiance of such polygons on a surface at x whose law's normal and own are `normal` and `ground`, if
    // nothing stood in the way.
    Colour unshadowed(std::span<const EvenFlat> flats, Vec3 x, Vec3 normal, Vec3 ground);

    // The part of a convex polygon in front of the plane.
    std::vector<Vec3> in_front(std::span<const Vec3> polygon, Vec3 point, Vec3 normal);

}  // namespace bolt::front
