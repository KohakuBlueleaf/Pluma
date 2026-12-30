// A line against a triangle: the ONE test of the front ends and of the path tracer without cells
// (docs/implementation/ownership.md 2, "A line on an edge").
#pragma once

#include <array>
#include <cmath>

#include "bolt/core/vec.hpp"

namespace bolt {

    // On which side of the origin the edge from a to b goes by: twice the signed area of (0, a, b); 0 when the origin
    // lies on the edge's line. The SIGN is exact, and side_of_edge(b, a) = -side_of_edge(a, b): two rounded products
    // are never in the wrong order, and where they are equal what the rounding took of each decides.
    inline Real side_of_edge(Vec2 a, Vec2 b) {
        const Real p = a.x * b.y, q = a.y * b.x;
        return p != q ? p - q : std::fma(a.x, b.y, -p) - std::fma(a.y, b.x, -q);
    }

    // Whether the origin lies in the closed triangle of the plane with the corners c; `sides` its three edges' sides,
    // the k-th of the edge across from the corner k. Never in a triangle without area.
    inline bool origin_in_triangle(const std::array<Vec2, 3>& c, Vec3& sides) {
        const Real u = side_of_edge(c[1], c[2]), v = side_of_edge(c[2], c[0]);
        if ((u < 0 && v > 0) || (u > 0 && v < 0)) {
            return false;
        }
        const Real w = side_of_edge(c[0], c[1]);
        sides = {u, v, w};
        return !((u < 0 || v < 0 || w < 0) && (u > 0 || v > 0 || w > 0)) && u + v + w != 0;
    }

    // A line's direction as the test needs it, made once a line: the axis it runs along most, and the shear that
    // brings it onto that axis.
    class LineShear {
    public:
        explicit LineShear(Vec3 d)
            : axis_(std::abs(d.x) >= std::abs(d.y) && std::abs(d.x) >= std::abs(d.z) ? 0
                    : std::abs(d.y) >= std::abs(d.z)                                 ? 1
                                                                                     : 2) {
            const Vec3 r = turned(d);
            scale_ = Real(1) / r.z;
            shear_ = {r.x * scale_, r.y * scale_};
        }

        // Whether the line o + t d meets the closed triangle p at t > 0 strictly, and t.
        bool meets(Vec3 o, const std::array<Vec3, 3>& p, Real& t) const {
            const std::array<Vec3, 3> c{turned(p[0] - o), turned(p[1] - o), turned(p[2] - o)};
            Vec3 s;
            if (!origin_in_triangle({across(c[0]), across(c[1]), across(c[2])}, s)) {
                return false;
            }
            t = (s.x * c[0].z + s.y * c[1].z + s.z * c[2].z) * scale_ / (s.x + s.y + s.z);
            return t > 0;
        }

    private:
        // The coordinates in turn, that along the line last.
        Vec3 turned(Vec3 q) const { return axis_ == 2 ? q : axis_ == 0 ? Vec3{q.y, q.z, q.x} : Vec3{q.z, q.x, q.y}; }
        // Where the corner goes by the line: made of the line and the corner alone.
        Vec2 across(Vec3 q) const { return {q.x - shear_.x * q.z, q.y - shear_.y * q.z}; }

        int axis_;
        Real scale_ = 0;
        Vec2 shear_;
    };

}  // namespace bolt
