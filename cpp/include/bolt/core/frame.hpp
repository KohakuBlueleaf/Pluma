// The frame of a face (docs/implementation/interface.md 3.1): the unit vectors of the face's own two
// axes and its outward normal.
#pragma once

#include <cmath>
#include <utility>

#include "bolt/core/vec.hpp"

namespace bolt {

    struct Frame {
        Vec3 t1, t2, m;
    };

    // Two unit vectors that span the plane across the unit vector n.
    inline std::pair<Vec3, Vec3> across(Vec3 n) {
        const Real x = std::abs(n.x), y = std::abs(n.y), z = std::abs(n.z);
        const Vec3 axis = x <= y && x <= z ? Vec3{1, 0, 0} : y <= z ? Vec3{0, 1, 0} : Vec3{0, 0, 1};
        const Vec3 u = normalize(cross(axis, n));
        return {u, cross(n, u)};
    }

}  // namespace bolt
