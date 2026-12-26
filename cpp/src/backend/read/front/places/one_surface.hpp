// Whether two points lie on one surface, by their normals and the way between them (docs/read_halves.md 4d).
#pragma once

#include <algorithm>
#include <cmath>

#include "bolt/core/vec.hpp"

namespace bolt::front {

    // How far a point with the normal m, `way` from one with the normal n, is off the surface of that one: 0 on one
    // surface, 1 and more on another. A surface that bends from n to m leaves the plane by a sine of no more than that
    // turn; what the way leaves it by beyond that counts against the sine of the most that two normals that look the
    // same way are turned. (A wall behind a board looks the same way and is another surface, however far either sees.)
    inline Real off_surface(Vec3 way, Vec3 n, Vec3 m, Real facing) {
        const Real r = length(way);
        if (!(r > 0)) {
            return 0;
        }
        return std::max(Real(0), std::abs(dot(way, n)) / r - length(m - n)) / std::sqrt(1 - facing * facing);
    }

}  // namespace bolt::front
