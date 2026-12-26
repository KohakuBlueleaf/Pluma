#include "bolt/backend/carry/unfound/unfound.hpp"

#include "bolt/core/vec.hpp"

namespace bolt {

    namespace {

        // The columns of 1 + h T of a turn T, a step h toward the light.
        struct Step {
            Vec3 a, b, c;
            Step(const std::array<Vec3, 3>& turn, Real h)
                : a(Vec3{1.0, 0.0, 0.0} + h * turn[0]), b(Vec3{0.0, 1.0, 0.0} + h * turn[1]),
                  c(Vec3{0.0, 0.0, 1.0} + h * turn[2]) {}
            Real determinant() const { return dot(a, cross(b, c)); }
        };

    }  // namespace

    ArrivalPlace ArrivalPlace::seen_from(Vec3 x) const {
        const Vec3 d = x - at;
        const Real h = dot(d, from);
        const Vec3 across = d - h * from;
        // The curvatures there are (1 + h T)^-1 T.
        const Step step(turn, h);
        const Real det = step.determinant();
        const Vec3 bc = cross(step.b, step.c), ca = cross(step.c, step.a), ab = cross(step.a, step.b);
        const auto solve = [&](Vec3 v) { return (1.0 / det) * Vec3{dot(bc, v), dot(ca, v), dot(ab, v)}; };
        ArrivalPlace out = *this;
        out.at = x;
        if (!(det > 0.0)) {
            return out;  // beyond where the light gathers: its direction there is not a turn of this one
        }
        for (std::size_t k = 0; k < turn.size(); ++k) {
            out.turn[k] = solve(turn[k]);
        }
        out.from = normalize(from + across.x * out.turn[0] + across.y * out.turn[1] + across.z * out.turn[2]);
        return out;
    }

    Real ArrivalPlace::spread(Vec3 x) const {
        const Vec3 d = x - at;
        if (bent) {
            const Real det = Step(turn, dot(d, from)).determinant();
            return det > 0.0 ? Real(1.0) / det : Real(0.0);
        }
        const Vec3 way = from - x;
        const Real square = dot(way, way);
        return far ? Real(1.0) : (square > 0.0 ? Real(1.0) / square : Real(0.0));
    }

}  // namespace bolt
