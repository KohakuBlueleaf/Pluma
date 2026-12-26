#include "open_surface.hpp"

#include <cmath>

namespace bolt::detail {

    namespace {

        // The length of the straight segment from p to q (two points of one plane) that lies inside the convex
        // planar polygon: the segment is clipped to the polygon in the plane flattened along the largest component
        // of the polygon's normal (an affine map: it keeps inside and the ratios of lengths along a line).
        Real length_inside(const Poly3& poly, Vec3 p, Vec3 q) {
            Vec3 n{};
            for (std::size_t i = 0; i < poly.size(); ++i) {
                n = n + cross(poly[i], poly[(i + 1) % poly.size()]);
            }
            const Real ax = std::abs(n.x), ay = std::abs(n.y), az = std::abs(n.z);
            const int drop = ax >= ay && ax >= az ? 0 : ay >= az ? 1 : 2;
            const auto flat = [&](Vec3 v) {
                return drop == 0 ? Vec2{v.y, v.z} : drop == 1 ? Vec2{v.x, v.z} : Vec2{v.x, v.y};
            };
            const auto turn = [](Vec2 a, Vec2 b, Vec2 c) {
                return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
            };
            std::vector<Vec2> f;
            for (const Vec3& v : poly) {
                f.push_back(flat(v));
            }
            Real twice = 0.0;
            for (std::size_t i = 0; i < f.size(); ++i) {
                twice += f[i].x * f[(i + 1) % f.size()].y - f[(i + 1) % f.size()].x * f[i].y;
            }
            const Real hand = twice >= 0.0 ? 1.0 : -1.0;
            const Vec2 fp = flat(p), fq = flat(q);
            Real t0 = 0.0, t1 = 1.0;
            for (std::size_t i = 0; i < f.size(); ++i) {
                const Vec2 a = f[i], b = f[(i + 1) % f.size()];
                // inside: hand * turn(a, b, x(t)) >= 0, linear in t
                const Real at0 = hand * turn(a, b, fp), at1 = hand * turn(a, b, fq);
                const Real slope = at1 - at0;
                if (slope == 0.0) {
                    if (at0 < 0.0) {
                        return 0.0;
                    }
                    continue;
                }
                const Real t = -at0 / slope;
                if (slope > 0.0) {
                    t0 = std::max(t0, t);
                } else {
                    t1 = std::min(t1, t);
                }
                if (!(t1 > t0)) {
                    return 0.0;
                }
            }
            return (t1 - t0) * length(q - p);
        }

    }  // namespace

    bool through_covered(const CoveredParts* covered, int face, Vec3 p, Vec3 q) {
        if (covered == nullptr || face < 0 || static_cast<std::size_t>(face) >= covered->size()) {
            return false;
        }
        const Vec3 lo{std::min(p.x, q.x), std::min(p.y, q.y), std::min(p.z, q.z)},
            hi{std::max(p.x, q.x), std::max(p.y, q.y), std::max(p.z, q.z)};
        for (const CoveredPart& c : (*covered)[static_cast<std::size_t>(face)]) {
            if (hi.x < c.lo.x - c.tol || lo.x > c.hi.x + c.tol || hi.y < c.lo.y - c.tol || lo.y > c.hi.y + c.tol ||
                hi.z < c.lo.z - c.tol || lo.z > c.hi.z + c.tol) {
                continue;
            }
            if (length_inside(c.poly, p, q) > c.tol) {
                return true;
            }
        }
        return false;
    }

}  // namespace bolt::detail
