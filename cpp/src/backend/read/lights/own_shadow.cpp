#include "own_shadow.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/core/numerics.hpp"

namespace bolt::light_maps {

    namespace {

        // A triangle that a cone may be made of: opaque with one constant cover, and not the receiving
        // triangle (by identity, even when round-off moves the point off its plane).
        bool may_shadow(const LentTriangle& t, const Answer& event) {
            return !(t.key == event.visibility.key || t.cover_varies || t.cover != 1);
        }

        // The point (the origin) lies in the plane of the triangle a, b, c to within the rounding of its position:
        // the triangle subtends no area. `side` is the offset of the plane's normal from the point, positive when
        // the point lies on the side the winding faces.
        bool in_plane(Vec3 a, Vec3 b, Vec3 c, Real& side) {
            const Vec3 n = cross(b - a, c - a);
            side = dot(a, n);
            const Real slack = numerics().gather_in_face * length(n) * (length(a) + length(b - a) + length(c - a));
            return std::abs(side) <= slack;
        }

        // The support plane (7.2): whether every vertex v of every triangle that a cone may be made of lies on
        // or below the plane of the point x, n . (v - x) <= -support_round sum |(v - x)_i n_i|. A triangle
        // through the point's plane that local_shadows skips does not count against it. Made once for the event.
        bool support_below(const UnifiedCell& cell, const Answer& event, EventShadows& shadows,
                           OwnShadowCounts& counts) {
            if (shadows.support_tested) {
                return shadows.support_clear;
            }
            shadows.support_tested = shadows.support_clear = true;
            ++counts.support_events;
            const Vec3 x = event.point;
            const Vec3 n = event.visibility.geometric_normal;
            for (const LentTriangle& t : cell.abilities.triangles) {
                if (!may_shadow(t, event)) {
                    continue;
                }
                ++counts.support_triangles;
                bool below = true;
                for (const Vec3 v : t.p) {
                    const Vec3 d = v - x;
                    const Real size = std::abs(d.x * n.x) + std::abs(d.y * n.y) + std::abs(d.z * n.z);
                    below = below && dot(d, n) <= -numerics().support_round * size;
                }
                Real side = 0;
                if (!below && !in_plane(t.p[0] - x, t.p[1] - x, t.p[2] - x, side)) {
                    shadows.support_clear = false;
                    break;
                }
            }
            counts.support_events_clear += shadows.support_clear;
            return shadows.support_clear;
        }

    }  // namespace

    void local_shadows(const UnifiedCell& cell, const PencilView& pv, const Answer& event, Real width,
                       EventShadows& shadows, ShadowMask& mask, OwnShadowCounts& counts) {
        const Vec3 L = cell.placement.to_local_direction(-1 * pv.forward);
        const Vec3 U = width * cell.placement.to_local_direction(normalize(pv.ax));
        const Vec3 V = width * cell.placement.to_local_direction(normalize(pv.ay));
        // Only subtract directions on the receiver's outgoing geometric
        // hemisphere. The other side keeps the original map estimate.
        const Vec3 normal = event.visibility.geometric_normal;
        const Vec3 horizon{dot(U, normal), dot(V, normal), dot(L, normal)};
        if (!(horizon.z > 0)) {
            ++counts.away;
            return;
        }
        if (support_below(cell, event, shadows, counts)) {
            ++counts.support_clear;
            return;
        }
        if (!shadows.made) {
            shadows.made = true;
            const Vec3 x = event.point;
            for (const LentTriangle& t : cell.abilities.triangles) {
                if (!may_shadow(t, event)) {
                    continue;
                }
                const Vec3 a = t.p[0] - x, b = t.p[1] - x, c = t.p[2] - x;
                Real h = 0;
                if (in_plane(a, b, c, h)) {
                    continue;
                }
                shadows.triangles.push_back({a, b, c, cross(a, b), cross(b, c), cross(c, a), h > 0});
            }
        }
        const auto excluded = [](Vec3 p) { return p.z + Real(0.5) * (std::abs(p.x) + std::abs(p.y)) <= 0; };
        for (const EventShadows::Triangle& t : shadows.triangles) {
            if (std::max({dot(t.a, L), dot(t.b, L), dot(t.c, L)}) <= 0) {
                continue;
            }
            const auto plane = [&](Vec3 edge) {
                const Vec3 p{dot(U, edge), dot(V, edge), dot(L, edge)};
                return t.positive ? p : -1 * p;
            };
            // The cone goes at the first edge that excludes it.
            const Vec3 first = plane(t.ab);
            if (excluded(first)) {
                continue;
            }
            const Vec3 second = plane(t.bc);
            if (excluded(second)) {
                continue;
            }
            const Vec3 third = plane(t.ca);
            if (!excluded(third)) {
                mask.add({first, second, third, horizon}, counts);
            }
        }
    }

}  // namespace bolt::light_maps
