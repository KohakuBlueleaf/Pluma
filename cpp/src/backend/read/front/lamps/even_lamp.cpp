#include "bolt/backend/read/front/lamps/even_lamp.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "bolt/core/numerics.hpp"

namespace bolt::front {

    namespace {

        bool same(Vec3 a, Vec3 b) {
            return a.x == b.x && a.y == b.y && a.z == b.z;
        }

        // Puts the triangle to the polygon where they share an edge and stay convex together.
        bool joins(EvenFlat* flat, const std::vector<Vec3>& triangle) {
            std::vector<Vec3>& c = flat->corners;
            const std::size_t n = c.size();
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t k = 0; k < 3; ++k) {
                    if (!same(c[i], triangle[(k + 1) % 3]) || !same(c[(i + 1) % n], triangle[k])) {
                        continue;
                    }
                    const Vec3 apex = triangle[(k + 2) % 3];
                    // The corners about the new one, in their order; no turn is to the right.
                    const Vec3 before = c[(i + n - 1) % n], a = c[i], b = c[(i + 1) % n], after = c[(i + 2) % n];
                    const auto left = [&](Vec3 p, Vec3 q, Vec3 r) {
                        return dot(cross(q - p, r - q), flat->normal) >= 0;
                    };
                    if (!left(before, a, apex) || !left(a, apex, b) || !left(apex, b, after)) {
                        return false;
                    }
                    c.insert(c.begin() + static_cast<std::ptrdiff_t>(i) + 1, apex);
                    return true;
                }
            }
            return false;
        }

    }  // namespace

    bool has_extent_alone(const Source& s) {
        return !s.toward_rays && s.unmapped.empty() &&
               std::all_of(s.pencils.begin(), s.pencils.end(),
                           [](const SourcePencil& p) { return p.in_field || p.spacing > 0; });
    }

    std::vector<EvenFlat> even_flats(const UnifiedCell& cell) {
        std::vector<EvenFlat> out;
        const Source& source = cell.source;
        const std::vector<AnalyticEmitter>& emitters = cell.abilities.emitters;
        if (!cell.abilities.has(Ability::ANALYTIC_SOURCE) || !source.toward_complete || !source.toward ||
            source.toward_rays || source.volume ||
            std::any_of(emitters.begin(), emitters.end(), [](const AnalyticEmitter& e) { return e.covered; })) {
            return out;
        }
        for (const AnalyticEmitter& e : emitters) {
            join(&out, e.vertices, e.normal, e.radiance);
        }
        for (EvenFlat& flat : out) {
            flat = placed(std::move(flat), cell.placement);
        }
        return out;
    }

    void join(std::vector<EvenFlat>* flats, const std::vector<Vec3>& triangle, Vec3 normal, Colour radiance) {
        const auto fits = [&](EvenFlat& flat) {
            return triangle.size() == 3 && same(flat.radiance, radiance) &&
                   1 - dot(flat.normal, normal) <= numerics().plane_group_normal && joins(&flat, triangle);
        };
        if (std::none_of(flats->begin(), flats->end(), fits)) {
            flats->push_back({triangle, normal, radiance});
        }
    }

    EvenFlat placed(EvenFlat flat, const Placement& placement) {
        for (Vec3& c : flat.corners) {
            c = placement.to_world(c);
        }
        flat.normal = placement.to_world_direction(flat.normal);
        return flat;
    }

    std::vector<Vec3> in_front(std::span<const Vec3> polygon, Vec3 point, Vec3 normal) {
        std::vector<Vec3> out;
        for (std::size_t i = 0; i < polygon.size(); ++i) {
            const Vec3 p = polygon[i], q = polygon[(i + 1) % polygon.size()];
            const Real hp = dot(normal, p - point), hq = dot(normal, q - point);
            if (hp > 0) {
                out.push_back(p);
            }
            if ((hp > 0) != (hq > 0)) {
                out.push_back(p + (hp / (hp - hq)) * (q - p));
            }
        }
        return out;
    }

    Vec3 seen_moment(std::span<const Vec3> corners, Vec3 x, Vec3 normal, Vec3 ground) {
        if (!same(normal, ground) &&
            std::any_of(corners.begin(), corners.end(), [&](Vec3 c) { return dot(ground, c - x) < 0; })) {
            const std::vector<Vec3> above = in_front(corners, x, ground);
            return above.size() < 3 ? Vec3{} : seen_moment(above, x, normal, normal);
        }
        // From x, and cut at the horizon: each side of the polygon gives its part above, and the cut one side more.
        Vec3 sum{}, leaves{}, enters{};
        bool cut = false;
        const auto side = [&](Vec3 p, Vec3 q) {
            const Vec3 axis = cross(p, q);
            const Real size = length(axis);
            if (size > 0) {
                sum = sum + (Real(0.5) * std::atan2(size, dot(p, q)) / size) * axis;
            }
        };
        const std::size_t n = corners.size();
        Vec3 p = corners[n - 1] - x;
        Real hp = dot(normal, p);
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3 q = corners[i] - x;
            const Real hq = dot(normal, q);
            if (hp > 0 && hq > 0) {
                side(p, q);
            } else if (hp > 0 || hq > 0) {
                const Vec3 at = p + (hp / (hp - hq)) * (q - p);
                cut = true;
                if (hp > 0) {
                    leaves = at;
                    side(p, at);
                } else {
                    enters = at;
                    side(at, q);
                }
            }
            p = q;
            hp = hq;
        }
        if (cut) {
            side(leaves, enters);
        }
        // Counter-clockwise about its normal, which looks at x, the polygon runs clockwise as seen along the
        // directions.
        return -1.0 * sum;
    }

    Colour unshadowed(std::span<const EvenFlat> flats, Vec3 x, Vec3 normal, Vec3 ground) {
        Colour sum{};
        for (const EvenFlat& flat : flats) {
            if (dot(flat.normal, x - flat.corners.front()) > 0) {
                const Real cosine = dot(seen_moment(flat.corners, x, normal, ground), normal);
                sum = sum + std::max(cosine, Real(0)) * flat.radiance;
            }
        }
        return sum;
    }

}  // namespace bolt::front
