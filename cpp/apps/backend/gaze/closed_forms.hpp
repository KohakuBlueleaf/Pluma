// Closed forms of the light that arrives at a point, for the programs that hold the gaze against truths
// that do not come from it (docs/gaze.md 9). Written from the geometry alone: no cell, carrier or table is
// asked. Header only.
#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/geometry/polygon.hpp"

namespace bolt::truth {

    using Corners = std::vector<Vec3>;

    // The part of a planar convex polygon on the side n . (p - q) >= 0 of a plane.
    inline Corners cut(const Corners& p, Vec3 q, Vec3 n) {
        Corners out;
        for (std::size_t i = 0; i < p.size(); ++i) {
            const Vec3 a = p[i], b = p[(i + 1) % p.size()];
            const Real da = dot(n, a - q), db = dot(n, b - q);
            if (da >= 0.0) {
                out.push_back(a);
            }
            if ((da > 0.0 && db < 0.0) || (da < 0.0 && db > 0.0)) {
                out.push_back(a + (da / (da - db)) * (b - a));
            }
        }
        return out;
    }

    // The part of `target` seen from x through the convex window: cut by the planes through x and the
    // window's edges.
    inline Corners seen_through(Vec3 x, Corners target, const Corners& window) {
        Vec3 middle{};
        for (const Vec3& w : window) {
            middle = middle + (1.0 / static_cast<Real>(window.size())) * w;
        }
        for (std::size_t i = 0; i < window.size() && !target.empty(); ++i) {
            Vec3 n = cross(window[i] - x, window[(i + 1) % window.size()] - x);
            if (dot(n, middle - x) < 0.0) {
                n = -1.0 * n;
            }
            target = cut(target, x, n);
        }
        return target;
    }

    // The view share of a polygon from the point x of a surface of normal n: the irradiance it gives with
    // radiance 1, over pi (Lambert's sum over the edges, the polygon cut at the horizon of x).
    inline Real view_share(Vec3 x, Vec3 n, const Corners& polygon) {
        const Corners p = cut(polygon, x, n);
        Real sum = 0.0;
        for (std::size_t i = 0; i < p.size(); ++i) {
            const Vec3 a = normalize(p[i] - x), b = normalize(p[(i + 1) % p.size()] - x);
            const Vec3 c = cross(a, b);
            const Real sine = length(c);
            if (sine > 0.0) {
                sum += std::atan2(sine, dot(a, b)) * dot(n, c) / sine;
            }
        }
        return std::fabs(sum) / (2.0 * PI);
    }

    // The rectangle [lo, hi] across the axis a (lo and hi agree on it).
    inline Corners rectangle(Vec3 lo, Vec3 hi) {
        if (lo.x == hi.x) {
            return {lo, {lo.x, hi.y, lo.z}, hi, {lo.x, lo.y, hi.z}};
        }
        if (lo.y == hi.y) {
            return {lo, {hi.x, lo.y, lo.z}, hi, {lo.x, lo.y, hi.z}};
        }
        return {lo, {hi.x, lo.y, lo.z}, hi, {lo.x, hi.y, lo.z}};
    }

    // The mean of f over a polygon of the plane, each triangle of its fan cut in four `levels` times and
    // read at the centroids.
    template <class F> Colour mean_over(const Polygon& p, int levels, const F& f) {
        struct Triangle {
            Vec2 a, b, c;
        };
        std::vector<Triangle> work;
        for (std::size_t i = 1; i + 1 < p.size(); ++i) {
            work.push_back({p[0], p[i], p[i + 1]});
        }
        for (int l = 0; l < levels; ++l) {
            std::vector<Triangle> finer;
            for (const Triangle& t : work) {
                const Vec2 ab = 0.5 * (t.a + t.b), bc = 0.5 * (t.b + t.c), ca = 0.5 * (t.c + t.a);
                finer.insert(finer.end(), {{t.a, ab, ca}, {ab, t.b, bc}, {ca, bc, t.c}, {ab, bc, ca}});
            }
            work = std::move(finer);
        }
        Colour sum{};
        Real weight = 0.0;
        for (const Triangle& t : work) {
            const Real w = std::fabs(cross(t.b - t.a, t.c - t.a));
            sum = sum + w * f((1.0 / 3.0) * (t.a + t.b + t.c));
            weight += w;
        }
        return (1.0 / weight) * sum;
    }

    // A glass ball between a floor point and the light: the share of the light of a rectangle that arrives at x
    // (normal n), and the share of a second rectangle's (what the floor itself sends back by the ball).
    struct BallShares {
        Real lamp = 0.0, back = 0.0;
    };

    // Backward from x over side x side directions of equal projected solid angle. A direction that misses the
    // ball goes straight; one that meets it at the incidence cosine c is reflected with Fresnel's F(c) and
    // leaves after h chords with (1 - F)^2 F^(h - 1): every chord meets the sphere at one angle, so F is one
    // number a chain. The basic radiance L / n^2 is kept along each path, so no index stands in a weight.
    inline BallShares ball_shares(Vec3 x, Vec3 n, Vec3 centre, Real radius, Real index, const Corners& lamp,
                                  const Corners& back, int side, int chords) {
        const auto meets = [](Vec3 o, Vec3 d, const Corners& r) {
            const Vec3 m = cross(r[1] - r[0], r[2] - r[0]);
            const Real dn = dot(d, m);
            const Real t = dn == 0.0 ? Real(-1.0) : dot(r[0] - o, m) / dn;
            if (!(t > 0.0)) {
                return false;
            }
            const Vec3 p = o + t * d;
            int left = 0;
            for (std::size_t i = 0; i < r.size(); ++i) {
                left += dot(m, cross(r[(i + 1) % r.size()] - r[i], p - r[i])) >= 0.0 ? 1 : 0;
            }
            return left == 0 || left == static_cast<int>(r.size());
        };
        const Vec3 helper = std::fabs(n.x) < 0.5 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
        const Vec3 t1 = normalize(cross(helper, n));
        const Frame frame{t1, cross(n, t1), n};
        BallShares s;
        const Real each = 1.0 / (static_cast<Real>(side) * static_cast<Real>(side));
        const auto take = [&](Vec3 o, Vec3 d, Real weight) {
            s.lamp += meets(o, d, lamp) ? weight * each : Real(0.0);
            s.back += meets(o, d, back) ? weight * each : Real(0.0);
        };
        for (int i = 0; i < side; ++i) {
            for (int j = 0; j < side; ++j) {
                const Vec3 d = square_direction(frame, {(i + Real(0.5)) / side, (j + Real(0.5)) / side});
                const Vec3 o = x - centre;
                const Real b = dot(o, d), root2 = b * b - dot(o, o) + radius * radius;
                if (!(root2 > 0.0) || b > 0.0) {
                    take(x, d, 1.0);
                    continue;
                }
                Vec3 p = o + (-b - std::sqrt(root2)) * d;
                Vec3 m = (1.0 / radius) * p;
                const Real c = -dot(d, m), sine = std::sqrt(std::max<Real>(0.0, 1.0 - c * c)) / index;
                const Real ct = std::sqrt(1.0 - sine * sine);
                const Real rs = (c - index * ct) / (c + index * ct), rp = (index * c - ct) / (index * c + ct);
                const Real F = 0.5 * (rs * rs + rp * rp);
                take(centre + p, d + (2.0 * c) * m, F);
                Vec3 inside = (1.0 / index) * d + (c / index - ct) * m;
                Real weight = (1.0 - F) * (1.0 - F);
                for (int h = 0; h < chords && weight > numerics().walk_cut_weight; ++h) {
                    p = p + (2.0 * radius * ct) * inside;
                    m = (1.0 / radius) * p;
                    // Out through the sphere at the outward normal m: the inside cosine is ct, the outside one c.
                    take(centre + p, index * inside + (c - index * ct) * m, weight);
                    inside = inside - (2.0 * ct) * m;
                    weight *= F;
                }
            }
        }
        return s;
    }

}  // namespace bolt::truth
