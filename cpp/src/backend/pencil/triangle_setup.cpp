#include "triangle_setup.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace bolt {

    namespace {

        // The tie rule: a lattice point on the edge function's zero belongs to the
        // triangle whose edge function increases along the lattice's first axis (the
        // second where it does not move along the first). Of the two triangles that
        // share an edge the gradients are opposite, so exactly one owns it.
        bool owns(Real ex, Real ey) {
            return ex > 0.0 || (ex == 0.0 && ey > 0.0);
        }

        // The index range of lattice coordinates [lo, hi], widened by one point so that
        // no rounding of the bound decides a point, clamped to the lattice.
        void index_range(Real lo, Real hi, int count, int* first, int* last) {
            const Real top = static_cast<Real>(count);
            const Real f = std::clamp<Real>(std::floor(lo) - 1.0, 0.0, top);
            const Real l = std::clamp<Real>(std::ceil(hi) + 1.0, -1.0, top - 1.0);
            *first = static_cast<int>(f);
            *last = static_cast<int>(l);
        }

    }  // namespace

    TriangleSetup make_setup(const PencilView& v, const std::array<Vec3, 3>& p) {
        TriangleSetup s;
        s.normal = cross(p[1] - p[0], p[2] - p[0]);
        if (length(s.normal) > 0.0) {
            s.unit = (1.0 / length(s.normal)) * s.normal;
            s.off = dot(s.unit, p[0]);
            s.scale = std::max(length(p[0]), length(p[0] - v.origin));
        }
        const bool perspective = v.kind == PencilKind::PERSPECTIVE;
        Vec3 rel[3];
        for (int k = 0; k < 3; ++k) {
            rel[k] = p[static_cast<std::size_t>(k)] - v.origin;
        }
        if (perspective) {
            s.n0 = dot(s.normal, rel[0]);
            s.s0 = dot(s.normal, v.forward);
            s.sx = dot(s.normal, v.ax);
            s.sy = dot(s.normal, v.ay);
            if (s.n0 == 0.0) {
                return s;
            }
            s.sign = s.n0 > 0.0 ? 1.0 : -1.0;

        } else {
            s.s0 = dot(s.normal, v.forward);
            s.n0 = dot(s.normal, rel[0]);
            s.nx = dot(s.normal, v.ax);
            s.ny = dot(s.normal, v.ay);
            if (s.s0 == 0.0) {
                return s;
            }
            s.sign = s.s0 > 0.0 ? 1.0 : -1.0;
        }
        // The lattice points the triangle's projection reaches.
        if (perspective) {
            Real lambda[3];
            bool all_behind = true, any_behind = false;
            for (int k = 0; k < 3; ++k) {
                lambda[k] = dot(rel[k], v.forward);
                all_behind = all_behind && !(lambda[k] > 0.0);
                any_behind = any_behind || !(lambda[k] > 0.0);
            }
            if (all_behind) {
                return s;
            }
            if (any_behind) {
                s.i0 = 0;
                s.i1 = v.width - 1;
                s.j0 = 0;
                s.j1 = v.height - 1;
            } else {
                const Real xx = dot(v.ax, v.ax), yy = dot(v.ay, v.ay);
                Real alo = std::numeric_limits<Real>::infinity(), ahi = -alo, blo = alo, bhi = -alo;
                for (int k = 0; k < 3; ++k) {
                    const Real a = dot(rel[k], v.ax) / (lambda[k] * xx);
                    const Real b = dot(rel[k], v.ay) / (lambda[k] * yy);
                    alo = std::min(alo, a);
                    ahi = std::max(ahi, a);
                    blo = std::min(blo, b);
                    bhi = std::max(bhi, b);
                }
                index_range(v.index_i(alo), v.index_i(ahi), v.width, &s.i0, &s.i1);
                index_range(v.index_j(blo), v.index_j(bhi), v.height, &s.j0, &s.j1);
            }
        } else {
            const Real xx = dot(v.ax, v.ax), yy = dot(v.ay, v.ay);
            Real alo = std::numeric_limits<Real>::infinity(), ahi = -alo, blo = alo, bhi = -alo;
            for (int k = 0; k < 3; ++k) {
                const Real a = dot(rel[k], v.ax) / xx, b = dot(rel[k], v.ay) / yy;
                alo = std::min(alo, a);
                ahi = std::max(ahi, a);
                blo = std::min(blo, b);
                bhi = std::max(bhi, b);
            }
            index_range(v.index_i(alo), v.index_i(ahi), v.width, &s.i0, &s.i1);
            index_range(v.index_j(blo), v.index_j(bhi), v.height, &s.j0, &s.j1);
        }
        s.valid = s.i0 <= s.i1 && s.j0 <= s.j1;
        if (!s.valid) {
            return s;
        }
        for (int k = 0; k < 3; ++k) {
            const int m = (k + 1) % 3;
            if (perspective) {
                const Vec3 c = cross(rel[k], rel[m]);
                s.e0[k] = dot(c, v.forward);
                s.ex[k] = dot(c, v.ax);
                s.ey[k] = dot(c, v.ay);
            } else {
                const Vec3 edge = p[static_cast<std::size_t>(m)] - p[static_cast<std::size_t>(k)];
                const Vec3 across = cross(v.forward, edge);
                s.e0[k] = dot(v.forward, cross(rel[k], rel[m]));
                s.ex[k] = dot(v.ax, across);
                s.ey[k] = dot(v.ay, across);
            }
            s.owned[k] = owns(s.ex[k], s.ey[k]);
        }
        return s;
    }

    int facing_of(const PencilView& v, const Placement& placement, const LentTriangle& triangle) {
        const std::array<Vec3, 3> p = in_world(placement, triangle);
        const Vec3 normal = cross(p[1] - p[0], p[2] - p[0]);
        const Real side = dot(normal, v.kind == PencilKind::PERSPECTIVE ? p[0] - v.origin : v.forward);
        return side == 0.0 ? 0 : side > 0.0 ? 1 : -1;
    }

    bool region_meets_view(const UnifiedCell& cell, const PencilView& v) {
        const bool perspective = v.kind == PencilKind::PERSPECTIVE;
        const Real xx = dot(v.ax, v.ax), yy = dot(v.ay, v.ay);
        Real alo = std::numeric_limits<Real>::infinity(), ahi = -alo, blo = alo, bhi = -alo;
        bool any_ahead = false;
        for (const FaceGeometry& f : cell.geometry.faces) {
            for (const Vec2& st : f.polygon) {
                const Vec3 rel = cell.placement.to_world(f.point(st)) - v.origin;
                Real a, b;
                if (perspective) {
                    const Real lambda = dot(rel, v.forward);
                    if (!(lambda > 0.0)) {
                        continue;
                    }
                    any_ahead = true;
                    a = dot(rel, v.ax) / (lambda * xx);
                    b = dot(rel, v.ay) / (lambda * yy);
                } else {
                    any_ahead = true;
                    a = dot(rel, v.ax) / xx;
                    b = dot(rel, v.ay) / yy;
                }
                alo = std::min(alo, a);
                ahi = std::max(ahi, a);
                blo = std::min(blo, b);
                bhi = std::max(bhi, b);
            }
        }
        if (!any_ahead) {
            return false;
        }
        // A corner behind the origin: the projection is not bounded by the others.
        if (perspective) {
            for (const FaceGeometry& f : cell.geometry.faces) {
                for (const Vec2& st : f.polygon) {
                    const Vec3 rel = cell.placement.to_world(f.point(st)) - v.origin;
                    if (!(dot(rel, v.forward) > 0.0)) {
                        return true;
                    }
                }
            }
        }
        int i0, i1, j0, j1;
        index_range(v.index_i(alo), v.index_i(ahi), v.width, &i0, &i1);
        index_range(v.index_j(blo), v.index_j(bhi), v.height, &j0, &j1);
        return i0 <= i1 && j0 <= j1;
    }

}  // namespace bolt
