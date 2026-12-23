#include "plane_sets.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/core/numerics.hpp"

namespace bolt {

    // A set in the coordinates of plane `from` carried to those of plane `to` (the same
    // plane): an affine map, counter-clockwise again.
    ConvexSet carry(const ConvexSet& s, const PlaneCoords& from, const PlaneCoords& to) {
        ConvexSet out;
        out.reserve(s.size());
        for (const Polygon& p : s) {
            Polygon q;
            q.reserve(p.size());
            for (const Vec2 v : p) {
                q.push_back(to.coords(from.point(v)));
            }
            out.push_back(counter_clockwise(std::move(q)));
        }
        return out;
    }

    namespace {

        // Polygon p (counter-clockwise) and q (counter-clockwise) share the edge p[i] ->
        // p[i + 1] = q[j + 1] -> q[j] (each end within `tol` of the other's): the union as
        // one polygon with the collinear vertices left out, or empty if it is not convex.
        Polygon join(const Polygon& p, std::size_t i, const Polygon& q, std::size_t j, Real extent_of_union) {
            Polygon m;
            const std::size_t np = p.size(), nq = q.size();
            for (std::size_t k = 1; k <= np; ++k) {
                m.push_back(p[(i + k) % np]);
            }
            for (std::size_t k = 2; k < nq; ++k) {
                m.push_back(q[(j + k) % nq]);
            }
            const Real tol = numerics().canonical_collinear * extent_of_union;
            bool changed = true;
            while (changed && m.size() >= 3) {
                changed = false;
                for (std::size_t k = 0; k < m.size(); ++k) {
                    const Vec2 a = m[(k + m.size() - 1) % m.size()], b = m[k], c = m[(k + 1) % m.size()];
                    const Vec2 d = c - a;
                    const Real len = std::sqrt(dot(d, d));
                    if (!(len > 0.0)) {
                        return {};
                    }
                    // The signed distance of b from the line a -> c, positive on its left:
                    // a convex vertex of a counter-clockwise polygon lies on the right.
                    const Real side = cross(d, b - a) / len;
                    if (side > tol) {
                        return {};
                    }
                    if (side >= -tol) {
                        m.erase(m.begin() + static_cast<std::ptrdiff_t>(k));
                        changed = true;
                        break;
                    }
                }
            }
            return m.size() >= 3 ? m : Polygon{};
        }

    }  // namespace

    ConvexSet merge_convex(ConvexSet s) {
        struct Box {
            Vec2 lo, hi;
        };
        std::vector<Box> boxes(s.size());
        for (std::size_t k = 0; k < s.size(); ++k) {
            bounds(s[k], boxes[k].lo, boxes[k].hi);
        }
        // Joins b to a where they share an edge and stay convex.
        const auto join_pair = [&](std::size_t a, std::size_t b) {
            const Box &pa_box = boxes[a], &pb_box = boxes[b];
            if (!boxes_overlap(pa_box.lo, pa_box.hi, pb_box.lo, pb_box.hi)) {
                return false;
            }
            const Polygon& p = s[a];
            const Polygon& q = s[b];
            const Real ext = std::max(extent(p), extent(q));
            const Real tol = numerics().canonical_vertex_merge * ext;
            for (std::size_t i = 0; i < p.size(); ++i) {
                const Vec2 pa = p[i], pb = p[(i + 1) % p.size()];
                for (std::size_t j = 0; j < q.size(); ++j) {
                    const Vec2 qb = q[j], qa = q[(j + 1) % q.size()];
                    // q's edge runs qb -> qa: opposite to p's pa -> pb.
                    const Vec2 d1 = qa - pa, d2 = qb - pb;
                    if (dot(d1, d1) > tol * tol || dot(d2, d2) > tol * tol) {
                        continue;
                    }
                    Vec2 ulo{std::min(pa_box.lo.x, pb_box.lo.x), std::min(pa_box.lo.y, pb_box.lo.y)};
                    Vec2 uhi{std::max(pa_box.hi.x, pb_box.hi.x), std::max(pa_box.hi.y, pb_box.hi.y)};
                    const Real uext = std::max(uhi.x - ulo.x, uhi.y - ulo.y);
                    Polygon m = join(p, i, q, j, uext);
                    // A short edge of a close tessellation can masquerade
                    // as a shared edge. Joining is only an optimisation;
                    // do not fill a hole or erase a small contact with it.
                    if (m.empty() || std::fabs(area(m) - (area(p) + area(q))) >
                                         numerics().piece_sliver * std::min(area(p), area(q))) {
                        continue;
                    }
                    s[a] = std::move(m);
                    s.erase(s.begin() + static_cast<std::ptrdiff_t>(b));
                    boxes.erase(boxes.begin() + static_cast<std::ptrdiff_t>(b));
                    bounds(s[a], boxes[a].lo, boxes[a].hi);
                    return true;
                }
            }
            return false;
        };
        // Always the first pair in order that joins, until none does. A pair that did not join never will while both
        // stay as they are: the rows before `next` are known not to join, and after a join only the pairs of the new
        // polygon can, those with the ones before it first, then its own row.
        std::size_t next = 0;
        while (next < s.size()) {
            std::size_t a = next;
            bool changed = false;
            for (bool joined = true; joined;) {
                joined = false;
                for (std::size_t before = 0; changed && before < a && !joined; ++before) {
                    if (join_pair(before, a)) {
                        next -= a < next ? 1 : 0;
                        a = before;
                        joined = true;
                    }
                }
                for (std::size_t b = a + 1; b < s.size() && !joined; ++b) {
                    if (join_pair(a, b)) {
                        next -= b < next ? 1 : 0;
                        changed = joined = true;
                    }
                }
            }
            next += a == next ? 1 : 0;
        }
        return s;
    }

    void set_bounds(const ConvexSet& s, Vec2& lo, Vec2& hi) {
        lo = {INFINITY, INFINITY};
        hi = {-INFINITY, -INFINITY};
        for (const Polygon& p : s) {
            Vec2 a, b;
            bounds(p, a, b);
            lo = {std::min(lo.x, a.x), std::min(lo.y, a.y)};
            hi = {std::max(hi.x, b.x), std::max(hi.y, b.y)};
        }
    }

}  // namespace bolt
