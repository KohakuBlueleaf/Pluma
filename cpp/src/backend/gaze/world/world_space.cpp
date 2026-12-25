#include "world_space.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <utility>

#include "bolt/core/numerics.hpp"
#include "bolt/geometry/polygon.hpp"

namespace bolt::gaze {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();
        // The index's test of two faces is this many times as wide as the interface's, so that it never
        // decides a contact.
        constexpr Real WIDER = 2;
        // The cells of a leaf of the tree (a structural count).
        constexpr int LEAF = 2;
        // What is left of a bundle's cross-section is nothing when it is under this many units of rounding
        // of the whole: the seam between two regions that touch.
        constexpr Real SEAM = 256 * std::numeric_limits<Real>::epsilon();

        void take(Vec3 p, Vec3* lo, Vec3* hi) {
            *lo = {std::min(lo->x, p.x), std::min(lo->y, p.y), std::min(lo->z, p.z)};
            *hi = {std::max(hi->x, p.x), std::max(hi->y, p.y), std::max(hi->z, p.z)};
        }

        bool boxes_meet(Vec3 alo, Vec3 ahi, Vec3 blo, Vec3 bhi) {
            return alo.x <= bhi.x && blo.x <= ahi.x && alo.y <= bhi.y && blo.y <= ahi.y && alo.z <= bhi.z &&
                   blo.z <= ahi.z;
        }

        // Whether the box [alo, ahi] carried along t d, t >= 0, meets the box [lo, hi], and from what t on.
        bool swept_meets(Vec3 alo, Vec3 ahi, Vec3 d, Vec3 lo, Vec3 hi, Real* from) {
            Real t0 = 0, t1 = INF;
            for (int a = 0; a < 3; ++a) {
                Real near = lo[a] - ahi[a], far = hi[a] - alo[a];
                if (d[a] == 0) {
                    if (near > 0 || far < 0) {
                        return false;
                    }
                    continue;
                }
                near /= d[a];
                far /= d[a];
                if (near > far) {
                    std::swap(near, far);
                }
                t0 = std::max(t0, near);
                t1 = std::min(t1, far);
                if (t0 > t1) {
                    return false;
                }
            }
            *from = t0;
            return true;
        }

        // The convex hull of points (Andrew's chain), counter-clockwise.
        Polygon hull(Polygon p) {
            std::sort(p.begin(), p.end(), [](Vec2 a, Vec2 b) { return a.x != b.x ? a.x < b.x : a.y < b.y; });
            Polygon out;
            for (int side = 0; side < 2; ++side) {
                const std::size_t first = out.size();
                for (const Vec2 v : p) {
                    while (out.size() >= first + 2 &&
                           !(cross(out.back() - out[out.size() - 2], v - out[out.size() - 2]) > 0)) {
                        out.pop_back();
                    }
                    out.push_back(v);
                }
                out.pop_back();
                std::reverse(p.begin(), p.end());
            }
            return out;
        }

        // The frame of a bundle: the plane across its direction with an axis along the aperture's first
        // side (where a rectangle's shadow fills its box), about a point of the aperture.
        struct Across {
            Vec3 at{}, u{}, v{}, d{};
            Vec2 operator()(Vec3 p) const { return {dot(p - at, u), dot(p - at, v)}; }
            Real depth(Vec3 p) const { return dot(p - at, d); }
        };

        // The nodes and the regions still to look at, by the distance at which their boxes begin.
        struct Ahead {
            Real from;
            int node, cell;
            bool operator<(const Ahead& o) const {
                return from != o.from ? from > o.from : std::pair(node, cell) > std::pair(o.node, o.cell);
            }
        };

    }  // namespace

    SpaceIndex::SpaceIndex(const Carrier& carrier) {
        regions_.resize(static_cast<std::size_t>(carrier.count()));
#pragma omp parallel for schedule(dynamic, 64)
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            if (!cell.geometry.has_region()) {
                continue;
            }
            Region& r = regions_[static_cast<std::size_t>(c)];
            r.lo = {INF, INF, INF};
            r.hi = {-INF, -INF, -INF};
            Real largest = 0;
            for (const FaceGeometry& f : cell.geometry.faces) {
                Plane p;
                p.normal = cell.placement.to_world_direction(f.normal());
                p.point = cell.placement.to_world(f.origin);
                p.size = std::max(length(f.eu), length(f.ev));
                p.lo = {INF, INF, INF};
                p.hi = {-INF, -INF, -INF};
                for (const Vec2 st : f.polygon) {
                    const Vec3 x = cell.placement.to_world(f.point(st));
                    take(x, &p.lo, &p.hi);
                    r.shape.corners.push_back(x);
                    // (Two faces give a shared corner to rounding.)
                    const Real same = numerics().region_tree_pad * p.size;
                    if (std::none_of(r.shape.vertices.begin(), r.shape.vertices.end(),
                                     [&](Vec3 v) { return length(v - x) <= same; })) {
                        r.shape.vertices.push_back(x);
                    }
                }
                r.shape.ends.push_back(r.shape.corners.size());
                r.shape.normals.push_back(p.normal);
                r.shape.points.push_back(p.point);
                take(p.lo, &r.lo, &r.hi);
                take(p.hi, &r.lo, &r.hi);
                largest = std::max(largest, p.size);
                r.faces.push_back(p);
            }
            // A box only culls: it is widened by what the tests of a contact and of a bundle allow.
            const Real pad = std::max(WIDER * numerics().shared_plane_gap, numerics().region_tree_pad) * largest;
            r.lo = r.lo - Vec3{pad, pad, pad};
            r.hi = r.hi + Vec3{pad, pad, pad};
        }
        for (int c = 0; c < carrier.count(); ++c) {
            if (carrier.cell(c).geometry.has_region()) {
                order_.push_back(c);
            }
        }
        if (!order_.empty()) {
            build(0, static_cast<int>(order_.size()));
            first_ = pair(0);
        }
    }

    int SpaceIndex::build(int begin, int end) {
        Node n;
        n.lo = {INF, INF, INF};
        n.hi = {-INF, -INF, -INF};
        for (int i = begin; i < end; ++i) {
            const Region& r = regions_[static_cast<std::size_t>(order_[static_cast<std::size_t>(i)])];
            take(r.lo, &n.lo, &n.hi);
            take(r.hi, &n.lo, &n.hi);
        }
        const int id = static_cast<int>(nodes_.size());
        nodes_.push_back(n);
        if (end - begin <= LEAF) {
            nodes_[static_cast<std::size_t>(id)].first = begin;
            nodes_[static_cast<std::size_t>(id)].count = end - begin;
            return id;
        }
        const Vec3 size = n.hi - n.lo;
        const int axis = size.x >= size.y && size.x >= size.z ? 0 : size.y >= size.z ? 1 : 2;
        const auto centre = [&](int c) {
            const Region& r = regions_[static_cast<std::size_t>(c)];
            return r.lo[axis] + r.hi[axis];
        };
        const int middle = (begin + end) / 2;
        std::nth_element(order_.begin() + begin, order_.begin() + middle, order_.begin() + end, [&](int a, int b) {
            const Real ca = centre(a), cb = centre(b);
            return ca != cb ? ca < cb : a < b;
        });
        const int left = build(begin, middle), right = build(middle, end);
        nodes_[static_cast<std::size_t>(id)].left = left;
        nodes_[static_cast<std::size_t>(id)].right = right;
        return id;
    }

    int SpaceIndex::pair(int node) {
        static_assert(LEAF == 2, "a leaf becomes one cell or one pair of cells");
        const Node n = nodes_[static_cast<std::size_t>(node)];
        if (n.left < 0 && n.count == 1) {
            return ~order_[static_cast<std::size_t>(n.first)];
        }
        const int id = static_cast<int>(pairs_.size());
        pairs_.emplace_back();
        for (int k = 0; k < 2; ++k) {
            const int c = n.left < 0 ? order_[static_cast<std::size_t>(n.first + k)] : -1;
            const int child = k == 0 ? n.left : n.right;
            const int is = c >= 0 ? ~c : pair(child);
            Pair& p = pairs_[static_cast<std::size_t>(id)];
            p.is[k] = is;
            p.lo[k] = c >= 0 ? regions_[static_cast<std::size_t>(c)].lo : nodes_[static_cast<std::size_t>(child)].lo;
            p.hi[k] = c >= 0 ? regions_[static_cast<std::size_t>(c)].hi : nodes_[static_cast<std::size_t>(child)].hi;
        }
        return id;
    }

    void SpaceIndex::facing(int cell, int face, std::vector<int>* cells) const {
        const Plane& mine = regions_[static_cast<std::size_t>(cell)].faces[static_cast<std::size_t>(face)];
        const Real pad = WIDER * numerics().shared_plane_gap * mine.size;
        const Vec3 lo = mine.lo - Vec3{pad, pad, pad}, hi = mine.hi + Vec3{pad, pad, pad};
        const std::size_t begin = cells->size();
        std::vector<int> stack{0};
        while (!stack.empty()) {
            const Node& n = nodes_[static_cast<std::size_t>(stack.back())];
            stack.pop_back();
            if (!boxes_meet(lo, hi, n.lo, n.hi)) {
                continue;
            }
            if (n.left >= 0) {
                stack.push_back(n.left);
                stack.push_back(n.right);
                continue;
            }
            for (int i = n.first; i < n.first + n.count; ++i) {
                const int b = order_[static_cast<std::size_t>(i)];
                if (b == cell) {
                    continue;
                }
                for (const Plane& p : regions_[static_cast<std::size_t>(b)].faces) {
                    const Real size = std::max(mine.size, p.size), reach = WIDER * numerics().shared_plane_gap * size;
                    const Vec3 r{reach, reach, reach};
                    if (1 + dot(mine.normal, p.normal) <= WIDER * numerics().shared_normal_opposite &&
                        std::fabs(dot(p.point - mine.point, mine.normal)) <= reach &&
                        boxes_meet(mine.lo - r, mine.hi + r, p.lo, p.hi)) {
                        cells->push_back(b);
                        break;
                    }
                }
            }
        }
        std::sort(cells->begin() + static_cast<std::ptrdiff_t>(begin), cells->end());
    }

    long SpaceIndex::met(const std::vector<Vec3>& aperture, Vec3 d, int skip, std::vector<int>* cells) const {
        if (nodes_.empty() || aperture.empty()) {
            return 0;
        }
        Vec3 lo{INF, INF, INF}, hi{-INF, -INF, -INF};
        for (const Vec3 p : aperture) {
            take(p, &lo, &hi);
        }
        Across across;
        across.at = aperture[0];
        across.d = d;
        Vec3 ahead_of{};  // the aperture's normal on the side d goes to
        for (std::size_t i = 0; i < aperture.size(); ++i) {
            const Vec3 side = aperture[(i + 1) % aperture.size()] - aperture[i];
            if (!(length(across.u) > 0)) {
                across.u = side - dot(side, d) * d;
            }
            // Any three points give the plane; the widest triangle gives it best.
            const Vec3 n = cross(aperture[i] - aperture[0], side);
            ahead_of = length(n) > length(ahead_of) ? n : ahead_of;
        }
        if (!(length(across.u) > 0) || !(length(ahead_of) > 0)) {
            return 0;  // the bundle has no cross-section
        }
        across.u = normalize(across.u);
        across.v = cross(d, across.u);
        ahead_of = (dot(ahead_of, d) > 0 ? 1 : -1) * normalize(ahead_of);
        ConvexSet left(1);
        for (const Vec3 p : aperture) {
            left[0].push_back(across(p));
        }
        left[0] = hull(std::move(left[0]));
        const Real whole = area(left);
        if (!(whole > 0)) {
            return 0;
        }
        Real nearest = INF;  // of the aperture along d: a line's own distance counts from where it starts
        for (const Vec3 p : aperture) {
            nearest = std::min(nearest, across.depth(p));
        }
        Vec2 mine_lo, mine_hi;
        bounds(left[0], mine_lo, mine_hi);
        std::priority_queue<Ahead> ahead;
        Real from = 0;
        if (swept_meets(lo, hi, d, nodes_[0].lo, nodes_[0].hi, &from)) {
            ahead.push({from, 0, -1});
        }
        long tested = 0;
        Real deepest = 0;  // where the last of the regions taken ends
        while (!ahead.empty()) {
            const Ahead next = ahead.top();
            ahead.pop();
            if (left.empty() && next.from > deepest) {
                break;
            }
            if (next.node >= 0) {
                const Node& n = nodes_[static_cast<std::size_t>(next.node)];
                for (const int child : {n.left, n.right}) {
                    if (child >= 0 && swept_meets(lo, hi, d, nodes_[static_cast<std::size_t>(child)].lo,
                                                  nodes_[static_cast<std::size_t>(child)].hi, &from)) {
                        ahead.push({from, child, -1});
                    }
                }
                for (int i = n.first; i < n.first + n.count; ++i) {
                    const int c = order_[static_cast<std::size_t>(i)];
                    const Region& r = regions_[static_cast<std::size_t>(c)];
                    if (c != skip && swept_meets(lo, hi, d, r.lo, r.hi, &from)) {
                        ahead.push({from, -1, c});
                    }
                }
                continue;
            }
            ++tested;
            const Region& r = regions_[static_cast<std::size_t>(next.cell)];
            // The shadow of the part of the region ahead of the aperture: the lines that meet it.
            Polygon outline;
            Real farthest = 0;
            const auto take_point = [&](Vec3 p) {
                outline.push_back(across(p));
                farthest = std::max(farthest, across.depth(p));
            };
            std::size_t begin = 0;
            for (const std::size_t end : r.shape.ends) {
                for (std::size_t i = begin; i < end; ++i) {
                    const Vec3 p = r.shape.corners[i], q = r.shape.corners[i + 1 < end ? i + 1 : begin];
                    const Real a = dot(p - across.at, ahead_of), b = dot(q - across.at, ahead_of);
                    if (a >= 0) {
                        take_point(p);
                    }
                    if ((a < 0) != (b < 0)) {
                        take_point(p + (a / (a - b)) * (q - p));
                    }
                }
                begin = end;
            }
            if (outline.size() < 3) {
                continue;
            }
            const Real pad = numerics().region_tree_pad * std::max({r.hi.x - r.lo.x, r.hi.y - r.lo.y, r.hi.z - r.lo.z});
            Vec2 its_lo, its_hi;
            bounds(outline, its_lo, its_hi);
            if (its_lo.x - pad > mine_hi.x || mine_lo.x > its_hi.x + pad || its_lo.y - pad > mine_hi.y ||
                mine_lo.y > its_hi.y + pad) {
                continue;
            }
            cells->push_back(next.cell);
            if (left.empty()) {
                continue;
            }
            outline = hull(std::move(outline));
            if (outline.size() < 3) {
                continue;
            }
            ConvexSet rest;
            for (const Polygon& p : left) {
                for (Polygon& q : minus_convex(p, outline)) {
                    if (area(q) > SEAM * whole) {
                        rest.push_back(std::move(q));
                    }
                }
            }
            left = std::move(rest);
            deepest = std::max(deepest, farthest - nearest);
        }
        return tested;
    }

    long SpaceIndex::along(Vec3 lo, Vec3 hi, Vec3 d, int skip, const std::function<Real(int cell)>& take) const {
        // What is still to look at, the nearest on top.
        struct Next {
            Real from;
            int is;
            bool operator<(const Next& o) const { return from > o.from; }
        };
        thread_local std::vector<Next> heap;
        heap.clear();
        if (nodes_.empty()) {
            return 0;
        }
        const Vec3 inverse{1 / d.x, 1 / d.y, 1 / d.z};
        const bool general = d.x != 0 && d.y != 0 && d.z != 0;
        const auto meets = [&](const Vec3& box_lo, const Vec3& box_hi, Real* from) {
            if (!general) {
                return swept_meets(lo, hi, d, box_lo, box_hi, from);
            }
            Real t0 = 0, t1 = INF;
            for (int a = 0; a < 3; ++a) {
                const Real x = (box_lo[a] - hi[a]) * inverse[a], y = (box_hi[a] - lo[a]) * inverse[a];
                t0 = std::max(t0, std::min(x, y));
                t1 = std::min(t1, std::max(x, y));
            }
            *from = t0;
            return t0 <= t1;
        };
        long given = 0;
        Real until = INF;
        Next now{0, first_};
        if (!meets(nodes_[0].lo, nodes_[0].hi, &now.from)) {
            return 0;
        }
        while (now.from <= until) {
            bool nearer = false;  // whether a child comes next, which then never enters the heap
            if (now.is < 0) {
                if (~now.is != skip) {
                    ++given;
                    until = take(~now.is);
                }
            } else {
                const Pair& p = pairs_[static_cast<std::size_t>(now.is)];
                Next found[2];
                int n = 0;
                for (int k = 0; k < 2; ++k) {
                    if (meets(p.lo[k], p.hi[k], &found[n].from) && found[n].from <= until) {
                        found[n++].is = p.is[k];
                    }
                }
                if (n == 2 && found[1].from < found[0].from) {
                    std::swap(found[0], found[1]);
                }
                nearer = n > 0 && (heap.empty() || found[0].from <= heap.front().from);
                for (int k = nearer ? 1 : 0; k < n; ++k) {
                    heap.push_back(found[k]);
                    std::push_heap(heap.begin(), heap.end());
                }
                if (nearer) {
                    now = found[0];
                }
            }
            if (!nearer) {
                if (heap.empty()) {
                    break;
                }
                std::pop_heap(heap.begin(), heap.end());
                now = heap.back();
                heap.pop_back();
            }
        }
        return given;
    }

}  // namespace bolt::gaze
