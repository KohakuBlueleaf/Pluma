#include "convex_hull.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace bolt::detail {

    std::vector<Vec3> convex_hull(const std::vector<Vec3>& points, Vec3 centroid, const Frame& frame) {
        struct Point {
            Real x, y;
            std::size_t index;
        };
        std::vector<Point> q;
        Real extent = 0.0;
        for (std::size_t k = 0; k < points.size(); ++k) {
            const Vec3 d = points[k] - centroid;
            q.push_back({dot(d, frame.t1), dot(d, frame.t2), k});
            extent = std::max({extent, std::abs(q.back().x), std::abs(q.back().y)});
        }
        std::sort(q.begin(), q.end(),
                  [](const Point& a, const Point& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
        const Real same = 4.0 * std::numeric_limits<Real>::epsilon() * extent;
        std::vector<Point> unique;
        for (const Point& p : q) {
            if (unique.empty() || std::abs(p.x - unique.back().x) > same || std::abs(p.y - unique.back().y) > same) {
                unique.push_back(p);
            }
        }
        std::vector<Vec3> out;
        if (unique.size() <= 2) {
            for (const Point& p : unique) {
                out.push_back(points[p.index]);
            }
            return out;
        }
        const auto turn = [](const Point& o, const Point& a, const Point& b) {
            return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
        };
        std::vector<Point> chain(2 * unique.size());
        std::size_t n = 0;
        for (std::size_t k = 0; k < unique.size(); ++k) {  // the lower hull
            while (n >= 2 && !(turn(chain[n - 2], chain[n - 1], unique[k]) > 0.0)) {
                --n;
            }
            chain[n++] = unique[k];
        }
        for (std::size_t k = unique.size() - 1, lower = n + 1; k-- > 0;) {  // the upper hull
            while (n >= lower && !(turn(chain[n - 2], chain[n - 1], unique[k]) > 0.0)) {
                --n;
            }
            chain[n++] = unique[k];
        }
        --n;  // the first point is the last
        for (std::size_t k = 0; k < n; ++k) {
            out.push_back(points[chain[k].index]);
        }
        return out;
    }

}  // namespace bolt::detail
