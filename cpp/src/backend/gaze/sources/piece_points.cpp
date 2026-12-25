#include "piece_points.hpp"

#include <algorithm>
#include <cmath>

namespace bolt::gaze {

    PiecePoints::PiecePoints(const ConvexSet& polygons) {
        Real total = 0;
        for (std::size_t n = 0; n < polygons.size(); ++n) {
            const Polygon& p = polygons[n];
            for (std::size_t i = 1; i + 1 < p.size(); ++i) {
                const Real a = Real(0.5) * std::fabs(cross(p[i] - p[0], p[i + 1] - p[0]));
                if (a > 0) {
                    total += a;
                    triangles_.push_back({p[0], p[i], p[i + 1], static_cast<int>(n)});
                    before_.push_back(total);
                }
            }
        }
    }

    Vec2 PiecePoints::at(Real u, Real v, int* polygon) const {
        const Real x = u * before_.back();
        const std::size_t i =
            std::min(static_cast<std::size_t>(std::upper_bound(before_.begin(), before_.end(), x) - before_.begin()),
                     before_.size() - 1);
        const Real first = i == 0 ? Real(0) : before_[i - 1];
        const Real along = std::clamp((x - first) / (before_[i] - first), Real(0), Real(1));
        const Triangle& t = triangles_[i];
        if (polygon != nullptr) {
            *polygon = t.polygon;
        }
        const Vec2 far = t.b + along * (t.c - t.b);
        return t.a + std::sqrt(v) * (far - t.a);
    }

}  // namespace bolt::gaze
