#include "seen_polygon.hpp"

#include <algorithm>
#include <cmath>

namespace bolt::gaze {

    namespace {

        // |p| |q| + p . q, without a difference where the two point apart.
        Real opened(Vec3 p, Vec3 q) {
            const Real lengths = length(p) * length(q), ahead = dot(p, q);
            const Vec3 across = cross(p, q - p);
            return ahead < 0 ? dot(across, across) / (lengths - ahead) : lengths + ahead;
        }

        // |p| |q| |r| + (p . q) |r| + (q . r) |p| + (r . p) |q|, by the pair p, q: where x is over the edge p q both
        // terms go to 0, and two triangles that share the edge have their rounding in common.
        Real below_of(Vec3 p, Vec3 q, Vec3 r) {
            const Real lp = length(p), lq = length(q);
            return length(r) * opened(p, q) + dot(r, lq * p + lp * q);
        }

        // The triangles of the fan from the first corner: visit(volume, half the solid angle), where
        // tan(angle / 2) = a . (b x c) / below. The product is by the area and the distance of the plane, which no
        // difference of large numbers makes, however small the triangle is seen.
        template <typename Visit>
        void for_triangles(const FaceGeometry& face, const Polygon& p, Vec3 x, const Visit& visit) {
            const Real ahead = dot(x - face.origin, face.normal());
            if (!(ahead > 0) || p.size() < 3) {
                return;
            }
            const Real scale = face.scale();
            const Vec3 a = face.point(p[0]) - x;
            Vec3 b = face.point(p[1]) - x;
            for (std::size_t k = 1; k + 1 < p.size(); ++k) {
                const Vec3 c = face.point(p[k + 1]) - x;
                const Real volume = std::abs(cross(p[k] - p[0], p[k + 1] - p[0])) * scale * ahead;
                const bool first = dot(a, b) * length(c) < dot(a, c) * length(b);
                visit(volume, std::atan2(volume, first ? below_of(a, b, c) : below_of(a, c, b)));
                b = c;
            }
        }

    }  // namespace

    Real solid_angle_of(const FaceGeometry& face, const Polygon& polygon, Vec3 x) {
        Real sum = 0;
        for_triangles(face, polygon, x, [&](Real, Real half) { sum += 2 * half; });
        return sum;
    }

    void SeenPolygon::look_at(const FaceGeometry& face, const Polygon& polygon, Vec3 x) {
        face_ = &face;
        polygon_ = &polygon;
        x_ = x;
        volume_.clear();
        up_to_.clear();
        for_triangles(face, polygon, x, [&](Real volume, Real half) {
            volume_.push_back(volume);
            up_to_.push_back(solid_angle() + 2 * half);
        });
    }

    Vec2 SeenPolygon::at(Real t, Vec2 u) const {
        const auto found = std::upper_bound(up_to_.begin(), up_to_.end(), t * up_to_.back());
        const auto k = std::min(static_cast<std::size_t>(found - up_to_.begin()), up_to_.size() - 1);
        const Real half = (up_to_[k] - (k > 0 ? up_to_[k - 1] : Real(0))) / 2;
        const Polygon& p = *polygon_;
        const auto along = [this](Vec2 d) { return d.x * face_->eu + d.y * face_->ev; };
        // The corner c' = a + s (c - a) that leaves the share u.x of the solid angle in a, b, c': the relation of
        // tan(angle / 2) is, squared, linear in s but for the root s = 0.
        const Vec3 a = face_->point(p[0]) - x_, b = face_->point(p[k + 1]) - x_;
        const Vec2 ac = p[k + 2] - p[0], ba = p[0] - p[k + 1];
        const Vec3 e = along(ac);
        const Real la = length(a), le = length(e), sine = std::sin(u.x * half), cosine = std::cos(u.x * half);
        const Real f = sine * opened(a, b), near = opened(a, e);
        const Real g = cosine * volume_[k] - sine * (length(b) * near + dot(b, la * e + le * a));
        // Where x is over the edge a c, g and `near` go to 0 and s to the point under x, whatever the share.
        const Real s = std::clamp(2 * f * (la + (g > 0 ? f * near / g : Real(0))) / (std::max<Real>(g, 0) + 2 * f * le),
                                  Real(0), Real(1));
        // On the arc from b to c' the cosine to b is even.
        const Vec2 bc = ba + s * ac;
        const Vec3 d = along(bc), c = b + d;
        const Real across = length(cross(b, d)), ahead = dot(b, c), whole = length(b) * length(c);
        // 1 - cosine of the whole arc, without a difference where the arc is short.
        const Real arc = ahead > 0 ? across * across / (whole * (whole + ahead)) : std::min<Real>(1 - ahead / whole, 2);
        const Real less = u.y * arc, sin_arc = std::sqrt(less * (2 - less));
        // The arc ends at c' at the latest: what rounding puts beyond it is c'.
        const Real over = sin_arc * dot(b, b), below = across * (1 - less) - dot(b, d) * sin_arc;
        const Real r = over < below ? over / below : over > 0 ? Real(1) : Real(0);
        return p[k + 1] + r * bc;
    }

}  // namespace bolt::gaze
