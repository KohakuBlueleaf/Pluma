#include "pencil_sheet.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "bolt/core/squares.hpp"

namespace bolt::gaze {

    namespace {

        Frame frame_about(Vec3 m) {
            const Vec3 helper = std::abs(m.x) < Real(0.5) ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
            const Vec3 t1 = normalize(cross(helper, m));
            return {t1, cross(m, t1), m};
        }

        Real angle(Vec3 a, Vec3 b) {
            return std::atan2(length(cross(a, b)), dot(a, b));
        }

        // The angle between the unit direction a and the arc of directions from p to q.
        Real angle_to_arc(Vec3 a, Vec3 p, Vec3 q) {
            const Vec3 n = cross(p, q);
            const Real size = length(n);
            if (size > 0 && dot(cross(n, p), a) >= 0 && dot(cross(q, n), a) >= 0) {
                return std::asin(std::min<Real>(1, std::abs(dot(a, n)) / size));
            }
            return std::min(angle(a, p), angle(a, q));
        }

        // The solid angle of the triangle of directions a, b, c (Van Oosterom and Strackee), signed.
        Real solid_angle(Vec3 a, Vec3 b, Vec3 c) {
            const Real la = length(a), lb = length(b), lc = length(c);
            return 2 * std::atan2(dot(a, cross(b, c)), la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb);
        }

        Real distance_to_segment(Vec2 x, Vec2 a, Vec2 b) {
            const Vec2 ab = b - a;
            const Real size = dot(ab, ab);
            const Real t = size > 0 ? std::clamp<Real>(dot(x - a, ab) / size, 0, 1) : Real(0);
            const Vec2 d = x - (a + t * ab);
            return std::sqrt(dot(d, d));
        }

        // The corners and the middles of the sides of a tile: the farthest of a tile's points from its
        // centre, on a map that bends its sides, is close to one of these.
        std::vector<Vec2> rim() {
            return {{0, 0}, {1, 0}, {1, 1}, {0, 1}, {Real(0.5), 0}, {1, Real(0.5)}, {Real(0.5), 1}, {0, Real(0.5)}};
        }

    }  // namespace

    std::vector<PencilSheet> PencilSheet::of(const SourcePencil& pencil, const Placement& placement, Vec3 centre,
                                             Real radius) {
        PencilSheet sheet;
        sheet.strength_ = pencil.strength;
        sheet.law_ = pencil.law;
        sheet.law_axis_ = length(pencil.axis) > 0 ? normalize(placement.to_world_direction(pencil.axis)) : Vec3{};
        const bool sphere = pencil.shape == SourcePencil::Shape::SPHERE;
        const Vec3 axis = sphere ? Vec3{0, 0, 1} : normalize(placement.to_world_direction(pencil.axis));
        const Frame f = frame_about(axis);
        sheet.t1_ = f.t1;
        sheet.t2_ = f.t2;
        sheet.axis_ = f.m;
        if (pencil.shape == SourcePencil::Shape::PARALLEL) {
            sheet.from_point_ = false;
            const Real half = std::sin(pencil.cone_angle / 2);
            sheet.width_ = 2 * half * half;
            sheet.astray_ = 2 * radius * std::tan(pencil.cone_angle);
            // The place of a line is where it passes the sphere's middle; it starts outside the scene.
            sheet.radius_ = radius + sheet.astray_;
            sheet.origin_ = centre;
            sheet.back_ = length(centre - placement.to_world(pencil.centre)) + 2 * (pencil.radius + radius);
            sheet.measure_ = PI * sheet.radius_ * sheet.radius_;
            return {sheet};
        }
        sheet.origin_ = placement.to_world(pencil.origin);
        const bool cone = pencil.shape == SourcePencil::Shape::CONE;
        // 1 - cos t = 2 sin^2(t / 2), which keeps its digits for a narrow cone.
        const Real half = cone ? std::sin(pencil.cone_angle / 2) : Real(0);
        sheet.opening_ = cone ? 2 * half * half : Real(1);
        sheet.measure_ = 2 * PI * sheet.opening_;
        if (pencil.shape == SourcePencil::Shape::HEMISPHERE && !sheet.law_) {
            sheet.law_ = [](Real cosine) { return cosine; };
        }
        if (!sphere) {
            return {sheet};
        }
        PencilSheet below = sheet;
        below.axis_ = -sheet.axis_;
        below.t2_ = -sheet.t2_;
        return {sheet, below};
    }

    // The equal-area map of the disc onto the cap: 1 - z = r^2 (1 - cos of its half angle).
    Vec3 PencilSheet::direction(Vec2 u) const {
        const Vec2 d = square_to_disc(u);
        const Real fall = opening_ * (d.x * d.x + d.y * d.y);
        const Real side = std::sqrt(opening_ * std::max<Real>(0, 2 - fall));
        return normalize((side * d.x) * t1_ + (side * d.y) * t2_ + (1 - fall) * axis_);
    }

    Vec3 PencilSheet::place(Vec2 u) const {
        const Vec2 d = square_to_disc(u);
        return origin_ + (radius_ * d.x) * t1_ + (radius_ * d.y) * t2_;
    }

    Real PencilSheet::law_at(Vec3 d) const {
        return law_(std::clamp<Real>(dot(d, law_axis_), -1, 1));
    }

    PencilSheet::SheetLine PencilSheet::line(const SheetTile& tile, Vec2 u, Vec2 v) const {
        const Real measure = measure_ * tile.side * tile.side;
        if (!from_point_) {
            // The directions of a sun lie evenly in its cap; what crosses the disc falls by their cosine.
            const Vec2 turn = square_to_disc(v);
            const Real fall = width_ * (turn.x * turn.x + turn.y * turn.y);
            const Real side = std::sqrt(width_ * std::max<Real>(0, 2 - fall));
            const Vec3 d = normalize((side * turn.x) * t1_ + (side * turn.y) * t2_ + (1 - fall) * axis_);
            return {place(tile.at(u)) - back_ * d, d, (measure * (1 - fall)) * strength_};
        }
        if (!law_) {
            return {origin_, direction(tile.at(u)), measure * strength_};
        }
        // The law is summed over a regular lattice of parts of the tile, one of which is drawn by it.
        constexpr int SIDE = 8;
        std::array<Real, SIDE * SIDE> up_to{};
        Real sum = 0;
        for (int k = 0; k < SIDE * SIDE; ++k) {
            const Vec2 middle{(k % SIDE + Real(0.5)) / SIDE, (k / SIDE + Real(0.5)) / SIDE};
            sum += law_at(direction(tile.at(middle)));
            up_to[static_cast<std::size_t>(k)] = sum;
        }
        if (!(sum > 0)) {
            return {origin_, direction(tile.at(u)), Colour{}};
        }
        const Real at = u.x * sum;
        const auto drawn =
            std::min<std::ptrdiff_t>(SIDE * SIDE - 1, std::upper_bound(up_to.begin(), up_to.end(), at) - up_to.begin());
        const auto k = static_cast<std::size_t>(drawn);
        const Real before = k > 0 ? up_to[k - 1] : Real(0);
        const Real own = up_to[k] - before;
        const Real inside = own > 0 ? std::clamp<Real>((at - before) / own, 0, 1) : Real(0);
        const Vec2 part{(static_cast<Real>(k % SIDE) + inside) / SIDE, (static_cast<Real>(k / SIDE) + u.y) / SIDE};
        return {origin_, direction(tile.at(part)), (measure * sum / (SIDE * SIDE)) * strength_};
    }

    Real PencilSheet::measure_of(const Wanted& wanted) const {
        const std::vector<Vec3>& p = wanted.corners;
        Real sum = 0;
        if (!from_point_) {
            const Real falls = -dot(axis_, wanted.normal);
            Vec3 twice{};
            for (std::size_t k = 1; k + 1 < p.size(); ++k) {
                twice = twice + cross(p[k] - p[0], p[k + 1] - p[0]);
            }
            return std::max<Real>(0, falls) * length(twice) / 2;
        }
        if (!(dot(origin_ - p[0], wanted.normal) > 0)) {
            return 0;
        }
        for (std::size_t k = 1; k + 1 < p.size(); ++k) {
            sum += solid_angle(p[0] - origin_, p[k] - origin_, p[k + 1] - origin_);
        }
        return std::abs(sum);
    }

    Real PencilSheet::longest_square(const Wanted& wanted) const {
        const std::vector<Vec3>& p = wanted.corners;
        Real longest = 0;
        for (std::size_t a = 0; a < p.size(); ++a) {
            for (std::size_t b = a + 1; b < p.size(); ++b) {
                longest = std::max(longest, from_point_ ? angle(p[a] - origin_, p[b] - origin_)
                                                        : length(cross(axis_, p[b] - p[a])));
            }
        }
        return longest * longest;
    }

    bool PencilSheet::meets(const SheetTile& tile, const Wanted& wanted) const {
        const std::vector<Vec3>& p = wanted.corners;
        const Vec2 middle{Real(0.5), Real(0.5)};
        Real reach = 0;
        if (from_point_) {
            const Vec3 a = direction(tile.at(middle));
            for (const Vec2& u : rim()) {
                reach = std::max(reach, angle(a, direction(tile.at(u))));
            }
            Vec3 within{};
            for (const Vec3& corner : p) {
                within = within + (corner - origin_);
            }
            Real nearest = std::numeric_limits<Real>::infinity();
            bool holds = true;
            for (std::size_t k = 0; k < p.size(); ++k) {
                const Vec3 b = p[k] - origin_, c = p[(k + 1) % p.size()] - origin_, n = cross(b, c);
                nearest = std::min(nearest, angle_to_arc(a, b, c));
                holds = holds && (dot(n, a) >= 0) == (dot(n, within) >= 0);
            }
            return holds || nearest <= reach;
        }
        const auto flat = [&](Vec3 x) { return Vec2{dot(x - origin_, t1_), dot(x - origin_, t2_)}; };
        const Vec2 a = flat(place(tile.at(middle)));
        for (const Vec2& u : rim()) {
            const Vec2 d = flat(place(tile.at(u))) - a;
            reach = std::max(reach, std::sqrt(dot(d, d)));
        }
        reach += astray_;
        Real nearest = std::numeric_limits<Real>::infinity();
        bool left = true, right = true;
        for (std::size_t k = 0; k < p.size(); ++k) {
            const Vec2 b = flat(p[k]), c = flat(p[(k + 1) % p.size()]);
            nearest = std::min(nearest, distance_to_segment(a, b, c));
            const Real side = cross(c - b, a - b);
            left = left && side >= 0;
            right = right && side <= 0;
        }
        return left || right || nearest <= reach;
    }

}  // namespace bolt::gaze
