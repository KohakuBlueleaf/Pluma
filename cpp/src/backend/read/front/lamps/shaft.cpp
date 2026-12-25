#include "bolt/backend/read/front/lamps/shaft.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace bolt::front {

    Shaft::Shaft(std::span<const Vec3> a, Vec3 na, std::span<const Vec3> b, Vec3 nb, Real touch)
        : origin_(a.front()), touch_(touch) {
        corners_.reserve(a.size() + b.size());
        for (const Vec3 p : a) {
            corners_.push_back(p - origin_);
        }
        for (const Vec3 p : b) {
            corners_.push_back(p - origin_);
        }
        for (const Vec3 n : {na, -1.0 * na, nb, -1.0 * nb}) {
            bounded_by(n, nullptr);
        }
        // What is 1 in the plane of `b` and 0 at the middle of `a`, as along . x + whole_.
        Vec3 middle{};
        for (std::size_t k = 0; k < a.size(); ++k) {
            middle = middle + (Real(1) / static_cast<Real>(a.size())) * corners_[k];
        }
        const Vec3 end = corners_[a.size()];
        const Real away = dot(nb, middle - end);
        const Vec3 along = std::abs(away) > touch ? (-1 / away) * nb : Vec3{};
        whole_ = 1 - dot(along, end);
        // A plane through an edge of the one and a corner of the other bounds the hull where all corners lie on one
        // side of it. With the farthest corner for its offset it holds the hull however it was rounded.
        const auto through = [&](std::size_t p, std::size_t q, std::size_t r) {
            const Vec3 u = corners_[q] - corners_[p], v = corners_[r] - corners_[p];
            const Vec3 n = cross(u, v);
            const Real size = length(n);
            if (!(size > 4 * std::numeric_limits<Real>::epsilon() * length(u) * length(v))) {
                return;
            }
            const Vec3 normal = (1 / size) * n;
            Real least = 0, most = 0;
            for (const Vec3 c : corners_) {
                const Real at = dot(normal, c - corners_[p]);
                least = std::min(least, at);
                most = std::max(most, at);
            }
            if (most <= touch_) {
                bounded_by(normal, &along);
            } else if (-least <= touch_) {
                bounded_by(-1.0 * normal, &along);
            }
        };
        const std::size_t m = a.size(), n = b.size();
        for (std::size_t i = 0; i < m && m > 1; ++i) {
            for (std::size_t k = 0; k < n; ++k) {
                through(i, (i + 1) % m, m + k);
            }
        }
        for (std::size_t i = 0; i < n && n > 1; ++i) {
            for (std::size_t k = 0; k < m; ++k) {
                through(m + i, m + (i + 1) % n, k);
            }
        }
        take_box();
    }

    Shaft::Shaft(std::span<const Vec3> a, Vec3 na, std::span<const Vec3> far, Real touch)
        : origin_(a.front()), touch_(touch), far_(far.begin(), far.end()) {
        for (const Vec3 p : a) {
            corners_.push_back(p - origin_);
        }
        bounded_by(-1.0 * na, nullptr);
        // Every half-space that no direction leaves holds the hull, with the farthest corner for its offset.
        const Real level = 4 * std::numeric_limits<Real>::epsilon();
        const Vec3 none{};
        const auto side = [&](Vec3 u, Vec3 v) {
            const Vec3 n = cross(u, v);
            const Real size = length(n);
            if (!(size > level * length(u) * length(v))) {
                return;
            }
            for (const Real sign : {Real(1), Real(-1)}) {
                const Vec3 normal = (sign / size) * n;
                const bool holds =
                    std::all_of(far_.begin(), far_.end(), [&](Vec3 d) { return dot(normal, d) <= level; });
                if (holds) {
                    bounded_by(normal, &none);
                }
            }
        };
        for (std::size_t i = 0; corners_.size() > 1 && i < corners_.size(); ++i) {
            const Vec3 edge = corners_[(i + 1) % corners_.size()] - corners_[i];
            for (const Vec3 d : far_) {
                side(edge, d);
            }
        }
        for (std::size_t k = 0; k < far_.size(); ++k) {
            side(far_[k], far_[(k + 1) % far_.size()]);
        }
        take_box();
    }

    void Shaft::take_box() {
        box_ = empty_box();
        for (const Vec3 c : corners_) {
            widen(&box_, c);
        }
        constexpr Real without_end = std::numeric_limits<Real>::infinity();
        for (const Vec3 d : far_) {
            box_.lo = {d.x < 0 ? -without_end : box_.lo.x, d.y < 0 ? -without_end : box_.lo.y,
                       d.z < 0 ? -without_end : box_.lo.z};
            box_.hi = {d.x > 0 ? without_end : box_.hi.x, d.y > 0 ? without_end : box_.hi.y,
                       d.z > 0 ? without_end : box_.hi.z};
        }
    }

    void Shaft::bounded_by(Vec3 normal, const Vec3* along) {
        const Real same = 1 - 4 * std::numeric_limits<Real>::epsilon();
        for (const Side& s : sides_) {
            if (dot(s.normal, normal) >= same) {
                return;
            }
        }
        Real most = -std::numeric_limits<Real>::infinity();
        for (const Vec3 c : corners_) {
            most = std::max(most, dot(normal, c));
        }
        const bool side = along != nullptr && (along->x != 0 || along->y != 0 || along->z != 0);
        const Real width = along == nullptr ? touch_ : side ? touch_ * whole_ : Real(0);
        sides_.push_back({normal, most, side ? normal + touch_ * *along : normal, most - width});
    }

    Shaft Shaft::in(const Placement& frame) const {
        Shaft s = *this;
        s.origin_ = frame.to_local(origin_);
        for (Side& side : s.sides_) {
            side.normal = frame.to_local_direction(side.normal);
            side.tilted = frame.to_local_direction(side.tilted);
        }
        for (Vec3& c : s.corners_) {
            c = frame.to_local_direction(c);
        }
        for (Vec3& d : s.far_) {
            d = frame.to_local_direction(d);
        }
        s.take_box();
        return s;
    }

    bool Shaft::meets(const Box3& box) const {
        const Vec3 lo = box.lo - origin_, hi = box.hi - origin_;
        for (int k = 0; k < 3; ++k) {
            if (lo[k] > box_.hi[k] || hi[k] < box_.lo[k]) {
                return false;
            }
        }
        return std::all_of(sides_.begin(), sides_.end(), [&](const Side& s) {
            Real least = 0;
            for (int k = 0; k < 3; ++k) {
                least += s.normal[k] * (s.normal[k] > 0 ? lo[k] : hi[k]);
            }
            return least < s.offset;
        });
    }

    bool Shaft::meets(std::span<const Vec3> points) const {
        return std::all_of(sides_.begin(), sides_.end(), [&](const Side& s) {
            return std::any_of(points.begin(), points.end(),
                               [&](Vec3 p) { return dot(s.tilted, p - origin_) < s.inside; });
        });
    }

    bool Shaft::holds_part_of(const std::array<Vec3, 3>& triangle) const {
        // Each side cuts the piece at hand and adds one corner to it at the most.
        thread_local std::vector<Vec3> piece, next;
        thread_local std::vector<Real> inside;
        piece.assign({triangle[0] - origin_, triangle[1] - origin_, triangle[2] - origin_});
        for (const Side& s : sides_) {
            inside.clear();
            bool some = false, all = true;
            for (const Vec3 p : piece) {
                inside.push_back(s.inside - dot(s.tilted, p));
                some = some || inside.back() > 0;
                all = all && inside.back() > 0;
            }
            if (!some) {
                return false;
            }
            if (all) {
                continue;
            }
            next.clear();
            for (std::size_t i = 0; i < piece.size(); ++i) {
                const std::size_t j = (i + 1) % piece.size();
                if (inside[i] > 0) {
                    next.push_back(piece[i]);
                }
                if ((inside[i] > 0) != (inside[j] > 0)) {
                    next.push_back(piece[i] + (inside[i] / (inside[i] - inside[j])) * (piece[j] - piece[i]));
                }
            }
            piece.swap(next);
        }
        return true;
    }

}  // namespace bolt::front
