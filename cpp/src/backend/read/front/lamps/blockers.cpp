#include "bolt/backend/read/front/lamps/blockers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

#include "bolt/core/frame.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/geometry/polygon.hpp"

namespace bolt::front {

    namespace {

        Vec3 middle(std::span<const Vec3> points) {
            Vec3 sum{};
            for (const Vec3 p : points) {
                sum = sum + p;
            }
            return (Real(1) / static_cast<Real>(points.size())) * sum;
        }

        // Whether the segment from a along d, 0 <= t <= most, may meet a box (with its rim, by `pad`).
        class Passes {
        public:
            // (Across an axis of direction 0 the slab is without end or without a part.)
            Passes(Vec3 a, Vec3 d, Real most, Real pad)
                : from_(a), over_{1 / d.x, 1 / d.y, 1 / d.z}, most_(most), pad_(pad) {}
            bool operator()(const Box3& box) const {
                Real first = 0, last = most_;
                for (int k = 0; k < 3; ++k) {
                    const Real near = (box.lo[k] - pad_ - from_[k]) * over_[k],
                               far = (box.hi[k] + pad_ - from_[k]) * over_[k];
                    first = std::max(first, std::min(near, far));
                    last = std::min(last, std::max(near, far));
                }
                return first <= last;
            }

        private:
            Vec3 from_{}, over_{};
            Real most_ = 1, pad_ = 0;
        };

        bool meet(const Box3& a, const Box3& b) {
            for (int k = 0; k < 3; ++k) {
                if (a.lo[k] > b.hi[k] || b.lo[k] > a.hi[k]) {
                    return false;
                }
            }
            return true;
        }

        // The convex hull of points of a plane, counter-clockwise; fewer than three corners where they lie on a line.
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

    }  // namespace

    Blockers::Blockers(const Carrier& carrier) {
        std::vector<Box3> boxes;
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            const Abilities& has = cell.abilities;
            if (has.has(Ability::EMPTY) || !cell.geometry.has_region()) {
                continue;
            }
            const bool told = has.has(Ability::LENDS_TRIANGLES) && has.has(Ability::PASSES_UNCHANGED);
            if (told && has.triangles.empty()) {
                continue;
            }
            Content content{&cell, told, {}};
            Box3 box = empty_box();
            for (const FaceGeometry& f : cell.geometry.faces) {
                for (const Vec2 st : f.polygon) {
                    content.corners.push_back(cell.placement.to_world(f.point(st)));
                    widen(&box, content.corners.back());
                }
            }
            boxes.push_back(padded(box, touch(content.corners)));
            touch_ = std::max(touch_, touch(content.corners));
            contents_.push_back(std::move(content));
        }
        tree_ = BoxTree(std::move(boxes));
    }

    Real Blockers::touch(std::span<const Vec3> points) {
        Real most = 0;
        for (const Vec3 p : points) {
            most = std::max({most, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
        }
        return numerics().shaft_touch * most;
    }

    bool Blockers::clear(const Shaft& shaft) const {
        const auto meets = [](const Shaft& s) { return [&s](const Box3& box) { return s.meets(box); }; };
        return !tree_.any(meets(shaft), [&](int k) {
            const Content& content = contents_[static_cast<std::size_t>(k)];
            if (!content.told) {
                return shaft.meets(content.corners);
            }
            const LentTriangles& lent = content.cell->abilities.triangles;
            const Shaft here = shaft.in(content.cell->placement);
            return lent.boxes().any(meets(here),
                                    [&](int t) { return here.holds_part_of(lent[static_cast<std::size_t>(t)].p); });
        });
    }

    template <class Reaches, class Meets, class Take>
    bool Blockers::opaque(const Reaches& reaches, const Meets& meets, Vec3 from, const Take& take) const {
        return tree_.any(reaches, [&](int k) {
            const UnifiedCell& cell = *contents_[static_cast<std::size_t>(k)].cell;
            const LentTriangles& lent = cell.abilities.triangles;
            if (!cell.abilities.has(Ability::LENDS_TRIANGLES) || lent.empty()) {
                return false;
            }
            const auto here = meets(cell.placement);
            const Vec3 eye = cell.placement.to_local(from);
            return lent.boxes().any(here, [&](int t) {
                const LentTriangle& s = lent[static_cast<std::size_t>(t)];
                const Vec3 n = cross(s.p[1] - s.p[0], s.p[2] - s.p[0]);
                const Real size = length(n);
                if (s.cover_varies || s.cover < 1 || !(size > 0) || (!s.two_sided && !(dot(n, eye - s.p[0]) > 0))) {
                    return false;
                }
                const std::array<Vec3, 3> p{cell.placement.to_world(s.p[0]), cell.placement.to_world(s.p[1]),
                                            cell.placement.to_world(s.p[2])};
                return take(p, cell.placement.to_world_direction((1 / size) * n));
            });
        });
    }

    bool Blockers::covered(const Plane& plane, std::span<const Vec3> from, std::span<const Vec3> to, bool far,
                           Real touch) const {
        // Where the segments between the corners cross the plane.
        const auto [u, v] = across(plane.normal);
        const auto above = [&](Vec3 p) { return dot(plane.normal, p - plane.point); };
        // `doubt`: how far such a place moves where the plane or an end does by the rounding, the more the flatter the
        // segment meets the plane.
        thread_local std::vector<Vec3> crossings;
        crossings.clear();
        Real doubt = 0;
        for (const Vec3 a : from) {
            const Real ha = above(a);
            if (!(ha > touch)) {
                return false;
            }
            for (const Vec3 b : to) {
                // How much of the height above the plane the way from a toward b takes.
                const Vec3 way = far ? b : b - a;
                const Real falls = far ? -dot(plane.normal, b) : ha - above(b);
                if (!(far ? falls > 0 : falls - ha > touch)) {
                    return false;
                }
                crossings.push_back(a + (ha / falls) * way);
                doubt = std::max(doubt, touch * (1 + length(way) / falls));
            }
        }
        const Real pad = 2 * touch;
        const auto on_plane = [&](Vec3 x) { return Vec2{dot(u, x - plane.point), dot(v, x - plane.point)}; };
        // The surfaces in the plane that may cover some of a box.
        thread_local std::vector<std::array<Vec2, 3>> pieces;
        const auto gather = [&](const Box3& box) {
            pieces.clear();
            opaque([&](const Box3& b) { return meet(box, b); },
                   [&](const Placement& frame) {
                       const Vec3 centre = frame.to_local(Real(0.5) * (box.lo + box.hi)),
                                  half = Real(0.5) * (box.hi - box.lo);
                       const auto along = [&](std::size_t k) {
                           const Vec3 axis = frame.axis[k];
                           return std::abs(axis.x) * half.x + std::abs(axis.y) * half.y + std::abs(axis.z) * half.z;
                       };
                       const Vec3 reach{along(0), along(1), along(2)};
                       const Box3 local{centre - reach, centre + reach};
                       return [local](const Box3& b) { return meet(local, b); };
                   },
                   from.front(),
                   [&](const std::array<Vec3, 3>& p, Vec3) {
                       std::array<Vec2, 3> piece;
                       for (std::size_t k = 0; k < 3; ++k) {
                           if (std::abs(above(p[k])) > touch) {
                               return false;
                           }
                           piece[k] = on_plane(p[k]);
                       }
                       if (cross(piece[1] - piece[0], piece[2] - piece[0]) < 0) {
                           std::swap(piece[1], piece[2]);
                       }
                       pieces.push_back(piece);
                       return false;
                   });
        };
        const auto is_covered = [&](Vec3 at) {
            const Vec2 x = on_plane(at);
            return std::any_of(pieces.begin(), pieces.end(), [&](const std::array<Vec2, 3>& piece) {
                for (std::size_t i = 0; i < piece.size(); ++i) {
                    const Vec2 p = piece[i], q = piece[(i + 1) % piece.size()];
                    if (cross(q - p, x - p) < -pad * std::hypot(q.x - p.x, q.y - p.y)) {
                        return false;
                    }
                }
                return true;
            });
        };
        // The two corners farthest from each other are asked first: where the surfaces end short of one, no more is.
        const auto farthest = [&](Vec3 x) {
            return *std::max_element(crossings.begin(), crossings.end(),
                                     [&](Vec3 a, Vec3 b) { return dot(a - x, a - x) < dot(b - x, b - x); });
        };
        const Vec3 one = farthest(crossings.front()), other = farthest(one);
        for (const Vec3 x : {one, other}) {
            gather(padded({x, x}, 4 * pad));
            if (!is_covered(x)) {
                return false;
            }
        }
        Box3 box = empty_box();
        for (const Vec3 x : crossings) {
            widen(&box, x);
        }
        gather(padded(box, doubt + 4 * pad));
        if (!std::all_of(crossings.begin(), crossings.end(), is_covered)) {
            return false;
        }
        const auto thin = [&](const Polygon& p) { return !(area(p) > pad * extent(p)); };
        // Wherever in its doubt each place is.
        Polygon corners;
        for (const Vec3 x : crossings) {
            for (const Vec2 by : {Vec2{-1, -1}, Vec2{1, -1}, Vec2{1, 1}, Vec2{-1, 1}}) {
                corners.push_back(on_plane(x) + (doubt + 2 * pad) * by);
            }
        }
        ConvexSet left{hull(std::move(corners))};
        for (const std::array<Vec2, 3>& of : pieces) {
            const Polygon piece(of.begin(), of.end());
            ConvexSet next;
            for (const Polygon& part : left) {
                for (Polygon& rest : minus_convex(part, piece)) {
                    // What is no wider than the rounding is the seam between two surfaces.
                    if (!thin(rest)) {
                        next.push_back(std::move(rest));
                    }
                }
            }
            left = std::move(next);
            if (left.empty()) {
                return true;
            }
        }
        return false;
    }

    Blockers::Between Blockers::ask(std::span<const Vec3> from, std::span<const Vec3> to, bool far) const {
        const Vec3 a = middle(from), b = middle(to), d = far ? b : b - a;
        const Real rounding = far ? touch_ : std::max(touch(from), touch(to));
        const Real most = far ? std::numeric_limits<Real>::infinity() : Real(1);
        // What stands on the line between the middles, a plane once.
        std::vector<Plane> planes;
        const Passes through(a, d, most, rounding);
        opaque([&](const Box3& box) { return through(box); },
               [&](const Placement& frame) {
                   return Passes(frame.to_local(a), frame.to_local_direction(d), most, rounding);
               },
               a,
               [&](const std::array<Vec3, 3>& p, Vec3 n) {
                   const Vec3 normal = dot(n, a - p[0]) > 0 ? n : -1.0 * n;
                   const Real ha = dot(normal, a - p[0]), falls = -dot(normal, d);
                   if (!(ha > rounding) || !(far ? falls > 0 : falls - ha > rounding)) {
                       return false;
                   }
                   const Vec3 x = a + (ha / falls) * d;
                   for (std::size_t k = 0; k < 3; ++k) {
                       const Vec3 edge = p[(k + 1) % 3] - p[k];
                       if (dot(n, cross(edge, x - p[k])) < -rounding * length(edge)) {
                           return false;
                       }
                   }
                   const auto same = [&](const Plane& q) {
                       return std::all_of(p.begin(), p.end(),
                                          [&](Vec3 c) { return std::abs(dot(q.normal, c - q.point)) <= rounding; });
                   };
                   if (std::none_of(planes.begin(), planes.end(), same)) {
                       planes.push_back({p[0], normal});
                   }
                   return false;
               });
        for (const Plane& plane : planes) {
            if (covered(plane, from, to, far, rounding)) {
                return Between::HIDDEN;
            }
        }
        return planes.empty() ? Between::OPEN : Between::STOPPED;
    }

}  // namespace bolt::front
