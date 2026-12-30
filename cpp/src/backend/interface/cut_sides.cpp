#include "cut_sides.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/numerics.hpp"
#include "plane_sets.hpp"

namespace bolt::interface_build {

    namespace {

        Real length(Vec2 a) {
            return std::sqrt(dot(a, a));
        }

        // The point of the cut nearest to x, seen from x. All in the plane's lengths.
        Vec2 to_nearest(const SurfaceCut& cut, Vec2 x) {
            const Vec2 along = cut.b - cut.a, from = cut.a - x;
            const Real whole = dot(along, along);
            return from + (whole > 0 ? std::clamp(-dot(from, along) / whole, Real(0), Real(1)) : Real(0)) * along;
        }

        // Whether the nearest cut shows x its back. Where several share the nearest point, each different normal among
        // them counts once: a surface that both cells own is given twice.
        bool behind(const std::vector<SurfaceCut>& cuts, Vec2 x) {
            Real least = std::numeric_limits<Real>::infinity();
            Vec2 nearest{};
            for (const SurfaceCut& c : cuts) {
                const Vec2 to = to_nearest(c, x);
                if (dot(to, to) < least) {
                    least = dot(to, to);
                    nearest = to;
                }
            }
            const Real distance = length(nearest);
            const auto shares = [&](const SurfaceCut& c) {
                return length(to_nearest(c, x) - nearest) <= numerics().surface_cut_end * distance;
            };
            Vec2 sum{};
            for (auto c = cuts.begin(); c != cuts.end(); ++c) {
                if (shares(*c) && std::none_of(cuts.begin(), c, [&](const SurfaceCut& before) {
                        return 1 - dot(before.front, c->front) <= numerics().surface_cut_front && shares(before);
                    })) {
                    sum = sum + c->front;
                }
            }
            return dot(nearest, sum) > numerics().surface_cut_side * distance;
        }

        // Which squares of a raster have their centre behind. A block of squares takes on, from the block it is a half
        // of, the cuts that are the nearest to some place in it: with d the distance of its middle from the nearest cut
        // and r of its middle from its corners, no place in it is farther than d + r from its nearest cut, and none is
        // nearer than e - r to a cut that is e from the middle. Where the block lies on one side of all these cuts,
        // every square of it does.
        class Sides {
        public:
            // The centre of the square (i, j) is first + (i step.x, j step.y).
            Sides(Vec2 first, Vec2 step, int nu, int nv)
                : first_(first), step_(step), nu_(nu), behind_(static_cast<std::size_t>(nu * nv)) {}
            bool at(int i, int j) const { return behind_[place(i, j)] != 0; }
            // The squares [i0, i1) x [j0, j1), one at least.
            void take(const std::vector<SurfaceCut>& cuts, int i0, int i1, int j0, int j1) {
                if (i1 - i0 == 1 && j1 - j0 == 1) {
                    behind_[place(i0, j0)] = behind(cuts, centre(i0, j0)) ? 1 : 0;
                    return;
                }
                const Vec2 a = centre(i0, j0), b = centre(i1 - 1, j1 - 1), middle = Real(0.5) * (a + b);
                std::vector<Real> away;
                for (const SurfaceCut& c : cuts) {
                    away.push_back(length(to_nearest(c, middle)));
                }
                const Real r = length(b - middle);
                // (Those that share the nearest point to `surface_cut_end` are nearest too.)
                const Real most =
                    (1 + numerics().surface_cut_end) * (*std::min_element(away.begin(), away.end()) + r) + r;
                std::vector<SurfaceCut> near;
                for (std::size_t k = 0; k < cuts.size(); ++k) {
                    if (away[k] <= most) {
                        near.push_back(cuts[k]);
                    }
                }
                // How far behind the lines of these cuts the block's places are, at least and at most.
                Real least = std::numeric_limits<Real>::infinity(), greatest = -least;
                const Vec2 half_size = b - middle;
                for (const SurfaceCut& c : near) {
                    const Real depth = dot(c.a - middle, c.front);
                    const Real reach = std::fabs(c.front.x) * half_size.x + std::fabs(c.front.y) * half_size.y;
                    least = std::min(least, depth - reach);
                    greatest = std::max(greatest, depth + reach);
                }
                if (greatest <= 0 || least > numerics().surface_cut_side * most) {
                    for (int j = j0; j < j1; ++j) {
                        std::fill_n(behind_.begin() + static_cast<std::ptrdiff_t>(place(i0, j)), i1 - i0,
                                    greatest <= 0 ? 0 : 1);
                    }
                    return;
                }
                if (i1 - i0 >= j1 - j0) {
                    const int half = (i0 + i1) / 2;
                    take(near, i0, half, j0, j1);
                    take(near, half, i1, j0, j1);
                } else {
                    const int half = (j0 + j1) / 2;
                    take(near, i0, i1, j0, half);
                    take(near, i0, i1, half, j1);
                }
            }

        private:
            std::size_t place(int i, int j) const { return static_cast<std::size_t>(i + nu_ * j); }
            Vec2 centre(int i, int j) const {
                return first_ + Vec2{static_cast<Real>(i) * step_.x, static_cast<Real>(j) * step_.y};
            }
            Vec2 first_, step_;
            int nu_;
            std::vector<char> behind_;
        };

        // A run of squares in a row, and the row it began in.
        struct Run {
            int from, to, row;
        };

    }  // namespace

    std::vector<SurfaceCut> carry(const std::vector<SurfaceCut>& cuts, const PlaneCoords& from, const PlaneCoords& to) {
        const Vec3 u = normalize(from.eu), v = normalize(from.ev);
        const Vec3 s = normalize(to.eu), t = normalize(to.ev);
        std::vector<SurfaceCut> out;
        for (const SurfaceCut& c : cuts) {
            const Vec3 front = c.front.x * u + c.front.y * v;
            out.push_back({to.coords(from.point(c.a)), to.coords(from.point(c.b)), {dot(front, s), dot(front, t)}});
        }
        return out;
    }

    ConvexSet behind_cuts(const std::vector<SurfaceCut>& cuts, const ConvexSet& part, const Polygon& face,
                          const PlaneCoords& plane, int side) {
        const Vec2 unit{length(plane.eu), length(plane.ev)};
        const auto in_lengths = [&](Vec2 st) { return Vec2{st.x * unit.x, st.y * unit.y}; };
        std::vector<SurfaceCut> held;
        for (const Polygon& p : part) {
            for (SurfaceCut c : cuts) {
                if (hold(c, p)) {
                    held.push_back({in_lengths(c.a), in_lengths(c.b), c.front});
                }
            }
        }
        ConvexSet out;
        if (held.empty()) {
            return out;
        }
        Vec2 lo, hi, part_lo, part_hi;
        bounds(face, lo, hi);
        set_bounds(part, part_lo, part_hi);
        const Real n = static_cast<Real>(side);
        const auto s = [&](Real i) { return lo.x + (hi.x - lo.x) * i / n; };
        const auto t = [&](Real j) { return lo.y + (hi.y - lo.y) * j / n; };
        const auto square = [&](Real at, Real from, Real to) {
            return std::clamp(static_cast<int>(std::floor((at - from) / (to - from) * n)), 0, side - 1);
        };
        const int first = square(part_lo.x, lo.x, hi.x), last = square(part_hi.x, lo.x, hi.x);
        const int bottom = square(part_lo.y, lo.y, hi.y), top = square(part_hi.y, lo.y, hi.y);
        const Vec2 step{(hi.x - lo.x) / n * unit.x, (hi.y - lo.y) / n * unit.y};
        Sides sides(in_lengths({s(static_cast<Real>(first) + Real(0.5)), t(static_cast<Real>(bottom) + Real(0.5))}),
                    step, last - first + 1, top - bottom + 1);
        sides.take(held, 0, last - first + 1, 0, top - bottom + 1);
        std::vector<Run> open;
        for (int j = bottom; j <= top + 1; ++j) {
            std::vector<Run> here;
            for (int i = first; j <= top && i <= last; ++i) {
                if (!sides.at(i - first, j - bottom)) {
                    continue;
                }
                if (!here.empty() && here.back().to == i) {
                    ++here.back().to;
                } else {
                    here.push_back({i, i + 1, j});
                }
            }
            // A run goes on where the next row has the same; else it ends as a rectangle.
            for (const Run& r : open) {
                const auto same = std::find_if(here.begin(), here.end(),
                                               [&](const Run& h) { return h.from == r.from && h.to == r.to; });
                if (same != here.end()) {
                    same->row = r.row;
                    continue;
                }
                const Real s0 = s(static_cast<Real>(r.from)), s1 = s(static_cast<Real>(r.to));
                const Real t0 = t(static_cast<Real>(r.row)), t1 = t(static_cast<Real>(j));
                out.push_back({{s0, t0}, {s1, t0}, {s1, t1}, {s0, t1}});
            }
            open = std::move(here);
        }
        return out;
    }

}  // namespace bolt::interface_build
