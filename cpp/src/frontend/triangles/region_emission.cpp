#include "region_emission.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>

#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/common/region_cell.hpp"

namespace bolt {

    namespace detail {

        namespace {

            // The purpose of the third number of a point.
            constexpr std::uint64_t DEPTH = 3;

        }  // namespace

        bool emits(const MediumLaw& law) {
            return law.sigma > 0.0 && (law.emitted.x > 0.0 || law.emitted.y > 0.0 || law.emitted.z > 0.0);
        }

        RegionEmission::RegionEmission(const CellGeometry& geometry, const MediumLaw& law,
                                       std::shared_ptr<const RegionSolids> solids)
            : solids_(std::move(solids)) {
            int vertices = 0;
            for (const FaceGeometry& f : geometry.faces) {
                for (const Vec2& p : f.polygon) {
                    apex_ = apex_ + f.point(p);
                    ++vertices;
                }
            }
            apex_ = (1.0 / static_cast<Real>(vertices)) * apex_;
            Real volume = 0.0;
            for (const FaceGeometry& f : geometry.faces) {
                for (std::size_t k = 1; k + 1 < f.polygon.size(); ++k) {
                    const Pyramid p{f.point(f.polygon[0]), f.point(f.polygon[k]), f.point(f.polygon[k + 1])};
                    volume += std::abs(dot(p.a - apex_, cross(p.b - apex_, p.c - apex_))) / 6.0;
                    pyramids_.push_back(p);
                    cumulative_.push_back(volume);
                }
            }
            const Real free = solids_->any() ? std::max<Real>(0.0, solids_->free_volume()) : volume;
            power_ = (4.0 * PI * law.sigma * free) * law.emitted;
        }

        Vec3 RegionEmission::point(Vec2 u, Real h) const {
            const Real x = u.x * cumulative_.back();
            const auto k =
                std::min(static_cast<std::size_t>(std::upper_bound(cumulative_.begin(), cumulative_.end(), x) -
                                                  cumulative_.begin()),
                         cumulative_.size() - 1);
            const Real before = k == 0 ? Real(0.0) : cumulative_[k - 1];
            const Real within = std::clamp<Real>((x - before) / (cumulative_[k] - before), 0.0, 1.0);
            // The point of the base by (within, u.y); the depth by a third number, which the two pairs cannot place:
            // the volume up to the share h of the height is h^3.
            const Real depth = std::cbrt(h);
            const Real s = std::sqrt(within);
            const Pyramid& p = pyramids_[k];
            const Vec3 base = (1.0 - s) * p.a + (s * (1.0 - u.y)) * p.b + (s * u.y) * p.c;
            return apex_ + depth * (base - apex_);
        }

        Line RegionEmission::line(int of, Vec2 u, Vec2 v) const {
            const auto number = [&](std::uint64_t purpose) {
                return keyed_uniform(pack_real(u.x), pack_real(u.y), pack_real(v.x), purpose);
            };
            Line l;
            l.start = Line::Start::INSIDE;
            l.carries = Line::Carries::LIGHT;
            l.origin = point(u, number(DEPTH));
            // A point in a solid is drawn again: uniform in what is left.
            for (std::uint64_t k = 1;
                 solids_->any() && power_.x + power_.y + power_.z > 0.0 && solids_->holds(l.origin); ++k) {
                l.origin = point({number(DEPTH + 3 * k), number(DEPTH + 3 * k + 1)}, number(DEPTH + 3 * k + 2));
            }
            l.direction = uniform_sphere(v);
            l.weight = (1.0 / static_cast<Real>(of)) * power_;
            return l;
        }

        Source with_medium(Source surfaces, const CellGeometry& geometry, const MediumLaw& law,
                           std::shared_ptr<const RegionSolids> solids) {
            const auto medium = std::make_shared<const RegionEmission>(geometry, law, std::move(solids));
            const auto sum = [](Colour c) { return c.x + c.y + c.z; };
            Source s = std::move(surfaces);
            const Real own = s.emit ? sum(s.bounds.power) : Real(0.0);
            const Real share = own / (own + sum(medium->power()));
            // Every surface of the region lies in it.
            Vec3 lo = geometry.faces.front().point(geometry.faces.front().polygon.front()), hi = lo;
            for (const FaceGeometry& f : geometry.faces) {
                for (const Vec2& st : f.polygon) {
                    const Vec3 p = f.point(st);
                    lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                    hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                }
            }
            s.bounds.box_lo = lo;
            s.bounds.box_hi = hi;
            s.bounds.cone_axis = {0.0, 0.0, 1.0};
            s.bounds.cone_cosine = -1.0;
            s.bounds.power = s.bounds.power + medium->power();
            s.volume = true;
            s.emit = [medium, share, surface = std::move(s.emit)](int k, int of, Vec2 u, Vec2 v) {
                const bool on_surface = u.x < share;
                const Real part = on_surface ? share : Real(1.0) - share;
                u.x = std::min<Real>((on_surface ? u.x : u.x - share) / part, std::nextafter(Real(1.0), Real(0.0)));
                Line l = on_surface ? surface(k, of, u, v) : medium->line(of, u, v);
                l.weight = (1.0 / part) * l.weight;
                return l;
            };
            return s;
        }

    }  // namespace detail

}  // namespace bolt
