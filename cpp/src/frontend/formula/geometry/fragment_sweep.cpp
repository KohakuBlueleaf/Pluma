#include "fragment_sweep.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace bolt {

    namespace detail {

        namespace {

            // The most cells a polygon stands in, in the mean.
            constexpr std::size_t CELLS_A_POLYGON = 6;

        }  // namespace

        FragmentSweep::FragmentSweep(const std::vector<const Poly3*>& polygons, Real share) : share_(share) {
            const std::size_t n = polygons.size();
            std::vector<Box> boxes(n);
            Real longest = 0;
            for (std::size_t m = 0; m < n; ++m) {
                Box& b = boxes[m];
                const Poly3& poly = *polygons[m];
                b.lo = b.hi = poly[0];
                for (const Vec3& v : poly) {
                    b.lo = {std::min(b.lo.x, v.x), std::min(b.lo.y, v.y), std::min(b.lo.z, v.z)};
                    b.hi = {std::max(b.hi.x, v.x), std::max(b.hi.y, v.y), std::max(b.hi.z, v.z)};
                }
                b.extent = poly_extent(poly);
                b.member = m;
                longest = std::max(longest, b.extent);
            }
            reach_most_ = share_ * longest;
            std::vector<std::size_t> order(n);
            std::iota(order.begin(), order.end(), std::size_t(0));
            std::sort(order.begin(), order.end(),
                      [&](std::size_t a, std::size_t b) { return boxes[a].lo.x < boxes[b].lo.x; });
            boxes_.reserve(n);
            for (const std::size_t m : order) {
                boxes_.push_back(boxes[m]);
            }
            if (n == 0) {
                return;
            }
            // The grid: a cell about as wide as the boxes are in the mean, and no more cells than polygons.
            Vec3 lo = boxes_[0].lo, hi = boxes_[0].hi;
            Real wide_y = 0, wide_z = 0;
            for (const Box& b : boxes_) {
                lo = {std::min(lo.x, b.lo.x), std::min(lo.y, b.lo.y), std::min(lo.z, b.lo.z)};
                hi = {std::max(hi.x, b.hi.x), std::max(hi.y, b.hi.y), std::max(hi.z, b.hi.z)};
                wide_y += b.hi.y - b.lo.y;
                wide_z += b.hi.z - b.lo.z;
            }
            const Vec3 size = hi - lo;
            const Real count = static_cast<Real>(n), most = std::sqrt(count);
            const auto cells = [&](Real span, Real wide) {
                return span > 0 ? static_cast<int>(std::clamp(wide > 0 ? span * count / wide : most, Real(1), most))
                                : 1;
            };
            int ny = cells(size.y, wide_y), nz = cells(size.z, wide_z);
            divide(ny, nz, lo, size);
            // Where a few are much larger than the rest they would stand in too many cells.
            while (places_.empty()) {
                ny = std::max(1, ny / 2);
                nz = std::max(1, nz / 2);
                divide(ny, nz, lo, size);
            }
        }

        // Fills the grid of ny x nz cells; leaves it empty where the polygons stand in too many.
        void FragmentSweep::divide(int ny, int nz, Vec3 lo, Vec3 size) {
            ny_ = ny;
            nz_ = nz;
            const auto cell = [](Real at, Real from, Real span, int cells) {
                return span > 0 ? static_cast<int>(
                                      std::clamp((at - from) / span * cells, Real(0), static_cast<Real>(cells - 1)))
                                : 0;
            };
            std::size_t all = 0;
            for (Box& b : boxes_) {
                b.y0 = cell(b.lo.y - reach_most_, lo.y, size.y, ny);
                b.y1 = cell(b.hi.y + reach_most_, lo.y, size.y, ny);
                b.z0 = cell(b.lo.z - reach_most_, lo.z, size.z, nz);
                b.z1 = cell(b.hi.z + reach_most_, lo.z, size.z, nz);
                all += static_cast<std::size_t>(b.y1 - b.y0 + 1) * static_cast<std::size_t>(b.z1 - b.z0 + 1);
            }
            if (ny * nz > 1 && all > CELLS_A_POLYGON * boxes_.size()) {
                return;
            }
            start_.assign(static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz) + 1, 0);
            const auto each_cell = [&](const Box& b, const auto& visit) {
                for (int y = b.y0; y <= b.y1; ++y) {
                    for (int z = b.z0; z <= b.z1; ++z) {
                        visit(static_cast<std::size_t>(y) * static_cast<std::size_t>(nz) + static_cast<std::size_t>(z));
                    }
                }
            };
            for (const Box& b : boxes_) {
                each_cell(b, [&](std::size_t c) { ++start_[c + 1]; });
            }
            std::partial_sum(start_.begin(), start_.end(), start_.begin());
            places_.resize(all);
            std::vector<std::size_t> next(start_.begin(), start_.end() - 1);
            for (std::size_t a = 0; a < boxes_.size(); ++a) {
                each_cell(boxes_[a], [&](std::size_t c) { places_[next[c]++] = a; });
            }
        }

        void FragmentSweep::beside(std::size_t a, std::vector<Beside>* out) const {
            out->clear();
            const Box& p = boxes_[a];
            const Real far = p.hi.x + reach_most_;
            for (int y = p.y0; y <= p.y1; ++y) {
                for (int z = p.z0; z <= p.z1; ++z) {
                    const std::size_t c =
                        static_cast<std::size_t>(y) * static_cast<std::size_t>(nz_) + static_cast<std::size_t>(z);
                    const auto end = places_.begin() + static_cast<std::ptrdiff_t>(start_[c + 1]);
                    for (auto at = std::upper_bound(places_.begin() + static_cast<std::ptrdiff_t>(start_[c]), end, a);
                         at != end; ++at) {
                        const Box& q = boxes_[*at];
                        if (q.lo.x > far) {
                            break;
                        }
                        // Of the cells that both stand in the first alone finds the pair.
                        if (std::max(p.y0, q.y0) != y || std::max(p.z0, q.z0) != z) {
                            continue;
                        }
                        const Real reach = share_ * std::max(p.extent, q.extent);
                        if (q.lo.y > p.hi.y + reach || q.hi.y < p.lo.y - reach || q.lo.z > p.hi.z + reach ||
                            q.hi.z < p.lo.z - reach) {
                            continue;
                        }
                        out->push_back({*at, reach});
                    }
                }
            }
            std::sort(out->begin(), out->end(), [](const Beside& x, const Beside& y) { return x.place < y.place; });
        }

    }  // namespace detail

}  // namespace bolt
