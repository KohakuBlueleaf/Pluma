#include "bolt/backend/read/front/places/lit_patches.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/by_width.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::front {

    namespace {

        // The patches whose weights are summed at once: few enough that a sum of them in single precision is right to
        // its last digits.
        constexpr std::size_t BLOCK = 256;

        struct Arrays {
            const Real *x, *y, *z, *nx, *ny, *nz, *power, *area, *extent, *height, *bend;
        };

        // Of numbers spread evenly within `half` about x: the share above 0, and the mean of what is above 0.
        inline Real share_above(Real x, Real half) {
            const Real low = x < -half ? -half : x, within = low > half ? half : low;
            return (within + half) / (2 * half);
        }
        inline Real mean_above(Real x, Real half, Real share) {
            return half * share * share + (x > half ? x - half : Real(0));
        }

        // The weights of n patches, and their sum.
        BOLT_BY_WIDTH Real weights(const Arrays& of, Vec3 at, Vec3 normal, Real* __restrict to, int n) {
            const Real* __restrict x = of.x, * __restrict y = of.y, * __restrict z = of.z;
            const Real* __restrict a = of.nx, * __restrict b = of.ny, * __restrict c = of.nz, * __restrict power = of.power;
            const Real* __restrict area = of.area, * __restrict extent = of.extent;
            const Real* __restrict height = of.height, * __restrict bend = of.bend;
            // (A spread of 0 is no number to divide by; one of the rounding of the way is none that counts.)
            constexpr Real LEAST = std::numeric_limits<Real>::min(), ROUND = std::numeric_limits<Real>::epsilon();
            Real sum = 0;
#pragma omp simd reduction(+ : sum)
            for (int k = 0; k < n; ++k) {
                const Real dx = x[k] - at.x, dy = y[k] - at.y, dz = z[k] - at.z;
                const Real r2 = dx * dx + dy * dy + dz * dz + LEAST, r = std::sqrt(r2), over = 1 / r;
                const Real ahead = dx * normal.x + dy * normal.y + dz * normal.z;
                const Real back = -(dx * a[k] + dy * b[k] + dz * c[k]);
                const Real turn = normal.x * a[k] + normal.y * b[k] + normal.z * c[k], flat = 1 - turn * turn;
                const Real up =
                    extent[k] * std::sqrt(flat > 0 ? flat : Real(0)) + height[k] * std::abs(turn) + ROUND * r;
                const Real off = height[k] + bend[k] * r + ROUND * r;
                const Real seen = share_above(ahead, up);
                const Real here = mean_above(ahead, up, seen) * over + seen / 2;
                const Real there = mean_above(back, off, share_above(back, off)) * over;
                const Real w = power[k] * here * there / (r2 + area[k] / PI);
                to[k] = w;
                sum += w;
            }
            return sum;
        }

        Real area_of(const std::array<Vec3, 3>& t) {
            return Real(0.5) * length(cross(t[1] - t[0], t[2] - t[0]));
        }

    }  // namespace

    bool LitPatches::add(Vec3 middle, Vec3 normal, Real radiance, const std::vector<std::array<Vec3, 3>>& shape) {
        Real whole = 0, far = 0, off = 0, bent = 0;
        for (const std::array<Vec3, 3>& t : shape) {
            const Vec3 across = cross(t[1] - t[0], t[2] - t[0]);
            const Real twice = length(across);
            whole += twice / 2;
            for (const Vec3 corner : t) {
                far = std::max(far, length(corner - middle));
                off = std::max(off, std::abs(dot(corner - middle, normal)));
            }
            if (twice > 0) {
                // (The order of a triangle's corners says nothing of its side.)
                const Vec3 own = (dot(across, normal) < 0 ? Real(-1) : Real(1)) / twice * across;
                bent = std::max(bent, length(own - normal));
            }
        }
        if (!(whole > 0)) {
            return false;
        }
        x.push_back(middle.x);
        y.push_back(middle.y);
        z.push_back(middle.z);
        nx.push_back(normal.x);
        ny.push_back(normal.y);
        nz.push_back(normal.z);
        power.push_back(radiance * whole);
        area.push_back(whole);
        extent.push_back(far);
        height.push_back(off);
        bend.push_back(bent);
        triangles.insert(triangles.end(), shape.begin(), shape.end());
        first_triangle.push_back(triangles.size());
        return true;
    }

    Vec3 LitPatches::point(std::size_t k, Real which, Vec2 u) const {
        Real left = which * area[k];
        std::size_t t = first_triangle[k];
        for (; t + 1 < first_triangle[k + 1]; ++t) {
            const Real here = area_of(triangles[t]);
            if (left < here) {
                break;
            }
            left -= here;
        }
        const std::array<Vec3, 3>& p = triangles[t];
        const Real root = std::sqrt(u.x);
        return (1 - root) * p[0] + (root * (1 - u.y)) * p[1] + (root * u.y) * p[2];
    }

    void PatchWeights::weigh(const LitPatches& of, Vec3 x, Vec3 normal) {
        weights_.resize(of.size());
        up_to_.clear();
        whole_ = 0;
        for (std::size_t k = 0; k < of.size(); k += BLOCK) {
            const auto from = [k](const std::vector<Real>& all) { return all.data() + k; };
            const Arrays block{from(of.x),      from(of.y),      from(of.z),     from(of.nx),
                               from(of.ny),     from(of.nz),     from(of.power), from(of.area),
                               from(of.extent), from(of.height), from(of.bend)};
            whole_ += weights(block, x, normal, weights_.data() + k, static_cast<int>(std::min(BLOCK, of.size() - k)));
            up_to_.push_back(whole_);
        }
    }

    std::size_t PatchWeights::draw(Real u) const {
        const Real at = u * whole_;
        std::size_t block =
            static_cast<std::size_t>(std::upper_bound(up_to_.begin(), up_to_.end(), at) - up_to_.begin());
        // (Rounding may take u to the end: the last block with light.)
        while (block >= up_to_.size() || !(up_to_[block] > (block > 0 ? up_to_[block - 1] : Real(0)))) {
            --block;
        }
        Real left = at - (block > 0 ? up_to_[block - 1] : Real(0));
        std::size_t found = block * BLOCK;
        for (std::size_t k = block * BLOCK; k < std::min(weights_.size(), (block + 1) * BLOCK); ++k) {
            if (weights_[k] > 0) {
                found = k;
                if (left < weights_[k]) {
                    break;
                }
                left -= weights_[k];
            }
        }
        return found;
    }

}  // namespace bolt::front
