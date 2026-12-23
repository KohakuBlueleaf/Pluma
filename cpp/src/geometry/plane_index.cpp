#include "bolt/geometry/plane_index.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/core/numerics.hpp"
#include "bolt/geometry/box_index.hpp"

namespace bolt {

    PlaneIndex::PlaneIndex(const std::vector<PlaneItem>& planes, Real reach) : cell_(2.0 * reach) {
        Box3 box = empty_box();
        Real size = 0.0;
        for (std::size_t k = 0; k < planes.size(); ++k) {
            const auto [normal, point] = planes[k];
            Bucket& bucket = buckets_[cell_of(normal)];
            if (bucket.by_offset.empty()) {
                bucket.normal = normal;
            }
            bucket.by_offset.push_back({dot(point, bucket.normal), static_cast<int>(k)});
            widen(&box, point);
            size = std::max({size, std::abs(point.x), std::abs(point.y), std::abs(point.z)});
        }
        for (auto& [cell, bucket] : buckets_) {
            std::sort(bucket.by_offset.begin(), bucket.by_offset.end());
        }
        spread_ = planes.empty() ? Real(0) : length(box.hi - box.lo);
        rounding_ = numerics().region_tree_pad * size;
    }

    std::array<long, 3> PlaneIndex::cell_of(Vec3 n) const {
        return {std::lround(std::floor(n.x / cell_)), std::lround(std::floor(n.y / cell_)),
                std::lround(std::floor(n.z / cell_))};
    }

    void PlaneIndex::near(Vec3 n, Vec3 p, Real tol, std::vector<int>* out) const {
        out->clear();
        const std::array<long, 3> c = cell_of(n);
        for (long i = -1; i <= 1; ++i) {
            for (long j = -1; j <= 1; ++j) {
                for (long k = -1; k <= 1; ++k) {
                    const auto found = buckets_.find({c[0] + i, c[1] + j, c[2] + k});
                    if (found == buckets_.end()) {
                        continue;
                    }
                    // |(q - p) . m| <= |(q - p) . n| + |q - p| |m - n| for the bucket's normal m.
                    const Bucket& bucket = found->second;
                    const Real at = dot(p, bucket.normal);
                    const Real window = tol + spread_ * length(bucket.normal - n) + rounding_;
                    const auto begin = std::lower_bound(bucket.by_offset.begin(), bucket.by_offset.end(),
                                                        std::pair<Real, int>{at - window, -1});
                    for (auto it = begin; it != bucket.by_offset.end() && it->first <= at + window; ++it) {
                        out->push_back(it->second);
                    }
                }
            }
        }
        std::sort(out->begin(), out->end());
    }

}  // namespace bolt
