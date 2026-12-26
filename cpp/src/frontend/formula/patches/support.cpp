#include "support.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

#include "bolt/core/numerics.hpp"

namespace bolt::detail {

    Real support_norm2(const Patch& q, Vec3 point) {
        const Vec3 d = point - q.centroid;
        if (q.box) {
            return dot(d, d) / (q.radius * q.radius);
        }
        const Real x = dot(d, q.frame.t1) / (2.0 * q.half.x), y = dot(d, q.frame.t2) / (2.0 * q.half.y);
        return x * x + y * y;
    }

    namespace {

        // The extent of a surface patch's support along the unit direction u (the support
        // function of its ellipse).
        Real support_along(const Patch& q, Vec3 u) {
            const Real a = 2.0 * q.half.x * dot(q.frame.t1, u), b = 2.0 * q.half.y * dot(q.frame.t2, u);
            return std::sqrt(a * a + b * b);
        }

    }  // namespace

    bool supports_meet(const Patch& a, const Patch& b) {
        const Vec3 d = b.centroid - a.centroid;
        const Real distance = length(d);
        if (!(distance > 0.0)) {
            return true;
        }
        const Vec3 u = (1.0 / distance) * d;
        return distance < support_along(a, u) + support_along(b, u);
    }

    void build_support_of(std::vector<Patch>& patches, const std::vector<std::vector<int>>& adjacent,
                          const std::vector<char>* dark, const CoveredParts* covered) {
        const auto kind = [&](int q) { return dark != nullptr && (*dark)[static_cast<std::size_t>(q)] != 0; };
        for (std::size_t q = 0; q < patches.size(); ++q) {
            Patch& p = patches[q];
            if (p.box) {
                continue;
            }
            p.neighbours.assign(1, static_cast<int>(q));
            const bool mine = kind(static_cast<int>(q));
            std::vector<int> reach;
            for (const int a : adjacent[q]) {
                if (kind(a) != mine) {
                    continue;
                }
                reach.push_back(a);
                for (const int b : adjacent[static_cast<std::size_t>(a)]) {
                    if (kind(b) == mine) {
                        reach.push_back(b);
                    }
                }
            }
            std::sort(reach.begin(), reach.end());
            reach.erase(std::unique(reach.begin(), reach.end()), reach.end());
            for (const int r : reach) {
                const Patch& other = patches[static_cast<std::size_t>(r)];
                if (r == static_cast<int>(q)) {
                    continue;
                }
                if (mine || p.face < 0 || p.face != other.face ||
                    !through_covered(covered, p.face, p.centroid, other.centroid)) {
                    if (supports_meet(other, p)) {
                        p.neighbours.push_back(r);
                    }
                    continue;
                }
                // The straight line between the centroids crosses a covered part: the supports meet over the
                // path around it when that path is shorter than the extents of the two supports along the
                // joining line (the same sum the straight test uses).
                const Vec3 d = other.centroid - p.centroid;
                const Real distance = length(d);
                if (!(distance > 0.0)) {
                    continue;
                }
                const Vec3 u = (1.0 / distance) * d;
                const Real reach_sum = support_along(other, u) + support_along(p, u);
                const auto euclid = [](Vec3 v) { return length(v); };
                if (open_length(covered, p.face, p.centroid, other.centroid, euclid, reach_sum) < reach_sum) {
                    p.neighbours.push_back(r);
                }
            }
        }
    }

    void PatchSet::fix_support(const std::vector<char>& dark_leaving) {
        std::vector<char> dark(patches_.size(), 0);
        for (std::size_t q = 0; q < patches_.size(); ++q) {
            const Patch& p = patches_[q];
            if (p.box) {
                continue;
            }
            const int states = p.uniform ? 1 : K_ * K_;
            bool all = true;
            for (int s = 0; s < states && all; ++s) {
                all = dark_leaving[static_cast<std::size_t>(leaving_first_[q] + s)] != 0;
            }
            dark[q] = all ? 1 : 0;
        }
        // The covered parts of the faces: the fragments of the dark patches that lie in a face.
        CoveredParts covered(geometry_->faces.size());
        for (std::size_t q = 0; q < patches_.size(); ++q) {
            if (!dark[q] || patches_[q].face < 0) {
                continue;
            }
            for (const int fi : patches_[q].fragments) {
                CoveredPart part;
                part.poly = shape_->fragments[static_cast<std::size_t>(fi)].poly;
                part.lo = part.hi = part.poly[0];
                for (const Vec3& v : part.poly) {
                    part.lo = {std::min(part.lo.x, v.x), std::min(part.lo.y, v.y), std::min(part.lo.z, v.z)};
                    part.hi = {std::max(part.hi.x, v.x), std::max(part.hi.y, v.y), std::max(part.hi.z, v.z)};
                }
                part.tol = numerics().component_edge * poly_extent(part.poly);
                covered[static_cast<std::size_t>(patches_[q].face)].push_back(std::move(part));
            }
        }
        build_support_of(patches_, shape_->adjacent, &dark, &covered);
        dark_ = std::move(dark);
    }

}  // namespace bolt::detail
