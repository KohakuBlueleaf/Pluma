// The part of a bin of an area lamp that a point sees past the opaque triangles between them, and its moment
// (docs/implementation/finite_bins.md).
#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "bolt/backend/read/stats.hpp"
#include "bolt/core/vec.hpp"

namespace bolt::light_maps {

    // The opaque triangles are taken in runs of so many, each with a box.
    constexpr std::size_t RUN = 16;
    using SupportBox = std::array<Vec3, 2>;
    using Triangle3 = std::array<Vec3, 3>;
    using LitPolygon = std::vector<Vec3>;

    // The boxes of the runs; none for fewer triangles than one run.
    std::vector<SupportBox> support_boxes(const std::vector<std::array<Vec3, 3>>& triangles);

    // A triangle gains at most one vertex per half-plane cut (docs/implementation/finite_bins.md).
    int clip_bin(const Vec3* vertices, int count, Vec3 origin, Vec3 normal, Real offset, Vec3* out);

    // Subtract the union of opaque shadows from the emitter bin; false (and no pieces) where the work limit is met.
    bool lit_pieces(const std::array<Vec3, 3>& bin, Vec3 x, const std::vector<std::array<Vec3, 3>>& support,
                    std::size_t budget, std::vector<LitPolygon>& pieces, ReadStats* stats,
                    const std::vector<SupportBox>& boxes);

    // First solid-angle moment of the visible bin on one side of the tangent plane.
    Vec3 bin_moment(const Vec3* visible, int count, Vec3 x, Vec3 normal);

}  // namespace bolt::light_maps
