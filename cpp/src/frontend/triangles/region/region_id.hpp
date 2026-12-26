// What a region's ray part is made of, as numbers two regions are compared by (Declaration::content, form, lengths).
#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "bolt/frontend/triangles/pieces/blocked.hpp"
#include "bolt/scene/types.hpp"
#include "region_content.hpp"
#include "region_medium.hpp"

namespace bolt::detail {

    struct RegionId {
        std::uint64_t content = 0, form = 0;
        std::vector<Real> lengths;
    };

    // Equal contents for regions whose pieces, materials, medium and glass bodies are equal in their own frames.
    // `texture_numbers`: texture_number of each of the scene's textures. (Left out: the length within which a point
    // lies on a surface's plane. It guards against rounding, and follows the scene's largest coordinate.)
    RegionId region_id(const Scene& scene, const RegionContent& content, const std::optional<MediumLaw>& medium,
                       const std::vector<std::vector<BodySection>>& bodies,
                       const std::vector<std::uint64_t>& texture_numbers);

}  // namespace bolt::detail
