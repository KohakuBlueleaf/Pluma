// An environment map in parts by direction (BroadParts): blocks of whole pixels, each drawn within by the map's own
// luminance.
#pragma once

#include "items.hpp"

namespace bolt::empty_detail {

    // On at most `rows` rows and twice as many columns, no more than the map has.
    BroadParts parts_of(const EnvironmentMap& map, const Sphere& scene, int rows);

}  // namespace bolt::empty_detail
