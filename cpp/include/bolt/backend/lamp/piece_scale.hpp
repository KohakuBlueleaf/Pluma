// What the size of a lamp's map is measured by (docs/implementation/read.md 7.2): the pieces that receive its light.
#pragma once

#include "bolt/core/real.hpp"

namespace bolt {

    // The median area of the pieces, and half the extent of what they stand on. No area: the least size.
    struct PieceScale {
        Real area = 0, radius = 0;
    };

}  // namespace bolt
