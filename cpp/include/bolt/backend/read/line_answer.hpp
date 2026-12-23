// The answer of one camera line, in radiance, before any weight of the camera: what the read hands to the
// instrument (docs/read_halves.md).
#pragma once

#include <cstdint>

#include "bolt/backend/read/stats.hpp"

namespace bolt {

    struct LineAnswer {
        Colour value{};
        // The parts and the estimates beside the value, and whether a number was drawn for it: a repetition is then
        // another answer.
        LookupTally tally;
        // The paths it took, a bit each.
        static constexpr std::uint8_t LOOKUP = 1, LINES = 2, FACES = 4, WALKED = 8, RANDOM = 16, PREDICTED = 32;
        std::uint8_t path = 0;
        std::int32_t repetition = 0;
    };

}  // namespace bolt
