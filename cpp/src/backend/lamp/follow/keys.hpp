// The keyed numbers of a followed line, and two small functions of its weight.
#pragma once

#include <algorithm>
#include <cstdint>

#include "bolt/core/colour.hpp"

namespace bolt {
    namespace lamp_detail {

        // What the step and the lines of an event add to a line's key (the carried
        // walk's own constants: a line is keyed the same way there and here).
        inline constexpr std::uint64_t KEY_STEP = 0x51ed2701f3a5c2b7ULL;
        inline constexpr std::uint64_t KEY_LINE = 0x2545f4914f6cdd1dULL;
        // What a number of an event decides: the i-th line's two numbers.
        inline constexpr std::uint64_t PURPOSE_LINE = 100;
        // The number that draws the one line of an event.
        inline constexpr std::uint64_t PURPOSE_ONE_LINE = 98;

        // a / b by channel, 0 where b is 0 (a visit's throughput: the exit's weight over the entering weight).
        inline Colour channel_ratio(Colour a, Colour b) {
            return Colour{b.x > 0.0 ? Real(a.x / b.x) : Real(0.0), b.y > 0.0 ? Real(a.y / b.y) : Real(0.0),
                          b.z > 0.0 ? Real(a.z / b.z) : Real(0.0)};
        }

        inline Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

    }  // namespace lamp_detail
}  // namespace bolt
