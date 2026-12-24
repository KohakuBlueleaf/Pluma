// The connections to the broad part of the sky that are made after all others, when it is known where the sky stands
// open (docs/gaze.md 12): the events they start from, and where in a record their light belongs.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "bolt/unified/ray_part.hpp"

namespace bolt::front {

    struct LampGroup;

    struct OpenSky {
        struct At {
            // The place in Record::light that is kept for it.
            std::uint32_t light = 0;
            // The event as Lamps takes it, with the line's weight there; whether it is a camera event.
            int cell = -1;
            Answer answer;
            Vec3 point{};
            Colour weight{};
            std::uint64_t stream = 0, sample = 0, key = 0;
            bool camera = false;
            const LampGroup* group = nullptr;
        };
        std::vector<At> events;

        std::size_t bytes() const { return events.size() * sizeof(At); }
    };

}  // namespace bolt::front
