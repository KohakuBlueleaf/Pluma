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
            // Where the sky through its narrow lobes belongs, -1: it has none; and the light it has from its lamps, the
            // largest channel per unit weight.
            std::int64_t through_lobes = -1;
            Real direct = 0;
            // The share of its light that is still asked for here, for the places bring the rest (not what comes
            // through the narrow lobes).
            Real left = 1;
            // Its place in Heard::event.
            std::uint32_t heard = 0;
        };
        std::vector<At> events;
        // The light that lines have brought from the sky through those lobes, and the event (of `events`): it falls
        // where the event asks for the sky itself.
        struct Brought {
            std::uint32_t light = 0, at = 0;
        };
        std::vector<Brought> brought;

        std::size_t bytes() const { return events.size() * sizeof(At) + brought.size() * sizeof(Brought); }
    };

}  // namespace bolt::front
