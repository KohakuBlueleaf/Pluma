// The mean distance of every event to what it sees, by one line of each (docs/read_halves.md 4d).
#pragma once

#include <vector>

#include "bolt/core/vec.hpp"

namespace bolt::front {

    struct EventWay {
        Vec3 point{}, normal{};
        // What its own line says of 1 over the distance, in the mean over the hemisphere by the cosine; and how far a
        // pixel reaches where it stands.
        Real near = 0, pixel = 0;
    };
    // 1 over the mean of `near` over the `count` events nearest to each that lie on its surface, itself among them, or
    // those there are within `count` pixels. On its surface: the cosine between the normals is above `facing`, and
    // `off_surface` is under 1; the way counts over what that leaves of 1. An event counts by one less the square of
    // its way over that of the farthest, so that it does not matter which of two that lie equally far is taken.
    // Infinity where none of these lines met a thing.
    std::vector<Real> mean_ways(const std::vector<EventWay>& events, int count, Real facing);

}  // namespace bolt::front
