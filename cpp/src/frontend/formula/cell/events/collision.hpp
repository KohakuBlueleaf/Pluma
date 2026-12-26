// The handle of a collision in the medium, and the key of a line's free flight.
#pragma once

#include <cstdint>

#include "bolt/unified/unified_cell.hpp"

namespace bolt::detail {

    std::uint64_t bits_of(Real r);

    // A collision in the medium is an event whose handle holds the point (three words) and
    // the direction of the line that met it (the octahedral map of the sphere, each
    // coordinate on 31 bits, in the fourth word).
    Handle collision_handle(Vec3 point, Vec3 along);
    Vec3 collision_point(const Handle& h);
    Vec3 collision_along(const Handle& h);

    // The key of a line's free flight: the line's own key with its start and direction (a
    // probe that gives several lines one key still draws a flight for each).
    // The start is taken in the cell's own length `unit` and every number in steps of 1 / 65536 (keyed_word), so
    // that the key changes neither with the unit of the scene's lengths nor with the rounding of a number.
    std::uint64_t flight_key(const Line& line, Vec3 origin, Real unit);

}  // namespace bolt::detail
