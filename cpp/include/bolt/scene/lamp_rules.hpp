// What a scene's lamps and sky must satisfy, and the plain sentence a consumer that does
// not read them yet refuses with.
#pragma once


#include "bolt/scene/types.hpp"

namespace bolt {

    // Throws std::invalid_argument naming the lamp (its kind and index) and the fault: a
    // negative or non-finite channel, a direction or an axis that is not a unit vector, a
    // cone with inner > outer or outside [0, pi], an angular size outside [0, pi / 2), a
    // sky map whose array is not 3 x width x height or holds a negative or non-finite
    // value, a sky map together with a non-zero constant environment.
    void validate_lamps(const Scene& scene);

}  // namespace bolt
