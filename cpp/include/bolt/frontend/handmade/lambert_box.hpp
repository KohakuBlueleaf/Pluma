// The Lambert box: an opaque box whose chosen faces reflect, let through and emit by the cosine law
// (a hand-written unified cell).
#pragma once

#include <array>

#include "bolt/frontend/handmade/handmade_cell.hpp"

namespace bolt {

    // What the chosen faces do, the same for all of them; a face that is not chosen is black.
    struct LambertFaces {
        std::array<bool, 6> lit{};
        // The albedo, the share that leaves by the facing point of the opposite face, the radiance emitted.
        Colour reflect{}, transmit{}, emit{};
        // Whether the cell asks that its source go by its own lines; then it gives no form of it on entries.
        bool source_by_lines = false;
    };

    // The box [-half, half] with count n and K squares. A line that enters a chosen face meets an EVENT at
    // distance 0. Its light leaves in part `reflect` from the same point and in part `transmit` from the
    // facing point of the opposite face, both by the cosine law; the event carries `emit` as its value. No
    // light crosses the box in any other way (no KEPT block). The field part is a closed form on any entries;
    // the source has its field form, `emit` and `toward`. With `transmit` the event has no kernel: a
    // connection is taken from the event's own point, and half of this light starts elsewhere.
    HandmadeCell lambert_box(Vec3 half, int n, int K, const LambertFaces& faces);

}  // namespace bolt
