// The clear box: a box that lets lines straight through, all of them or a share (a hand-written unified cell).
#pragma once

#include "bolt/frontend/handmade/handmade_cell.hpp"

namespace bolt {

    // The box [-half, half] with count n and K squares, empty: a line that enters by any face crosses it and leaves
    // with the weight `tint` (a PASS), however long its way. With `open` below 1 it is a screen of holes too fine to be
    // placed: of the lines only that share goes through, drawn by the line's key, and the others end at the face. A
    // segment through its inside has the transmittance open x tint. Rays only; it reflects, turns and emits nothing.
    HandmadeCell clear_box(Vec3 half, int n, int K, Colour tint, Real open = 1.0);

}  // namespace bolt
