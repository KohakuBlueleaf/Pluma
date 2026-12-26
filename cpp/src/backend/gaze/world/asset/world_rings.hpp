// Light that goes round among a few private unknowns, summed in closed form (docs/gaze.md 2).
#pragma once

#include <vector>

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // Finds the rings of a part and puts every round of them into the blocks that lead to them: with G the transfers
    // inside a ring, p = f + G p + ... becomes p = (I - G)^-1 (f + ...). The light p is the same; only the waves that
    // find it are fewer.
    std::vector<Ring> sum_rings(FieldPart* part, const CellEntries& entries);

    // The same for light laid on the private unknowns directly; and of the sum what has gone on in its ring at least
    // once, without the light as it was laid.
    void sum_rings(const std::vector<Ring>& rings, std::vector<std::vector<Colour>>* laid);
    std::vector<std::vector<Colour>> again_in_rings(const std::vector<Ring>& rings,
                                                    const std::vector<std::vector<Colour>>& laid);

}  // namespace bolt::gaze
