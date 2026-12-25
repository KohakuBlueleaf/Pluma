// The private unknowns of a cell that light never leaves again (docs/gaze.md 2).
#pragma once

#include <vector>

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // What was taken out of a cell's blocks because it led there.
    struct Shut {
        // The transfers taken out, by the set they came from.
        struct Taken {
            SetId from;
            std::vector<int> cols;
            std::vector<Colour> vals;
        };
        std::vector<Taken> taken;
        // The light they carry away when `in` stands on the in-entries and `held` on the private unknowns.
        Colour of(const std::vector<Colour>& in, const std::vector<std::vector<Colour>>& held) const;
    };

    // Finds the unknowns light can neither leave nor be absorbed from, going back from the exits and from what absorbs,
    // and takes every transfer into them out of `part`. A share under `least` of what an unknown holds is none.
    Shut shut_in(FieldPart* part, Real least);

}  // namespace bolt::gaze
