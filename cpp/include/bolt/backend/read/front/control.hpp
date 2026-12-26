// The control of a continued line (docs/implementation/read.md 7, "Shell control on split samples"): at its first
// crossing the solved radiance there may stand for the rest of its path. The Ray read uses it; nothing else rests on
// it.
#pragma once

#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/read/front/record.hpp"
#include "bolt/backend/read/stats.hpp"
#include "bolt/backend/solve/solution.hpp"

namespace bolt::front {

    class Control {
    public:
        // `gain`: the largest inverse probability of going on. The scene's entries and the solution must outlive it.
        Control(const AssembledScene& scene, const FieldSolution& solution, int gain)
            : scene_(scene), solution_(solution), gain_(gain) {}

        struct Verdict {
            // No test where the crossing has no light, or its light varies too much to stand for a path's.
            bool tested = false, goes_on = true;
            // The probability of going on, and the weighted light that stands for the rest.
            Real probability = 1.0;
            Colour stands_for{};
        };
        Verdict at(const Crossing& crossing, ReadStats& stats) const;

    private:
        const AssembledScene& scene_;
        const FieldSolution& solution_;
        int gain_;
    };

}  // namespace bolt::front
