// The sky as a line finds it (docs/gaze.md 7): the empty space's light that is not a source without extent.
#pragma once

#include "bolt/backend/carry/carrier.hpp"

namespace bolt::gaze {

    class SkyFound {
    public:
        explicit SkyFound(const Carrier& carrier);
        // The radiance found along the unit direction d of the world.
        Colour operator()(Vec3 d) const;

    private:
        const UnifiedCell* empty_ = nullptr;
    };

}  // namespace bolt::gaze
