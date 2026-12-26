#include "bolt/backend/gaze/demand.hpp"

#include "waves/telling_apart.hpp"

namespace bolt::gaze {

    Region find_region(World& world, const Measurement& measurement, const GazeCounts& counts) {
        return find_region(world, measurement, counts, StandsStill{});
    }

    Region find_region(World& world, const Measurement& measurement, const GazeCounts& counts,
                       const StandsStill& stands_still) {
        if (counts.pixel > 0 && world.tree() != nullptr) {
            return find_region_apart(world, measurement, counts, nullptr, stands_still);
        }
        LookCounts looks;
        const Transport transport{
            [&](int cell) -> const Asset& { return world.asset(cell); },
            [&](const std::vector<Looking>& asked) { return look_out(world, asked, counts, &looks); }};
        Region region = find_region(transport, measurement, counts, stands_still);
        region.looks = looks;
        return region;
    }

}  // namespace bolt::gaze
