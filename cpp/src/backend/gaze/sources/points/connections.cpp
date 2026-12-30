#include "connections.hpp"

#include <stdexcept>

#include "../lamps/lamp_lines.hpp"
#include "connection_start.hpp"
#include "sky_draws.hpp"

namespace bolt::gaze {

    Connections connect(World& world, const Region& region, const NearLamps& lamps, const GazeCounts& counts,
                        Real line_worth) {
        if (!(counts.source_price > 0)) {
            throw std::invalid_argument("gaze: a connection needs a price above 0");
        }
        std::vector<StartFace> faces(lamps.faces().size());
        world.in_parallel(faces.size(), [&](std::size_t n) { faces[n] = start_face(world, lamps.faces()[n]); });
        Connections all = connect_lamps(world, region, faces, counts, line_worth);
        const Connections sky = connect_sky(world, region, faces, counts);
        all.laid.insert(all.laid.end(), sky.laid.begin(), sky.laid.end());
        all.taken.insert(sky.taken.begin(), sky.taken.end());
        all.tested += sky.tested;
        world.count_sources_tested(all.lamps.tested);
        return all;
    }

}  // namespace bolt::gaze
