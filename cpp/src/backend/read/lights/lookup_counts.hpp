// Adds the counts of one look-up in a map to those of the read.
#pragma once

#include "bolt/backend/pencil/lookup.hpp"
#include "bolt/backend/read/stats.hpp"

namespace bolt::light_maps {

    inline void add_lookup(ReadStats* stats, const PencilLookupCounts& counts) {
        stats->map_asked += counts.asked;
        stats->map_seen += counts.seen;
        stats->map_hidden += counts.hidden;
        stats->map_unsure += counts.unsure;
        stats->map_reasons.resize(UNSURE_KINDS, 0);
        for (int q = 0; q < UNSURE_KINDS; ++q) {
            stats->map_reasons[static_cast<std::size_t>(q)] += counts.by_reason[q];
        }
    }

}  // namespace bolt::light_maps
