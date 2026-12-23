// The region and the light of its sources (docs/gaze.md 6, 7), the second beginning before the first has ended.
#pragma once

#include "bolt/backend/gaze/sources.hpp"

namespace bolt::gaze {

    struct LitRegion {
        Region region;
        Sources sources;
        // The wave after which the sources began, -1 where they began after the last; and the pieces whose light was
        // laid anew after the waves: those that changed since.
        int begun_at = -1;
        long pieces_anew = 0;
        // Until the waves ended, and from there until the sources had.
        Real region_seconds = 0, sources_seconds = 0;
    };

    // The sources begin on a second team of as many threads when the region has stood still for counts.still_waves,
    // on a team of one after the waves. The result does not depend on the threads.
    LitRegion find_lit_region(World& world, const Measurement& measurement, const GazeCounts& counts);

    // Lays anew, and in the place of what they had, the light on the entries of the pieces of `region` that were not in
    // `before`, that have demand on an entry that had none there, whose face was not asked there, or that take in the
    // field what comes through a cell that was not in the solve there. `sources` are the
    // entry_sources of `before`. Returns how many pieces.
    long lay_changed(World& world, const Region& before, Region* region, const GazeCounts& counts, Sources* sources);

}  // namespace bolt::gaze
