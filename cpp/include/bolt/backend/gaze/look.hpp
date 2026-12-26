// An asked entry looks out, and what comes through (docs/gaze.md 4, 5).
#pragma once

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    struct LookCounts {
        // The entries (or groups of them) that looked, the directions of faces drawn, their points, and the regions
        // drawn on them.
        long looks = 0, directions = 0, points = 0, regions_drawn = 0;
        // The entries whose points went on into a node that was opened, and those points (section 13).
        long went_on = 0, points_on = 0;
        // Tries of lines and those refused, their answers and events (in the seen cell and after it).
        long lines = 0, lines_refused = 0, segments = 0, events = 0;
        Real largest_row = 0;  // of (B1) and (B3), over the entry's measure
        // Over all looks: the measure, of it what comes through, what no piece took (`lost`), and what comes
        // through and is unknown (an entry whose tries found no line, less what the field's way carries).
        Real measure = 0, through = 0, lost = 0, unknown = 0;
        void add(const LookCounts& other);
    };

    // In-entries of one face that look out together, each with its demand w nu. At a `level` above 0 each is the first
    // of a group (docs/gaze.md 13) and looks for all of it, with the demand of all.
    struct Looking {
        Face face;
        std::vector<Port> in;
        std::vector<Real> demand;
        int level = 0;
    };

    // (LOOK) for in-entries of one face, `demand[k]` the demand w nu of `in[k]` (its number of lines follows it).
    // For every direction of their squares the first faces are found at once for all of them, at
    // counts.look_points^2 regular points of a grid cell; a point carries its equal part of its piece. The result
    // does not depend on which other entries of the face are asked with it. Throws where (B1) or (B3) does not
    // hold to numerics().gaze_row_excess, with the entry's name. `done` may be null. An entry goes by the field
    // where nothing it sees turns light and its demand is under one line's price.
    std::vector<Relation> look_out(World& world, Face face, const std::vector<Port>& in,
                                   const std::vector<Real>& demand, const GazeCounts& counts, LookCounts* done);

    // The same for many at once, on all threads: first what each sees, then the lines of every entry by itself. Looks
    // after each other of one face and one direction square go through its directions together, whatever their levels.
    std::vector<std::vector<Relation>> look_out(World& world, const std::vector<Looking>& looks,
                                                const GazeCounts& counts, LookCounts* done);

    // What the entries see first and the sky, nothing else: no line, no demand, no way through (section 7: a
    // piece that was not asked looks at its near lamps).
    std::vector<Relation> look_seen(World& world, Face face, const std::vector<Port>& in, const GazeCounts& counts,
                                    LookCounts* done, int level = 0);

}  // namespace bolt::gaze
