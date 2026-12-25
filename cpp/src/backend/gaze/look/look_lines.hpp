// The lines of section 5 (docs/gaze.md): drawn from those that leave the seen cell again without a broad
// event in it.
#pragma once

#include <span>

#include "bolt/backend/gaze/follow.hpp"
#include "bolt/backend/gaze/look.hpp"

namespace bolt::gaze {

    // A point of the look whose line meets an out-entry that something comes through: the line, where it enters
    // the cell seen, and the part of the entry's measure it stands for.
    struct Opening {
        LineStart line;
        Real measure = 0;
    };

    // Adds to `relation` what `count` lines of the entry bring. One way through the seen cell is drawn for every
    // opening; the lines are taken from all of them in proportion to measure x the largest channel of what is left
    // of the line over the chance of its way, each carrying relation->through / count times its weight over that
    // channel. Relation::tried and went_on are set; where no opening finds a way in about counts.max_tries tries,
    // nothing is added.
    void draw_lines(World& world, Port in, std::span<const Opening> openings, int count, const GazeCounts& counts,
                    Relation* relation, LookCounts* done);

}  // namespace bolt::gaze
