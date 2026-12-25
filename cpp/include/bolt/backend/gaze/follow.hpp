// A line that carries RADIANCE followed through passes, mirrors and glass to its first broad events
// (docs/gaze.md 3, 5): the one follower of the gaze.
#pragma once

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // Where a line starts, in the world: in the empty space (`cell` the one it has just left, or
    // -1), entering `cell` through `face` at `st`, or inside `cell`.
    struct LineStart {
        enum class At { EMPTY, ENTER, INSIDE } at = At::EMPTY;
        Vec3 point{}, direction{};
        int cell = -1, face = -1;
        Vec2 st;
        Colour weight{1, 1, 1};
        std::uint64_t key = 0;
        // The way it has come before (EmissionMet::way).
        front::Way way = front::Way::STRAIGHT;
        int turned_by = -1;
    };

    // The weight that was not followed, by what ended it.
    struct NotFollowed {
        // Below the cut of the weight, past `line_steps` answers, and ended by a cell's work budget.
        Colour by_weight{}, by_steps{}, by_budget{};
        Colour sum() const { return by_weight + by_steps + by_budget; }
    };

    struct Followed {
        // The broad events, their rows times the line's weight there; and that weight, by event.
        std::vector<LineEnd> ends;
        std::vector<Colour> weights;
        std::vector<Vec3> places;  // where each of them is, in the world
        // The radiance met (an emitter, an event's own value), times the weight.
        std::vector<EmissionMet> emitted;
        // The lines that met no region any more: the direction in the world, the weight, and whether the line was
        // turned on its way.
        struct Left {
            Vec3 direction{};
            Colour weight{};
            bool turned = false;
        };
        std::vector<Left> left;
        NotFollowed cut;
        long segments = 0, events = 0;
    };

    // A cell names the unknowns of a row by its asset, so the asset of every cell met is made before the
    // cell is asked. Every threshold on a weight is relative to the weight the line started with. Lines may be
    // followed from several threads at once. Throws std::runtime_error, with the number of the cell, for a cell
    // with no ray part and for one that answers a broad event with no row.
    Followed follow(World& world, const LineStart& start, const GazeCounts& counts);

}  // namespace bolt::gaze
