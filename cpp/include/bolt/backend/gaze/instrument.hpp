// The measurement asks (docs/gaze.md 3): beams of a fixed angular width, followed to their first
// broad events.
#pragma once

#include "bolt/backend/carry/camera.hpp"
#include "bolt/backend/gaze/follow.hpp"

namespace bolt::gaze {

    // One broad event of one line: the row on the unknowns of its cell (IN and PRIVATE), the line's
    // weight in it, and the largest channel of that weight; `beam` the beam it belongs to.
    struct FirstEvent {
        int beam = -1, cell = -1;
        std::vector<std::pair<Unknown, Colour>> row;
        Real weight = 0;
        Vec3 place{};  // in the world
    };

    // Some first events beside each other, by one of them: its cell, place and normal, and the weight of all.
    struct Receivers {
        int cell = -1;
        Vec3 point{}, normal{};  // in the world
        Real weight = 0;
    };

    struct Measurement {
        int beams = 0;
        // In the order of the beams, their lines and a line's events.
        std::vector<FirstEvent> events;
        long lines = 0, segments = 0;
        // By line, in the same order: its segments.
        std::vector<int> line_segments;
        // The weight not followed, in beams, summed over them; and the largest of one beam.
        NotFollowed cut;
        Real largest_cut = 0;
        // Who takes light of lamps at the first events, for a world whose nodes hold lamps (docs/gaze.md 13); empty:
        // not given. They landed in the world of this carrier with these lamps, both of which outlive the frame.
        std::vector<Receivers> receivers;
        const Carrier* landed_in = nullptr;
        const SourceIndex* lamps_there = nullptr;
    };

    // The pixels of the camera are not read: only its place, its axes, its field of view and the
    // ratio of its sides. The beams have equal steps of angle across the view and up it, the lines
    // equal steps inside a beam; a line's weight is its share of the beam's solid angle.
    Measurement measure(World& world, const CarryCamera& camera, const GazeCounts& counts);

}  // namespace bolt::gaze
