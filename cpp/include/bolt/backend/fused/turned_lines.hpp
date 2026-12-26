// The lines that bring the lamps' light by sharp turns, from the lamps (docs/read_halves.md 3c): of which lamps by
// which cells, how many points of a lamp and how many tiles, and what they bring.
#pragma once

#include <map>
#include <string>
#include <vector>

#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/carry/turned/turned_beams.hpp"
#include "bolt/backend/carry/turned/turned_light.hpp"
#include "bolt/backend/carry/turned/turned_pairs.hpp"
#include "bolt/backend/gaze/gaze.hpp"

namespace bolt::fused {

    struct TurnedLampCounts {
        // The points a side of a lamp of two pieces, at least; 0: the lines of the events find that light. And at most
        // the points a side of a piece: so many that the part of it that a point stands for moves the light by no more
        // than `moves` of the width that a quarter of the cell lands with.
        int least = 0, most = 0;
        Real moves = 0;
        // What one line of an event that finds a lamp by a turn may bring, over the light that its place has on the
        // whole: where it is more, a speck, the pair of the lamp and the cell is taken.
        Real speck = 0;
        // And in how many of the picture's pixels, as a share of all, the lines of the events would find the lamp so.
        Real found = 0;
        // The share of a line that the smallest tile stands for;
        // how often a tile is divided at most.
        Real smallest = 0;
        int levels = 0;
        // Whether the light by one lobe with a width (front::Way::ONE_LOBE) is brought too; else the events find it.
        bool lobes = false;
        // With `lobes`, whether that of the sources without extent is; else the events connect their lobes to them.
        bool bare = false;
        // The lines of a pixel's events, over which the light of one is shared, and the pixels.
        int event_lines = 1;
        long pixels = 1;
    };

    // Of a cell in the solve: the area of its surfaces, the irradiance of the sources there, the mean in its largest
    // channel, and how many pixels have their first event on it.
    struct LitCell {
        Real area = 0, irradiance = 0, pixels = 0;
    };

    struct TurnedLamps {
        // Whose light it is; that of every other pair stays with the lines of the events.
        TurnedPairs pairs;
        TurnedBeams beams;
        // What no four corners brought.
        UnfoundDeposits rest;
        // The same light where it landed, for the solve.
        gaze::FromLamps landed;
        // The counts of the lines, as text.
        std::string report;
    };

    // `lamps`: the index of the carrier's. `wanted`: by cell the lines that its demand asks for (gaze::lines_to_turn),
    // which its lamps share by what each sends toward it. `lines`: the target of the draws, and the most events and
    // answers of a path.
    // `places`: the cells in the solve as the picture has them.
    TurnedLamps turned_lamps(const Carrier& carrier, const AssembledScene& scene, const SourceIndex& lamps,
                             const std::map<int, gaze::LinesToTurn>& wanted, const std::map<int, LitCell>& places,
                             const TurnedLampCounts& counts, const TurnedCounts& lines, std::uint64_t stream);

}  // namespace bolt::fused
