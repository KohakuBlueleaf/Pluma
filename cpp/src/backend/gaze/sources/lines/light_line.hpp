// A line of LIGHT from a source without extent (docs/gaze.md 7 and implementation/solve.md 6.5): followed
// through passes, mirrors and glass to its first broad events, and laid there on the cells in the solve.
#pragma once

#include <functional>
#include <optional>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/unfound/unfound_beam.hpp"
#include "bolt/backend/gaze/types.hpp"
#include "bolt/unified/entries.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt::gaze {

    // A cell as a line meets it: its ray part as its asset has bound it; and, of a cell in the solve, the places of its
    // entries (null: it is not in the solve).
    struct MetCell {
        const RayPart* rays = nullptr;
        const EntryLocator* locator = nullptr;
    };
    // Null for a cell of which the world holds no asset: the cell's own ray part answers.
    using MetCellOf = std::function<const MetCell*(int cell)>;

    struct LightStart {
        // The cell the line starts in (-1: the empty space), the face it leaves it by at once (-1: it starts
        // inside), the surface of that cell it starts from (none: free space), and the line in the world.
        int cell = -1, face = -1;
        std::optional<Handle> surface;
        Vec3 point{}, direction{};
        Colour weight{};
        std::uint64_t key = 0;
        // Whether the source has an extent, in place or in direction: a line sent from a point can meet it
        // (docs/gaze.md 11).
        bool extent = false;
        // Whether what the line lays in its source's own cell before it leaves it is kept. (An asset keeps that light
        // of a lamp, Asset::own_incident; the lines of a frame bring what leaves.)
        bool keeps_home = true;
        // Where its light comes from, of a source of whose light the part that no line of a read finds is wanted
        // (LightLine::landings).
        std::optional<ArrivalPlace> place;
    };

    // The start of a line that the source of the cell `number` emits, but for its weight's share and its key.
    LightStart emitted_line(const UnifiedCell& cell, int number, const Line& line);

    // A share of the line's flux on an unknown of a cell in the solve: laid there, or only what a
    // line's end reads of it (CellSource): the light before the response, the in-entry it crossed.
    struct Laid {
        enum class As { LAID, INCIDENT, CROSSED } as = As::LAID;
        int cell = -1;
        Unknown unknown;
        Colour flux{};
        // What a read would find again of it (docs/gaze.md 11).
        History history = DIRECT;
    };

    // An event that light comes to which no line of a read finds, on a cell of the carrier.
    struct Landing {
        // `weight`: the share of the line's flux at its start, a channel each.
        LightAt at;
        Colour power{};
        // What turned it: the cell, and the ray slot of its event that it took; -1: a passage that turned it.
        struct Turn {
            int cell = -1, slot = -1;
        };
        std::vector<Turn> way;
        // No narrow lobe is on the way: another line of the same source can go the same way beside it.
        bool repeats = true;
    };

    struct LightLine {
        std::vector<Laid> laid;
        // The weight that ended at a broad event of a cell not in the solve, that left the scene, that
        // was cut, and that fell on no entry; a weight a surface absorbed is in none of them.
        Colour elsewhere{}, left{}, cut{}, lost{};
        // What a source inside a cell's own region laid there with no light before the response: the row of
        // a line's end cannot read it.
        Colour unread{};
        // What it would have laid in its source's own cell, where that is not kept.
        Colour home{};
        // Whether light was laid after a sharp turn.
        bool laid_after_turn = false;
        // Where light that no line of a read finds came to an event, and the in-entries it crossed: the cell, the
        // entry, the flux.
        std::vector<Landing> landings;
        std::vector<std::pair<Port, Colour>> unfound_entered;
        long segments = 0;
    };

    // The light of a line of a lamp that has come by turns alone to its first event with a width, of the flux `flux`;
    // `at`: the line as the event's cell was asked. What it lays there, on a cell in the solve, as light that a line of
    // a read finds after a turn, and what the broad part of the event makes of it. What the event sends on by lines is
    // not followed, and what the line crossed is not noted.
    LightLine lay_turned(const Carrier& carrier, const MetCellOf& met, const LightAt& at, Colour flux, int line_steps,
                         Real branch_target);

    // A line from `start` sent the ways of some landings of one line, by one walk that parts where they do: where it
    // comes to each landing's cell. None where it goes another way. The cells are asked by `met`, as the line that
    // landed asked them.
    std::vector<std::optional<LightAt>> follow_ways(const Carrier& carrier, const MetCellOf& met,
                                                    const LightStart& start,
                                                    const std::vector<const Landing*>& landings, int line_steps);

    // The light of the line times `weight`: a line that is one of several estimates of the same light.
    void weigh(LightLine* line, Real weight);

    // The weight below which a branch is cut, and that below which it goes on by a draw (`branch_target`), are
    // relative to the weight the line started with.
    LightLine follow_light(const Carrier& carrier, const MetCellOf& met, const LightStart& start, int line_steps,
                           Real branch_target);

}  // namespace bolt::gaze
