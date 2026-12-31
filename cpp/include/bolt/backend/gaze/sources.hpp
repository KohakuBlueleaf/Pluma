// The cells choose the sources (docs/gaze.md 7): the right-hand side b on the cells in the solve.
#pragma once

#include <array>

#include "bolt/backend/carry/turned/turned_pairs.hpp"
#include "bolt/backend/carry/unfound/unfound_beam.hpp"
#include "bolt/backend/gaze/demand.hpp"

namespace bolt::gaze {

    // All light of sources on the unknowns of the cells in the solve, by the cell's own numbering: `in`
    // what arrives on in-entries (looks, connections, the sky, the lines of section 5); `out` and `sets`
    // what the lines of sources without extent laid after the response.
    // What an event READS of a source without extent is not what the source LAYS: the first is light
    // before the response, the second after it. A line's end (section 5) reads it from `incident`, by
    // private unknown, in a cell whose rows name it (LineEnd::laid), and from `met`, by in-entry, the
    // flux of the sources' lines that crossed it, in every other cell; never from both.
    struct CellSource {
        std::vector<Colour> in, out, met;
        // Of `in` what the cell lets through to those that take that in the field: all but the straight light of lamps,
        // which connections bring past the cell. Empty: all of it.
        std::vector<Colour> onward;
        std::vector<std::vector<Colour>> sets, incident;
    };

    // Where the power of the lines of the sources without extent went (`emitted`: of those aimed at what the
    // cells in the solve span).
    struct NarrowLedger {
        Colour emitted{}, laid{};
        // Weight that ended at a broad event of a cell not in the solve, left the scene, was cut (by
        // weight, by the count of answers, by a cell's budget), or fell on no entry.
        Colour elsewhere{}, left{}, cut{}, lost{};
        // Laid in the cell whose region the source stands in, and not readable by the row of a line's end.
        Colour unread{};
        // Of lamps by their own lines: what met a broad surface of the lamp's cell first. The cell's asset holds it.
        Colour home{};
    };

    // Light of a line of a source without extent, that no line of a read finds, where it came to an event (docs/gaze.md
    // 8): a lone line, or a beam between four that went the same way beside it from the corners of what the line stands
    // for.
    struct UnfoundLanding {
        std::array<LightAt, 4> at;
        int lines = 1;
        Colour power{};
    };

    // Of the lines to the lamps (docs/gaze.md 7, COVER): what one may stand for; the worth of all lamps met at the
    // pieces, of it that in branches with one line, and of that what stands for lamps the line did not go to.
    struct LampLedger {
        Real line_worth = 0, worth = 0, shared = 0, without = 0;
        // The lines, those to lamps near their piece, and the boxes tested.
        long lines = 0, near_lines = 0, tested = 0;
        // Adds the sums of another; `line_worth` stays.
        void add(const LampLedger& l) {
            worth += l.worth;
            shared += l.shared;
            without += l.without;
            lines += l.lines;
            near_lines += l.near_lines;
            tested += l.tested;
        }
    };

    struct Sources {
        std::map<int, CellSource> laid;
        // With GazeCounts::history, of `laid` all but `out`, by what a read finds again of it (docs/gaze.md 11). `sets`
        // is after the response, by the history of the light that met it.
        std::array<std::map<int, CellSource>, HISTORIES> apart;
        std::set<int> taken;  // the source cells that gave light
        // With GazeCounts::unfound_directions: where such light landed in the cells a camera line has an event in, and
        // what of it crossed their in-entries.
        std::vector<UnfoundLanding> unfound;
        std::vector<std::pair<Port, Colour>> unfound_entered;
        // `divided`: of the lines of sources without extent, those whose tile was divided for further ones.
        long connections = 0, lines = 0, divided = 0, segments = 0;
        NarrowLedger narrow;
        LampLedger lamps;
        // The lamps the region has met, which are all that the lines to the lamps know of; and how many of them only
        // after the sources had begun.
        std::set<int> met;
        long met_late = 0;
        // The lamps found whose light no entry holds: their own lines bring it.
        std::set<int> by_lines;
        // The looks of the pieces that were not asked at their near lamps.
        LookCounts looks;
    };

    Sources find_sources(World& world, const Region& region, const GazeCounts& counts);

    // The light of lamps by the ways of read/front/way.hpp that comes from their own side
    // (carry/turned/turned_light.hpp), as their lines brought it: where one came to its first event with a width, and
    // the in-entries it crossed on its way there after its last turn.
    struct FromLamps {
        struct Landing {
            int lamp = -1;
            LightAt at;
            Colour flux{};
        };
        struct Crossing {
            int lamp = -1;
            Port in;
            Colour flux{};
        };
        std::vector<Landing> landings;
        std::vector<Crossing> crossings;
    };
    // The lamps' light after turns, of sources that left it out (GazeCounts::turned_later): of the `pairs` that light,
    // but for a lamp whose own lines have brought all of its light already; and of every other pair what the lines of
    // the asked entries met. `mirror_images`: a flat mirror that its cell names is told from the other sharp turns, and
    // no pair speaks of it.
    void add_turned(World& world, const Region& region, const GazeCounts& counts, const TurnedPairs& pairs,
                    bool mirror_images, const FromLamps& light, Sources* sources);

    // Its two parts: what comes to the in-entries (looks, connections, the sky), piece by piece, and after it what
    // the lines of sources without extent bring, which are aimed at all of the region.
    // `so_far`: of the region this one is a part of, for the lamps it has met and for what a line to a lamp may stand
    // for; null: what counts.source_price makes that in this region.
    Sources entry_sources(World& world, const Region& region, const GazeCounts& counts, const Sources* so_far);
    // Lays on what is laid the light of lamps that `sources` did not know of, and counts them as met.
    void add_late(World& world, const Region& region, const GazeCounts& counts, const std::set<int>& late,
                  Sources* sources);
    void add_lines(World& world, const Region& region, const GazeCounts& counts, Sources* sources);

}  // namespace bolt::gaze
