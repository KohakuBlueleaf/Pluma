// The names shared by the files of the gaze (docs/gaze.md): entries of a cell in the cell's own
// numbering, what an asked entry depends on, and the counts a program gives.
#pragma once

#include <compare>
#include <cstdint>
#include <utility>
#include <vector>

#include "bolt/backend/read/front/way.hpp"
#include "bolt/core/colour.hpp"
#include "bolt/core/vec.hpp"
#include "bolt/unified/field_part.hpp"

namespace bolt::gaze {

    // A face of a cell, and an entry of it (the cell's own numbering, CellEntries; the side is
    // said by whoever holds it).
    struct Face {
        int cell = -1, face = -1;
        auto operator<=>(const Face&) const = default;
    };
    struct Port {
        int cell = -1, entry = -1;
        auto operator<=>(const Port&) const = default;
    };

    // What an in-entry sees first (docs/gaze.md 4): the out-entry and the measure mu of the
    // in-entry's lines that come from it.
    struct Seen {
        Port out;
        Real measure = 0;
    };

    // What a read that measures a part of the light again finds of it (docs/gaze.md 11): by a connection to its source,
    // by a line that some event turned, or not at all; the last had a broad event, or is unfound
    // (carry/unfound/unfound.hpp), of which the solve's own unknowns hold nothing: SOLVED is the count of the classes
    // they hold.
    enum History { DIRECT, TURNED, SCATTERED, UNFOUND, HISTORIES, SOLVED = UNFOUND };

    // The sky in a look: a direction of the entry's square, in the world, and the measure of its
    // lines that meet no region.
    struct SkySeen {
        Vec3 direction{};
        Real measure = 0;
    };

    // The end of a line of section 5: the cell whose broad surface it met and the event's row on
    // that cell's unknowns (IN and PRIVATE only), as weights that give a flux on the asking entry.
    // `laid`: the same for the light that sources laid on private unknowns before the response
    // (CellSource::incident), which the event reads and which no unknown holds.
    struct LineEnd {
        int cell = -1;
        std::vector<std::pair<Unknown, Colour>> row, laid;
        // Whether the line was turned on its way before it entered the cell of this end, not only passed.
        bool turned = false;
    };

    // How an asked entry takes the light that comes through the cells it sees (section 5).
    enum class Through { NONE, LINES, FIELD };

    // The emission of a source cell that lines met, as a flux on the asking entry, by free passage only
    // or after a turn.
    struct EmissionMet {
        int cell = -1;
        bool turned = false;
        Colour flux{};
        // Whether the source's own cell turned it before it left (only a lamp by its own lines may have that).
        bool turned_at_home = false;
        // Which way the line had come since it left the asking entry (read/front/way.hpp), the flat mirrors that a cell
        // names told apart, and the cell of the last event it left or of the last passage that turned it.
        front::Way way = front::Way::STRAIGHT;
        int turned_by = -1;
    };

    // The right-hand side of (LOOK) for one asked in-entry, or for a group of them (section 13), whose first `in` is.
    // The emission of a cell seen is not in it: that is the sources' (section 7), who also decide which of `emitted`
    // counts. `sky_by_lines`: what the lines found of the sky.
    struct Relation {
        Port in;
        std::vector<Seen> seen;
        std::vector<SkySeen> sky;
        Real lost = 0;
        Real through = 0;  // P_i = sum_j mu_ij phi_j
        Through by = Through::NONE;
        std::vector<LineEnd> ends;
        std::vector<EmissionMet> emitted;
        // All that the lines found of the sky, and of it what came straight and what was turned on its way.
        Colour sky_by_lines{}, sky_straight{}, sky_turned{};
        int tried = 0, went_on = 0;  // the lines of section 5
    };

    // What stands of a cell's unknowns where blocks of them are one (section 13): the nodes of the trees over its
    // pieces, as in-entries and as out-entries, and over the places of each private set, ascending.
    struct CellCut {
        std::vector<int> in, out;
        std::vector<std::vector<int>> sets;
        bool operator==(const CellCut&) const = default;
    };

    // The counts and the two prices a program gives; none has a default elsewhere.
    struct GazeCounts {
        // The price of asking a face, in beams, where it starts (section 4), and what may be held in the end
        // as a share of B (section 6): the price is halved until it is.
        Real price = 0;
        Real held_most = 0;
        // The demand one line stands for (section 5).
        Real line_price = 0;
        // What is told apart (section 13), in a world with a tree: the place that sees directly and the angle of its
        // pixel, at which a node or a block of squares is one. 0: everything is told apart.
        Vec3 eye{};
        Real pixel = 0;
        // The most lines tried for an entry before it is said to have none that goes on.
        int max_tries = 0;
        // The width of a beam of the instrument in degrees, and the lines a side of a beam.
        Real beam_degrees = 0;
        int beam_side = 0;
        // The directions a side of an entry's square in a look.
        int look_side = 0;
        // The points a side of a grid cell of the face that look along each direction.
        int look_points = 0;
        // The demand on the faces for which there is one line to the lamps and one connection to the sky; and the share
        // of a face's hemisphere (by solid angle) that a lamp must span to be taken from the look (section 7).
        Real source_price = 0;
        Real lamp_share = 0;
        // The most answers of a line and of each of its branches (between two perfect mirrors no weight
        // cut ends it); the weight cut there is booked.
        int line_steps = 0;
        // A sharp branch below this share of the weight its line started with goes on with a probability
        // in proportion to it (carry/goes_on.hpp).
        Real branch_target = 0;
        // The waves in a row that ask nothing new and let no cell join after which the sources begin (section 7).
        int still_waves = 0;
        // The most waves of demand, and of light.
        int max_waves = 0;
        // Whether the light of lamps that the lines of the entries met after a turn is left for add_turned, which knows
        // for which lamps that light comes from their own side (section 7).
        bool turned_later = false;
        // Whether the light is kept apart by its history (section 11).
        bool history = false;
        // The light that no line of a read finds is given apart (gaze::unfound_light): how finely the places it comes
        // from are kept apart, in cells of direction a side of a cube's face; 0: it is not wanted.
        int unfound_directions = 0;
        // Whether the region keeps what its last waves began with (Region::from), for a comparison.
        bool keep_waves = false;
        // The key of every keyed number of the frame.
        std::uint64_t stream = 0;
    };

}  // namespace bolt::gaze
