// What a read does at the events it serves, step by step, for whoever holds another realisation of the read against it
// (docs/implementation/cell_files.md). It listens and changes nothing.
#pragma once

#include <cstdint>
#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/unified/ray_part.hpp"

namespace bolt::front {

    // A line that an event, or a sharp branch of one of its lines, sent: from where it leaves to its first event.
    struct HeardLine {
        enum class End : std::uint8_t { NOTHING, EVENT, EMISSION, WORLD };
        // The event it serves (of Landing::events), its run and that it branched from (of the record), Run::marks.
        std::uint32_t event = 0;
        int run = -1, from = -1;
        std::uint8_t marks = 0;
        // From where, in the world, and the event it leaves.
        int cell = -1;
        Handle handle;
        Vec3 origin{}, direction{};
        Colour weight{};
        Real divisor = 1;
        // What it came to: the cell, the piece's key, its side, the point (world); how many weights the row there has.
        End end = End::NOTHING;
        int end_cell = -1, side = 0;
        std::uint64_t key = 0;
        Vec3 point{};
        int row = 0;
    };

    // A connection of an event to a point of a lamp.
    struct HeardDraw {
        enum class Kind : std::uint8_t { NEAR, IN_PART, MIRROR };
        std::uint32_t event = 0;
        Kind kind = Kind::IN_PART;
        // The lamp's cell, or the place of the image among the group's; the numbers its point is made of; the
        // probability it was drawn with.
        int lamp = -1;
        Vec2 point;
        Real probability = 1;
        // The light it brings, over nothing; whether something stood in the way.
        Colour light{};
        bool blocked = false;
    };

    // The lamps' light at an event: of those seen whole, of all, and how the draws came about.
    struct HeardLamps {
        std::uint32_t event = 0;
        Colour whole{}, all{};
        Real irradiance = 0;
        int draws = 0, near = 0;
        Real bound = 0, seen = 0;
    };

    // A direction toward the sky that an event took, and the light it brings, over nothing.
    struct HeardSky {
        // By a square of the group's or a place where light was found; along the event's own law; of what is seen
        // whole the rest beside its closed form; by the sky's own law; through a narrow lobe.
        enum class Kind : std::uint8_t { SQUARE, OWN_LAW, REST, SKY_LAW, LOBE };
        std::uint32_t event = 0;
        Kind kind = Kind::SQUARE;
        // In the world; how often draws come to it, a solid angle.
        Vec3 direction{};
        Real expected = 0;
        Colour light{};
        // Whether a line went there, and whether something stood in its way.
        bool asked = false, blocked = false;
    };

    // The sky's light at an event of a group that knows it by squares: in closed form, and all of it; the draws of
    // each kind.
    struct HeardSquares {
        std::uint32_t event = 0;
        Colour closed{}, all{};
        int open = 0, rest = 0, own = 0;
    };

    struct Heard {
        std::uint32_t event = 0;  // the one in hand
        std::vector<HeardLine> lines;
        std::vector<HeardDraw> draws;
        std::vector<HeardLamps> lamps;
        std::vector<HeardSky> sky;
        std::vector<HeardSquares> squares;
        // When the record is read: the scattered light by its place in Record::scattered.
        std::vector<Colour> scattered;
    };

}  // namespace bolt::front
