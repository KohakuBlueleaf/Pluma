// What the front half of the Ray read hands from the world to the light (docs/read_halves.md 4): for each camera
// line its runs, and for each run, in the order of the sum (R), the light the world gave and the places where the
// solution is read. No handle, key or line of the world is kept.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/unified/field_part.hpp"
#include "bolt/unified/ray_part.hpp"

namespace bolt::front {

    // A weight on an unknown of a cell: an item of a row, as the cell wrote it.
    struct Weight {
        // The set: its kind in the lowest bits, its index above them.
        std::int32_t set = 0;
        std::int32_t index = 0;
        Colour weight{};

        static Weight of(const Unknown& u, Colour w) {
            return {static_cast<std::int32_t>(u.set.index) * SET_KINDS + static_cast<std::int32_t>(u.set.kind), u.index,
                    w};
        }
        Unknown unknown() const { return {{static_cast<SetKind>(set % SET_KINDS), set / SET_KINDS}, index}; }

    private:
        static constexpr std::int32_t SET_KINDS = 4;
    };

    // The part of the picture a light belongs to beside its whole (LookupTally): the emission met at a camera
    // event, the sources' direct light at one, or none.
    enum class Part : std::uint8_t { NONE, VALUE, CARRIED };

    // A row to be read: `count` weights from `first` on, of `cell`.
    struct Row {
        enum class Kind : std::uint8_t {
            // The light a medium scatters into a segment crossed; the event a continued line ends at.
            SEGMENT,
            EVENT,
            // A camera event, whose arrival the continued lines replace: of its row only the light they cannot find is
            // read (ReadInputs::unfound).
            UNFOUND,
            // The same light on a side that keeps where it comes from: the response toward each of its places, the
            // weights' index the place (Unfound::strength).
            ARRIVALS
        };
        int cell = -1;
        std::uint32_t first = 0;
        std::int32_t count = 0;
        Kind kind = Kind::SEGMENT;
        // The event's place in the cell, which an in-entry is read from.
        Vec3 point{};
    };

    // The light that leaves `cell` by a place of a face, along `out` (the cell's frame): a cell that has no ray part.
    struct Face {
        int cell = -1, face = -1;
        Vec2 st;
        Vec3 out{};
        Colour weight{};
    };

    // Where a continued line crosses its first face: the entry whose solved light may stand for the rest of its path
    // (the control), -1 where no entry holds the crossing; `draw` the keyed number that decides.
    struct Crossing {
        int cell = -1, entry = -1;
        // The light that arrives in the cell the line leaves, or the light that leaves the cell it comes to.
        bool incoming = false;
        Colour weight{};
        Real draw = 0.0;
    };

    // What Flight reads of the scattered light at an event of a camera line (docs/read_halves.md 4b).
    struct ScatteredRead {
        int cell = -1;
        // The question the cell put for a side of squares (Scattered::Question), its law `term_count` terms from
        // `first_term` on; chart -1: it put none.
        int chart = -1;
        Vec3 point{}, away{};
        Colour carried{};
        std::uint32_t first_term = 0;
        std::int32_t term_count = 0;
        // The event's row, `count` weights from `first` on, at `at` in the cell; whether its side is held by squares.
        std::uint32_t first = 0;
        std::int32_t count = 0;
        Vec3 at{};
        bool squares = false;
        // Whether it is the line's first event; whether its lines keep what the Ray rule needs; whether the first
        // repetition of the line has read it already (KeptLight), and with it the light no line finds.
        bool first_event = false, in_doubt = false, again = false, unfound_again = false;
        // The line's weight there.
        Colour weight{};
    };

    // Where a camera line calibrates the scattered light, cell -1: it does not. `open`: its calibrating line met light
    // that the scattered light holds and nothing gives it.
    struct FlightReceiver {
        int cell = -1, chart = -1;
        // In the cell and in the world.
        Vec3 local{}, position{}, normal{};
        bool open = false;
    };

    // One term of a run: a kind and its place in the list of that kind.
    struct Step {
        enum class Kind : std::uint8_t { LIGHT, ROW, FACE, CROSSING, UNKNOWN, SCATTERED };
        Kind kind = Kind::LIGHT;
        Part part = Part::NONE;
        std::uint32_t at = 0;
    };

    // A path followed until it ends or its light is read. Its share of the camera line is that of the run it came
    // from over `divisor` (1 for the camera's own).
    struct Run {
        std::int32_t from = -1;
        Real divisor = 1.0;
        std::uint32_t first_step = 0;
        // The first run after this one that did not branch from it.
        std::int32_t after = 0;
        // What it is to Flight, bits that go on to its branches. CONTINUED: a line of the lattice of a camera event;
        // OBSERVING: the one that calibrates the scattered light, whose rows are the second estimate of it; BEYOND:
        // past a broad event, where only a line of the Ray rule goes. TURNED, IN_DOUBT: it collects what was turned,
        // and keeps its rows all the same (to the first half alone).
        static constexpr std::uint8_t CONTINUED = 1, OBSERVING = 2, BEYOND = 4, TURNED = 8, IN_DOUBT = 16;
        std::uint8_t marks = 0;
    };

    struct AskedLine {
        std::int32_t first_run = 0;
        // The cell it meets first (-1: none).
        std::int32_t cell = -1;
        std::int32_t repetition = 0;
        // A number was drawn for it: a repetition is another answer. The camera's map had no first meeting for it.
        bool random = false, walked = false;
    };

    // The record of some lines. The runs of line i end where those of line i + 1 begin, a run's steps likewise.
    struct Record {
        std::vector<AskedLine> lines;
        std::vector<Run> runs;
        std::vector<Step> steps;
        // By kind of step: the light, the rows and their weights, the faces, the crossings, and the weights the light
        // of a cell the solution does not hold was asked for with.
        std::vector<Colour> light;
        std::vector<Row> rows;
        std::vector<Weight> weights;
        std::vector<Face> faces;
        std::vector<Crossing> crossings;
        std::vector<Colour> unknown;
        // Flight's: the scattered light to be read, with the terms of the laws, and by line its receiver.
        std::vector<ScatteredRead> scattered;
        std::vector<WideTerm> terms;
        std::vector<FlightReceiver> receivers;

        std::int32_t runs_end(std::size_t line) const {
            return line + 1 < lines.size() ? lines[line + 1].first_run : static_cast<std::int32_t>(runs.size());
        }
        std::uint32_t steps_end(std::size_t run) const {
            return run + 1 < runs.size() ? runs[run + 1].first_step : static_cast<std::uint32_t>(steps.size());
        }
        // Marks in `named`, by cell, those whose light is read by the record.
        void name_cells(std::vector<char>* named) const;
        // Forgets the lines and keeps the storage.
        void clear();
        std::size_t bytes() const;
    };

}  // namespace bolt::front
