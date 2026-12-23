// The light half of the Flight read (docs/read_halves.md 4b): the answer of one camera line from its record, D, T and
// the scattered light C, and for a line that calibrates C the two estimates of it. The calibration itself goes over all
// lines of a repetition (flight_read.hpp).
#pragma once

#include "bolt/backend/read/front/light.hpp"
#include "bolt/backend/read/front/scattered.hpp"

namespace bolt::front {

    // What the first repetition of a line read of the light at an event that the others meet too (KeptEvent).
    struct KeptLight {
        // Whether the scattered light had an answer; it, and the light no line finds, for the line's weight.
        bool given = false;
        Colour scattered{}, unfound{};
    };

    struct FlightAnswer {
        LineAnswer line;
        // Whether the line calibrates C: C at its event, and the second estimate by its calibrating line.
        bool receives = false;
        Colour field{}, continuation{};
    };

    class FlightLight {
    public:
        // `scattered` must outlive it.
        FlightLight(const Carrier& cells, const LightInputs& inputs, const Scattered& scattered,
                    const ReadOptions& options);

        // `kept`: filled by the first repetition of a line, read by the others that were served again; or null.
        FlightAnswer read(const Record& record, std::size_t line, KeptLight* kept, ReadStats& stats) const;

    private:
        // The scattered light at an event, for the line's weight; false: the record of it has no answer.
        bool scattered_at(const Record& record, const ScatteredRead& read, KeptLight* kept, Colour* light,
                          LineAnswer& out, ReadStats& stats) const;

        const Scattered& scattered_;
        const Light light_;
        // The lines of a lattice.
        Real lattice_ = 1.0;
        std::size_t cells_ = 0;
    };

}  // namespace bolt::front
