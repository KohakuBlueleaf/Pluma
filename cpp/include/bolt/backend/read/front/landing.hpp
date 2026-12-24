// Where the camera's lines land (docs/read_halves.md 4a): the runs of each up to its camera events, and at each event a
// record of all that is needed to serve it later, its direct light and its continued lines, without the walk again.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "bolt/backend/read/front/record.hpp"
#include "bolt/backend/read/sky_certificate.hpp"
#include "bolt/unified/ray_part.hpp"

namespace bolt::front {

    struct LampGroup;

    // A narrow lobe of an event whose line keeps a share of the lamps it hits: the rest of their light is still to be
    // connected through it (Lamps::slot_light). `key`: of the line that went on by it.
    struct OpenSlot {
        int index = -1;
        Real factor = 1.0;
        std::uint64_t key = 0;
    };

    // A camera event. A run of a camera line ends at the first it comes to.
    struct Landed {
        // The run that ended here, in Landing::path.
        std::int32_t run = -1;
        // The cell, its answer with the handle, the world point, and the line's weight, key and numbers there.
        int cell = -1;
        Answer answer;
        Vec3 point{};
        Colour weight{};
        std::uint64_t stream = 0, sample = 0, key = 0;
        // What a continued line has from its path: the events and answers so far, its share of the camera line, the
        // gain of the branches drawn on its way, and whether a lobe's lattice has gone on whole.
        int events = 0, steps = 0;
        Real share = 1.0, branch_gain = 1.0;
        bool lattice_spent = false;
        // What is proven of the sky for it, where something is.
        SkyEvent sky{};
        // Its open slots (Landing::slots), and the least density with which a lamp proposes a point toward it, for
        // them.
        std::uint32_t first_slot = 0;
        std::int32_t slot_count = 0;
        Real floor = -1.0;
        // The event's own row (weights of Landing::path): kept where light may arrive that no line can find, and for
        // Flight.
        std::uint32_t first_weight = 0;
        std::int32_t weight_count = 0;
        // Flight: what there is to read of the scattered light (Record::scattered of Landing::path), -1: the event goes
        // by the Ray rule; and whether nothing stands before it in its line, whose weight and share are whole.
        std::int32_t scattered = -1;
        bool clean = false;
        // What its neighbours know of the lamps with it, or null.
        const LampGroup* group = nullptr;
    };

    // A row that a cell wrote for a line on its way or at its event: what the line's value depends on there.
    struct Question {
        int cell = -1;
        // Weights of Landing::path, per unit weight of the run's share of the camera line.
        std::uint32_t first = 0;
        std::int32_t count = 0;
        // That share, and the largest channel of the line's weight.
        Real share = 1.0, weight = 0.0;
    };

    // The landings of some lines. `path` holds their runs up to the events, and what they met on the way.
    struct Landing {
        Record path;
        std::vector<Landed> events;  // in the order of their runs
        std::vector<OpenSlot> slots;
        // With WorldInputs::asks: every row written, in the order of the walk.
        std::vector<Question> questions;
        // By line of `path`: its first event and its first question. Its own end where those of the next begin.
        std::vector<std::uint32_t> first_event, first_question;

        std::size_t events_end(std::size_t line) const {
            return line + 1 < first_event.size() ? first_event[line + 1] : events.size();
        }
        std::size_t first_question_after(std::size_t line) const {
            return line + 1 < first_question.size() ? first_question[line + 1] : questions.size();
        }
        // Forgets the lines and keeps the storage.
        void clear();
        std::size_t bytes() const;
    };

}  // namespace bolt::front
