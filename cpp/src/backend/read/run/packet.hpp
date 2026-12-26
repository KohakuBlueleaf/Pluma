// What the read by whole lines carries (Reader::run): one line on its way, the state of the sample in hand, and the
// row of an event as its cell wrote it.
#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "../angular/conditional.hpp"
#include "../direction_view.hpp"
#include "../spatial/transport.hpp"
#include "bolt/backend/read/reader.hpp"

namespace bolt {

    struct Reader::Packet {
        // EMPTY: travelling through the empty space from `point` (`cell` is the one it
        // has just left, or -1); ENTER: entering `cell` through `face` at `st`; INSIDE:
        // starting inside `cell`; LEAVE: leaving the event `handle` of `cell`.
        enum class At { EMPTY, ENTER, INSIDE, LEAVE } at = At::EMPTY;
        Vec3 point{}, direction{};
        int cell = -1;
        int face = -1;
        Vec2 st;
        Handle handle;
        Colour weight{1.0, 1.0, 1.0};
        // The line's last event took the direct light by connection and nothing has
        // turned it since (the classical rule's flag).
        bool connected = false;
        int events = 0, steps = 0;
        std::uint64_t key = 0;
        // The share of the pixel this line's whole subtree stands for (1 over the
        // lattice's lines for a line of a lattice).
        Real share = 1.0;
        angular::Conditional* conditional = nullptr;
        Real branch_gain = 1.0;
        // A line of a lattice (and of the draws that continue it): it may read.
        bool reader = false;
        // The weight the reader's event received, and the reader's own light per unit
        // weight there (section 7: the thing the bias is a fraction of).
        Colour origin_weight{1.0, 1.0, 1.0};
        Colour lref{};
        // The path length since the last event (the last segment of the rule).
        Real since = 0.0;
        // The line has read the field and goes on as a ray-only line (7.1): through passes
        // and the ray lines of its events, counting the emission of a source it meets by
        // the classical rule, taking nothing from a field law. `tail_entry` is the global
        // in-entry it read (for the statistics of what the ray-only line found).
        bool ray_only = false;
        // The chain already follows a line of a lobe's lattice: at its later events one line of a
        // lattice goes on, not all (Handle::lattice).
        bool lattice_spent = false;
        bool shell_pending = false;
        // A sampled lattice continues one child, but all its nodes contribute
        // the next event's discrete response. No sibling continues past it.
        bool slots_only = false;
        Real slot_share = 1;
        // How many times this chain's weight has been pushed through an integrating event (a
        // draw of an event's field law): the expansion of the read (ReadOptions::push). An event
        // that only turns a line (a branch, a narrow lobe's line) does not count.
        int pushes = 0;
        // The event this line left took its direct light by the maps: the emission of a source
        // that has a map, met by this line, is that same light and is not counted again.
        bool mapped_taken = false;
        // Fraction of a certified emitter's straight hit still owned by this line.
        Real hit_share = 1;
        // By place (front::Lamps::SlotShare): the density of the line's direction and where it left; negative: none.
        Real hit_density = -1;
        Vec3 hit_from{};
        int tail_entry = -1;
        // The camera's pencil said that nothing is met (EMPTY): the line leaves every region
        // and is the empty space's, with no walk.
        bool leaves = false;
        int direction_sample = -1;
    };

    // The state of the sample in hand.
    struct Reader::Run {
        SpatialSample* receiver = nullptr;
        bool probe = false;
        std::uint64_t stream = 0, sample = 0;
        ReadStats* stats = nullptr;
        ReadStats scratch;
        std::vector<Packet> stack;
        DirectionView view;
        // The read by look-up: a camera event whose answer has a row is read by it; the
        // tally of what the look-ups predict of their own error.
        bool lookup = false;
        // What the stage proved for the event this line first meets (7.3), used where the read reaches the
        // very same event.
        const SkyEvent* sky = nullptr;
        // The walk to the camera's first event (7.3): the run ends there and notes the event in `walk`.
        struct FirstEvent {
            bool found = false;
            int cell = -1;
            Vec3 point{}, normal{};
            std::uint64_t key = 0;
            std::uint64_t* entered = nullptr;
        };
        FirstEvent* walk = nullptr;
        std::optional<std::uint64_t> entry_hint;
        LookupTally* tally = nullptr;
    };

    // The receiver of the read by look-up: the row of an event as it was written (the unknown
    // and the weight), read after the answer.
    class Reader::LookupRow : public Receiver {
    public:
        struct Item {
            Unknown unknown;
            Colour weight;
        };
        void add(const Unknown& unknown, Colour weight) override { items.push_back({unknown, weight}); }
        std::vector<Item> items;
    };

}  // namespace bolt
