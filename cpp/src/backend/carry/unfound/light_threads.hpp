// Lines of light on their way from a source, each from event to event: what the walk of the light no line of a read
// finds (unfound_walk) and that of the light lamps send by sharp turns (turned_light) have in common.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/backend/carry/unfound/unfound_beam.hpp"
#include "bolt/backend/carry/unfound/unfound_light.hpp"
#include "bolt/unified/entries.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt::carry_detail {

    // A line on its way to its next event.
    struct Thread {
        enum class At { EMPTY, ENTER, INSIDE, LEAVE } at = At::EMPTY;
        Vec3 point{}, direction{};
        // Where it left its source.
        Vec3 start{};
        int cell = -1, face = -1;
        Vec2 st;
        Handle handle;
        // The share of the source's light it still carries, and where that light comes from.
        Colour weight{1.0, 1.0, 1.0};
        ArrivalPlace place;
        std::uint64_t key = 0;
        int events = 0, steps = 0;
        // It went on straight from an event, or through a cell that lets no connection pass the same way.
        bool passed = false;
        // The cell of its first event, such a passage included, and where that was.
        int first = -1;
        Vec3 first_at{};
        // The cell of its first event or of the first passage that turned it, whichever came first.
        int begun = -1;
        // What it met: nothing more, an event, or a passage that turned it; the line it was asked with; whether the
        // event has a width, for a walk that asks.
        enum class Met { NOTHING, EVENT, TURNED } met = Met::NOTHING;
        Line line;
        Answer answer;
        Vec3 at_point{};
        bool broad = false;
        // After a line of a lobe: the radiance that the lobe gives light of unit irradiance across its way, over the
        // line's weight: its density times the cosine of the arrival over that of the way on.
        Real glint = 0;
    };

    // By cell: what finds the entry of a crossing (none for a cell with no region).
    std::vector<std::unique_ptr<EntryLocator>> entry_locators(const Carrier& carrier, const AssembledScene& scene);

    class LightThreads {
    public:
        UnfoundDeposits out;
        UnfoundWork work;

    protected:
        static constexpr std::uint64_t KEY_NEXT = 0x9b1f6c3d2e85a749ULL;

        LightThreads(const Carrier& carrier, const AssembledScene& scene, int max_events, int max_steps,
                     const std::vector<std::unique_ptr<EntryLocator>>& locators)
            : carrier_(carrier), scene_(scene), max_events_(max_events), max_steps_(max_steps), locators_(locators) {}

        const UnifiedCell& cell(int i) const { return carrier_.cell(i); }
        // The line of the sheet at these coordinates, as it leaves its source.
        static Thread leaving(const UnfoundSheet& sheet, Vec2 at, std::uint64_t key);
        // `enters`: the light that crosses the in-entries on the way, which are booked with it; null: not booked.
        void next_event(Thread& t, const Colour* enters);
        // The line after ray slot `slot` of the event `t` met; a lobe is a place of its own. Whether it turned.
        bool after(const Thread& t, int slot, std::uint64_t key, bool lobe, Real factor, Thread* next,
                   const Vec2* numbers = nullptr) const;
        static void turn(Thread& t, Vec3 event, Vec3 start, Vec3 direction);
        // The ray slots of an event that are not lines of its narrow lobes.
        static int branches(const Answer& a) { return a.lines - std::clamp(a.handle.lattice, 0, a.lines); }
        bool is_lobe(const Thread& t, int slot, Vec3 direction) const {
            const RayPart& rays = cell(t.cell).rays;
            return rays.line_kernel && rays.line_kernel(t.answer.handle, slot, Toward{false, direction}).has_value();
        }
        // What the cell lets a connection from p to q, both on its border, take through.
        static Colour passage(const UnifiedCell& c, Vec3 p, Vec3 q);
        // The width at the line's event of the beam between the corners as they went out of the last event they had
        // in common with it: its cell lays the line's light over that much of the surface it met.
        void widen(Thread* line, const std::array<Thread, 4>& corners) const;
        static LightAt met(const Thread& t) {
            return {t.cell, t.line, t.answer, t.at_point, t.direction, t.weight, t.place};
        }
        static std::array<LightAt, 4> met(const std::array<Thread, 4>& t) {
            return {met(t[0]), met(t[1]), met(t[2]), met(t[3])};
        }

        const Carrier& carrier_;
        const AssembledScene& scene_;
        const int max_events_, max_steps_;
        const std::vector<std::unique_ptr<EntryLocator>>& locators_;
    };

}  // namespace bolt::carry_detail
