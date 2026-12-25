// What serves the events of a landed line (docs/read_halves.md 4a): their light, and Ray's continued lines.
#pragma once

#include "walk.hpp"

namespace bolt::front {

    // A landed line on its way to the solution: its runs again, now with the light of their events, and the continued
    // lines.
    class World::Service : public World::Walk {
    public:
        Service(const World& world, const Landing& landing, Record& record, ReadStats& stats, OpenSky* later)
            : Walk(world, record, stats), landing_(landing),
              later_(later != nullptr && world.lamps_.has_broad() ? later : nullptr) {}

        void serve(std::size_t line);

    protected:
        bool event(Packet& p, const Line& line, const Answer& a, std::uint32_t row) override;
        void open_slot(const Packet& p, const Event& e, const GoesOn& g, std::uint64_t key, Real floor) override;
        // What a camera event is given, in the order of its run: the light that comes to it, then its continued lines.
        virtual void light_of(const Landed& at);
        // The sources' light and that through its slots.
        void direct_light(const Landed& at);
        // The light no line finds; whether numbers were drawn for it.
        bool unfound_light(const Landed& at);
        // The event as the lamps take it.
        static Event event_of(const Landed& at) {
            return {at.cell, at.answer, at.point, at.stream, at.sample, at.key, at.group};
        }
        // The response to the lamps' turned light that comes between four corners (WorldInputs::beams).
        void under_beams(const Landed& at);
        // The g x g draws of the field's law at a camera event, each a line to the next event.
        void lattice(const Landed& at);
        // The lattice's line `j` is about to leave.
        virtual void sends(const Landed&, int /*j*/, Packet&) {}
        // Whether the event's row names a state of the scattered light that may be open.
        bool names_open(const Landed& at) const;
        // What there is to read of the scattered light at the event goes to the record; its place there.
        std::size_t keep_scattered(const Landed& at, bool doubt);
        // At an event of a continued line that writes no row: the sources' light, and one line of the field's law,
        // false where none goes on.
        void later_light(const Packet& p, const Event& e);
        bool by_law(Packet& p, const Answer& a);
        // The run `r` of the landing as the run `run_` of the record.
        void take_over(std::size_t r);
        // Whether light of the landing (its place in the record) goes over: not where a line brought it from the sky
        // through a lobe of an event that has asked for the sky itself; one that may still ask is noted with it.
        bool keeps_sky(std::uint32_t light);
        // Whether the light of that place in the landing's record comes from the lamp's side.
        bool from_lamp(std::uint32_t light) const;
        // Whether light no line finds arrives at the patch and where from is kept; the event's response toward it, and
        // whether its places were drawn.
        bool has_arrivals(int i, int patch) const;
        bool arrivals(const Landed& at);
        // Keeps a place for the sky's broad light at the event.
        void leave_sky(const Event& e, Colour weight, bool camera, Part part);

        const Landing& landing_;
        std::vector<TurnedBeams::Light> under_;
        OpenSky* const later_;
        // The events of the line in hand with narrow lobes: which (Landing::events), its place among those whose sky
        // comes later (-1: it does not), and whether it has asked for the sky through them.
        struct Lobes {
            std::uint32_t event = 0;
            std::int64_t later = -1;
            bool asked = false;
        };
        std::vector<Lobes> lobes_;
        // The maps' light at a camera event that is the same for every repetition, or none is kept.
        Lamps::Fixed* fixed_ = nullptr;
    };

}  // namespace bolt::front
