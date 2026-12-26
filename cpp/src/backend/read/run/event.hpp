// One event of a line (Reader::Walk): the emission, the row, the sources' light, the ray lines and the field part, each
// a step of its own, taken in this order.
#pragma once

#include <vector>

#include "../angular/split_domain.hpp"
#include "../line_keys.hpp"
#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/read/front/lamps/lamps.hpp"
#include "walk.hpp"

namespace bolt {

    class Reader::Walk::Event {
    public:
        Event(Walk& walk, int cell, const Line& line, const Answer& answer, const LookupRow& row, Real hit_share);
        // Takes the event's light; true: the line goes on from it in the same walk.
        bool take();

    private:
        // ---- the event's own light and its row (event.cpp)
        void only_slots();
        void take_emission();
        // Whether the event's arrival is read from the solved field by its row.
        void choose_read();
        void first_event();
        void read_own_row();
        void record_row();
        // The event as a sample of its surface, for the readers that share what several events see.
        void give_sample();
        void read_segment();
        void take_row();
        void leave_unknown();

        // ---- the sources' light at the event (event_sources.cpp)
        void take_sources();
        void sources_at_camera();
        void sources_at_later();
        // The direct light by connection: a lattice of points a source at a camera
        // event (per unit weight; `skip_mapped`: the sources the light maps take are left
        // out), one point at an event of a reader's line.
        Colour connect_lattice(bool skip_mapped);

        // ---- the ray lines that go on (event_slots.cpp)
        // A row, map or field-law connection accounts for the field response only.
        // Where ray slots go on, their continuous response to a discrete source
        // cannot be drawn by hitting it. Sum it once, before selecting child lines.
        Colour discrete_slots();
        // For m stored nodes the drawn continuation has weight m*w_i.
        // Integrate just its next discrete term as sum_i w_i*D_i instead:
        // keep the same walk weight for cuts and divide this term by m.
        void next_slots(Packet& child, const GoesOn& g);
        // Partition the integrand, not the mass of a stored node. For the slot's
        // continuous density p and a common lower bound b of the source proposal,
        // the line keeps p/(p+b). Connect the complement using the actual PDF.
        void split_surface(Packet& child, const GoesOn& g, Vec3 direction, bool straight);
        Real lamp_share(Real density) const;
        void find_floor(Vec3 x);
        Colour surface_points(const GoesOn& g, Vec3 x, std::uint64_t key);
        // A straight slot inherits the previous direct-light responsibility;
        // any turn starts a new one. Both kinds of continuations must agree.
        Packet slot_child(const GoesOn& g);
        // The event of a ray-only line; true: its heaviest line goes on.
        bool ray_only();
        void send_slots();

        // ---- the field part by lines (event_field.cpp)
        void go_on();
        // A line of the reader that leaves the event.
        Packet reader_line(Vec3 point, Vec3 direction, Colour weight, bool connected) const;
        Packet drawn_line(const LineDraw& d) const;
        void by_angle();
        void by_lattice();
        // The directions left to lines beside the projected field; true: `lines` holds them all.
        bool by_split(int g, SplitDomain& domain, bool& projected, std::vector<Packet>& lines);
        void draw_lattice(int g, bool split, bool rank, const SplitDomain* domain, std::vector<Packet>& lines);
        Colour own_light(int g, const std::vector<Packet>& lines);

        Walk& w_;
        const Reader& reader_;
        Packet& p_;
        Run& r_;
        ReadStats& st_;
        Colour& light_;
        const bool bare_, pushing_;
        const Real e_;
        const std::size_t n_sources_;
        const int cell_;
        const UnifiedCell& unified_;
        const Line& line_;
        const Answer& answer_;
        const LookupRow& row_;
        const Real hit_share_, slot_share_;
        const bool camera_event_;
        // The event's point in the world.
        Vec3 at_{};
        bool reads_here_ = false, lookup_event_ = false, unanswered_ = false, took_maps_ = false;
        RowRead read_;
        // The sources' light and the ray slots' response to it, per unit weight.
        Colour direct_{}, slot_response_{};
        // The lower bound of the surface sources' density at the event (negative: not asked yet).
        Real floor_ = -1;
    };

}  // namespace bolt
