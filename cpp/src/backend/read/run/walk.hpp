// One line of the read by whole lines, from where it starts to where it ends (docs/implementation/read.md 7.1): what
// it finds is the light it brings; the lines its camera event sends are put on the run's stack.
#pragma once

#include "bolt/backend/read/reader.hpp"
#include "packet.hpp"

namespace bolt {

    class Reader::Walk {
    public:
        // `bare`: the reader's own light alone (section 7): the counts go to the run's scratch.
        Walk(const Reader& reader, Packet p, Run& r, bool bare);
        Colour run();

    private:
        class Event;

        Real uniform(const Packet& q, std::uint64_t purpose) const {
            return keyed_uniform(r_.stream, r_.sample, q.key, purpose);
        }
        // Through the empty space to the region it enters next; false: the line ends (the empty space's light taken).
        bool enter_next();
        // Whether the weight or the counts of a path end the line here.
        bool cut();
        // The shell's control where a line enters a cell: whether the line ends there.
        bool ends_at_entry();
        // Apply B + Z(F-B)/probability to the unvisited tail only. A declined incoming
        // proxy leaves the actual destination available; never thin the same sample twice.
        bool shell_stop(int cell, int face, Vec2 st_face, Vec3 direction, bool incoming);
        // Factor the estimator outside the physical line. The hard cut, cell
        // answers, and subsequent lookup decisions see the enumerated weight.
        bool selected(Packet& child);
        // Whether the emission met in the cell is light the line's last event already took by a map.
        bool taken_by_map(const Packet& q, int cell_index) const;
        // What a ray-only line found, by the entry it read (a statistic for the short cut).
        void note(const Packet& q, Colour found);
        // A row of the packet's event read from the solved field; what nothing asked for of it goes to `unknown`.
        RowRead read_field(const LookupRow& row, int at, const Answer& a);
        // The share of a source's straight hit in the cell that the line still owns.
        Real hit_share(int cell) const;
        // The line as the cell is asked for it.
        Line asked(const UnifiedCell& c);
        // The out-field of a cell that is read on its faces.
        void read_faces(int cell, const Line& line);
        // The row an answer wrote before it is an event (a medium's in-scatter along the segment the
        // line crossed: formulation 9.5, "the read"): every answer of the look-up read has it read like
        // an event's, a segment that ends, is turned or passes alike.
        void read_segment(const LookupRow& lookup_row, int cell, const Answer& a);
        // The line leaves the cell by a pass; false: it ends there.
        bool cross(int cell, const UnifiedCell& c, const Line& line, const Answer& a);
        // The classical read of an in-entry by the boundary rule; false: the line ends there.
        bool read_by_rule(int cell, const Answer& a);

        const Reader& reader_;
        Packet p_;
        Run& r_;
        const bool bare_;
        // The read by look-up expanded `push` times (7.1): the pixel's weight goes through `push`
        // integrating events exactly, by lines, before the solved values are read by their rows;
        // no face is read by the rule on the way (e = 0).
        const bool pushing_;
        // In the read by look-up no line reads the field in flight (also at push = 0, where a camera event
        // with no row falls back to lines): the solved field holds the sources' own light, which the
        // event took by its connections, so a read in flight would count it twice. Only the classical
        // lines read uses the rule `e`, and it is defined with the sources as rays (the programs refuse
        // it otherwise).
        const Real e_;
        ReadStats& st_;
        const std::size_t n_sources_;
        Colour light_{};
        int view_index_;
        // The face by which the line left its last cell into the empty space, or -1.
        int pass_face_ = -1;
        Vec2 pass_st_{};
    };

}  // namespace bolt
