// The arrivals of lines at the surfaces, and what the material's law answers to each.
#pragma once

#include "../law/formula_law.hpp"
#include "cell_tables.hpp"
#include "collector.hpp"

namespace bolt::detail::tables {

    // A receiver that keeps nothing.
    struct Discard : Receiver {
        void add(const Unknown&, Colour) override {}
    };

    // An arrival of the weight `w` at the arriving state `state` of `patch` (side `side` of `piece`) at `point`,
    // travelling along `travel`, the other end of its segment at `other`, on the surface of `start_piece` (-1: on
    // none). `entering`: the line that enters through a face (or null); `known`: the event, where it is known;
    // `from_entry`: the light comes from an in-entry.
    struct Arrival {
        int state, patch, piece, side;
        Vec3 point, travel, other;
        Real w;
        const Line* entering;
        const Answer* known;
        bool from_entry;
        int start_piece;
    };

    class Arrivals {
    public:
        explicit Arrivals(const TabledCell& cell) : cell_(cell) {}

        // The triangle kind's event at `piece`, met by the line of the gap that ends at `point`, along `travel`,
        // from `from`, the gap's TRUE START on the surface of `start_piece` (-1: on none): the kind makes it from
        // the crossing the walk found (EventAtFn; the attenuation of a body counts the whole gap). False where the
        // piece is not there (a hole of a partly covered surface). A kind that has no such answer is asked with a
        // line: the entering one given (a line that enters through a face), else one from the middle of the gap.
        bool event_at(Collector& c, int piece, Vec3 point, Vec3 from, Vec3 travel, const Line* entering,
                      int start_piece, Answer* out) const;

        // Books the arrival and the lines of the law's response to it.
        void add(Collector& c, const Arrival& arrival) const;

    private:
        // Of a response's weights, what was represented on a state and what no state holds (the line's direction falls
        // in no square of its patch).
        struct Placed {
            Colour represented{}, unrepresented{};
        };
        Placed place(Collector& c, const Arrival& arrival, const Response& r) const;
        // THE THREE ACCOUNTS (formula_law.hpp): the lattice's excess and shortfall against the
        // budgets (a diagnostic, not light), the material's quadrature LOSS (the budget no
        // draw could carry, and what the lines placed on no state), and the passivity of the
        // arrival's response: branches + budgets at most 1 per channel, and represented + loss
        // = branches + budgets (the rest of 1 is absorbed). Where every lobe has a budget.
        void account(Collector& c, const Arrival& arrival, const Answer& ans, const Response& r,
                     const Placed& placed) const;
        // The first fault of a response that is drawn again with another shift of the lattice.
        void test_shift(Collector& c, const Arrival& arrival, const Answer& ans, const Response& r) const;

        const TabledCell& cell_;
    };

}  // namespace bolt::detail::tables
