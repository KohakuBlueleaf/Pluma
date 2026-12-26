// The lines that the states with a surface of their own make.
#pragma once

#include "line_walk.hpp"

namespace bolt::detail::tables {

    // THE STATES' OWN LINES (the two-ended quadrature above). Every state with a surface of its
    // own makes `own_count` points of its support (the fragment the point (j + 1/2) / own_count
    // of the area falls in, at its centroid), `l_d x l_d` directions in each square of the
    // state (a uniform side's state holds all `K x K`; a side of squares' state its own
    // square), the state's exact measure shared over the lines, booked as any other segment
    // with its gaps' weights. A direction below the plane of the fragment the line starts on
    // is a direction the surface does not hold: its share of the measure is the SINK's, so that
    // the lines of a state sum to its measure. A surface lying in a face keeps the entries'
    // lines (it leaves at once through its face). The states no entry line reached are counted.
    class StateLines {
    public:
        StateLines(const TabledCell& cell, const Elements& elements, const Content& content, const Places& places,
                   const LineWalk& walk)
            : cell_(cell), elements_(elements), content_(content), places_(places), walk_(walk) {}

        // Follows the lines of the leaving state that is the reverse of the arriving state `a`.
        void follow(long a, Collector& c) const;

    private:
        const TabledCell& cell_;
        const Elements& elements_;
        const Content& content_;
        const Places& places_;
        const LineWalk& walk_;
    };

}  // namespace bolt::detail::tables
