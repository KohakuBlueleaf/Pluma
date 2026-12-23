// What the asked entries of one cell pass on to the unknowns of another (docs/gaze.md 6), kept by the
// pair of cells (private to backend/gaze).
#pragma once

#include <vector>

#include "bolt/backend/gaze/transposed.hpp"

namespace bolt::gaze {

    struct DemandLinks {
        // w_y[to] += weight w_x[from], weight = mu / nu.
        struct Seen {
            int from = -1, to = -1;
            Real weight = 0;
        };
        // An unknown of the row at a line's end: `set` -1 an in-entry, else the private set.
        struct Read {
            int from = -1, set = -1, to = -1;
            Colour weight{};
        };
        // `field`: the entries that take the field's way, whose demand comes to w_z too.
        std::vector<Seen> seen, field;
        std::vector<Read> read;

        long count() const { return static_cast<long>(seen.size() + field.size() + read.size()); }
        // Adds what the demand `from` on the in-entries passes on.
        void pass(const std::vector<Colour>& from, CellDemand* to) const;
        // The same, and returned what of T it brings (docs/gaze.md 6): each demand times the measure there.
        Colour pass(const std::vector<Colour>& from, const CellDemand& measure, CellDemand* to) const;
    };

}  // namespace bolt::gaze
