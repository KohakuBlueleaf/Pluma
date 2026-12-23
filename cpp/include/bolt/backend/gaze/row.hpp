// The row of an event on the unknowns of its cell (docs/gaze.md 3, 5): what a cell wrote for a
// line that carries RADIANCE, on its IN and PRIVATE unknowns only.
#pragma once

#include <utility>
#include <vector>

#include "bolt/backend/gaze/world.hpp"
#include "bolt/unified/unified_cell.hpp"

namespace bolt::gaze {

    using RowItems = std::vector<std::pair<Unknown, Colour>>;

    // The receiver that keeps the items of a row as the cell wrote them.
    class RowReceiver : public Receiver {
    public:
        void add(const Unknown& unknown, Colour weight) override { items.push_back({unknown, weight}); }
        void add_incident(const Unknown& unknown, Colour weight) override { laid.push_back({unknown, weight}); }
        // `laid`: the weights on what lines laid on private unknowns, which an element of a product may
        // read (Callback::row). A cell's answer writes none.
        RowItems items, laid;
    };

    // The row on the unknowns and on what sources laid (LineEnd), each with one item an unknown, ordered by
    // set and index.
    struct EventRow {
        RowItems on, laid;
    };

    // An element of a product is written as what the cell says it is made of (Callback::row). Throws
    // std::runtime_error for a product the cell cannot say, by its name, and for a weight that is negative
    // or not finite (a demand is a sum of non-negative terms).
    // What the cell's sharp surfaces turn onto the event's place (Asset::turned_incident) is among the in-entries.
    EventRow row_on_unknowns(const UnifiedCell& cell, const Asset& asset, const RowItems& items);

}  // namespace bolt::gaze
