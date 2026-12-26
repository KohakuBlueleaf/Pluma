// The kind of cell that is only a table (docs/implementation/unified_cell.md 5.1, 5.3): its operator
// is given on its own bins (its field part alone: no ray part, no source, no ability),
// as triplets, and re-expressed on whatever entries the
// assembly gives it. It declares FIELD_ONLY.
#pragma once

#include <memory>
#include <vector>

#include "bolt/scene/types.hpp"
#include "bolt/unified/unified_cell.hpp"

namespace bolt {

    class TableCell {
    public:
        // T[out, in] on the cell's own entries (the entries of the region alone, what a
        // plain assembly gives it): the fraction of the flux of in-entry `in` that leaves by
        // out-entry `out`, a channel each.
        struct Triplet {
            int out = 0, in = 0;
            Colour value;
        };

        // The cell of the region with n positions and K x K squares, given by triplets
        // on its own entries. Throws std::invalid_argument for an index out of range or
        // a value below 0. `arrival` says how the light arrives at an out-entry (MIXED:
        // one light over the entry; KEPT: each column keeps its radiance on its share).
        static TableCell from_triplets(const Region& region, int n, int K, std::vector<Triplet> triplets,
                                       Arrival arrival = Arrival::MIXED);

        const CellGeometry& geometry() const;

        // The unified cell: the region, no abilities, no ray part, no source, the
        // declaration FIELD_ONLY, `express` re-expressing the table on the entries
        // given.
        UnifiedCell unified() const;

        // The table on the entries `e` (what express does): by area from the own
        // entries.
        FieldPart express(const CellEntries& e) const;

    private:
        struct State;
        static std::shared_ptr<State> make_state(const Region& region, int n, int K, Arrival arrival);
        std::shared_ptr<State> state_;
    };

}  // namespace bolt
