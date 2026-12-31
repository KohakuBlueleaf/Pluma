// The cell whose tables are made, as every part of their making reads it, and the numbers of its states.
#pragma once

#include <vector>

#include "../formula_tau.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::detail::tables {

    // `lobe` and `at` may be null (compute_tau).
    struct TabledCell {
        const UnifiedCell& lines;
        const Scene& scene;
        const PatchSet& patches;
        const std::vector<Piece>& pieces;
        const CellEntries& entries;
        const FormulaCounts& counts;
        const LobeBudgetFn* lobe;
        const EventAtFn* at;
        const CellGeometry& geometry = lines.geometry;
        // Whether the lines note what they found for FormulaTables.
        bool noting = counts.tables != nullptr && counts.tables->wanted;
        int K = lines.geometry.K, nin = entries.in_count(), nA = patches.arriving_count(), nL = patches.leaving_count();

        // The elements: the in-entries, then the leaving states.
        int elements() const { return nin + nL; }
        // The reverse states of the faces.
        int reverse_out(int i) const {
            const EntryRef r = entries.in_ref[static_cast<std::size_t>(i)];
            return entries.out_group[static_cast<std::size_t>(r.piece)].first + reversed_square(r.square, K);
        }
        int reverse_in(int o) const {
            const EntryRef r = entries.out_ref[static_cast<std::size_t>(o)];
            return entries.in_group[static_cast<std::size_t>(r.piece)].first + reversed_square(r.square, K);
        }
        // The element that a destination (an arriving state, then an out-entry) is the reverse of.
        int node_of(int d) const { return d < nA ? nin + patches.leaving_of(d) : reverse_in(d - nA); }
    };

    // A state at the end of a segment: of the source side an in-entry, a leaving state
    // or the sink; of the destination side an arriving state, an out-entry or the sink.
    struct End {
        enum class Kind { IN, LEAVE, ARRIVE, OUT, SINK } kind = Kind::SINK;
        int index = 0;
    };

    using Kind = End::Kind;

    inline int source_of(const TabledCell& cell, const End& e) {
        return e.kind == Kind::IN ? e.index : cell.nin + e.index;
    }
    inline int destination_of(const TabledCell& cell, const End& e) {
        return e.kind == Kind::ARRIVE ? e.index : cell.nA + e.index;
    }
    // The source state that is the reverse of a destination state.
    inline int reverse_source(const TabledCell& cell, const End& e) {
        return e.kind == Kind::OUT ? cell.reverse_in(e.index) : cell.nin + cell.patches.leaving_of(e.index);
    }

    // The column of an element.
    inline Column& column_of(Tau* tau, int element) {
        const int nin = static_cast<int>(tau->in_columns.size());
        return element < nin ? tau->in_columns[static_cast<std::size_t>(element)]
                             : tau->leave_columns[static_cast<std::size_t>(element - nin)];
    }
    inline const Column& column_of(const Tau& tau, int element) {
        const int nin = static_cast<int>(tau.in_columns.size());
        return element < nin ? tau.in_columns[static_cast<std::size_t>(element)]
                             : tau.leave_columns[static_cast<std::size_t>(element - nin)];
    }

}  // namespace bolt::detail::tables
