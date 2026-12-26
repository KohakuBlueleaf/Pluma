// The tables of a formula cell with the loss of their balance closed (docs/implementation/unified_cell.md 5.5 H;
// private to frontend/formula).
#pragma once

#include <vector>

#include "../formula_tau.hpp"

namespace bolt {

    namespace detail {

        struct ClosedTau {
            Tau tau;
            // The loss over the measure of the first tables, how often elements asked for more lines, how many did in
            // all and of how many, and the lines made, those that were replaced with them.
            Real first_loss = 0.0;
            int rounds = 0;
            long asked = 0, elements = 0, first_lines = 0, lines_made = 0;
        };

        // The part of the elements' measure that the balance refused.
        Real balance_loss(const Tau& tau);

        // compute_tau; while the cell loses more than `counts.loss_share` of its measure the elements that lose the
        // most (formula_constants::LOSS_HELD) get more lines, the lines of the others stand, and all is weighed and
        // balanced again: at most `counts.loss_rounds` times, by turns twice the places and twice the directions a
        // side.
        ClosedTau closed_tau(const UnifiedCell& lines, const Scene& scene, const PatchSet& patches,
                             const std::vector<Piece>& pieces, const CellEntries& entries, const FormulaCounts& counts,
                             const LobeBudgetFn* lobe = nullptr, const EventAtFn* at = nullptr);

    }  // namespace detail

}  // namespace bolt
