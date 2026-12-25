#include "formula_closed.hpp"

#include <algorithm>

namespace bolt {

    namespace detail {

        using formula_constants::LOSS_LOOK;

        Real balance_loss(const Tau& tau) {
            return tau.quad_measure > 0 ? tau.quad_loss / tau.quad_measure : Real(0);
        }

        ClosedTau closed_tau(const UnifiedCell& lines, const Scene& scene, Vec3 world_origin, const PatchSet& patches,
                             const std::vector<Piece>& pieces, const CellEntries& entries, const FormulaCounts& counts,
                             const LobeBudgetFn* lobe, const EventStartFn* start) {
            KeptLines kept;
            ClosedTau out;
            // While elements may still ask, the balance is made no longer than it takes to see whether the cell loses.
            FormulaCounts look = counts;
            look.balance_sweeps = std::min(counts.balance_sweeps, LOSS_LOOK);
            const auto made = [&](const FormulaCounts& with) {
                return compute_tau(lines, scene, world_origin, patches, pieces, entries, with, lobe, start,
                                   counts.loss_rounds > 0 ? &kept : nullptr);
            };
            out.tau = made(counts.loss_rounds > 0 ? look : counts);
            out.first_loss = balance_loss(out.tau);
            out.first_lines = out.lines_made = out.tau.lines_made;
            bool whole = counts.loss_rounds == 0;
            // (A cell that loses less on the whole is not looked into.)
            while (out.rounds < counts.loss_rounds && balance_loss(out.tau) > counts.loss_share) {
                const KeptLines::Asked asked = kept.ask(out.tau, counts.loss_share, out.rounds % 2 == 0);
                out.elements = asked.of;
                if (asked.elements == 0) {
                    break;
                }
                ++out.rounds;
                out.asked += asked.elements;
                whole = out.rounds == counts.loss_rounds;
                out.tau = made(whole ? counts : look);
                out.lines_made += out.tau.lines_made;
            }
            if (!whole && out.tau.balance_sweeps == look.balance_sweeps &&
                look.balance_sweeps < counts.balance_sweeps) {
                // It was cut short: the same lines, balanced to the end.
                kept.stand();
                out.tau = made(counts);
            }
            return out;
        }

    }  // namespace detail

}  // namespace bolt
