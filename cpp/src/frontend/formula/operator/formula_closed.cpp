#include "formula_closed.hpp"

namespace bolt {

    namespace detail {

        using formula_constants::LOSS_HELD;

        Real balance_loss(const Tau& tau) {
            return tau.quad_measure > 0 ? tau.quad_loss / tau.quad_measure : Real(0);
        }

        ClosedTau closed_tau(const UnifiedCell& lines, const Scene& scene, const PatchSet& patches,
                             const std::vector<Piece>& pieces, const CellEntries& entries, const FormulaCounts& counts,
                             const LobeBudgetFn* lobe, const EventAtFn* at) {
            KeptLines kept;
            const bool keeps = counts.loss_rounds > 0 || (counts.tables != nullptr && counts.tables->wanted);
            ClosedTau out;
            const auto made = [&](Balanced balanced) {
                return compute_tau(lines, scene, patches, pieces, entries, counts, lobe, at, keeps ? &kept : nullptr,
                                   balanced);
            };
            // While elements may still ask, the balance is made no longer than it takes to see whether the cell loses.
            bool whole = counts.loss_rounds == 0;
            out.tau = made(whole ? Balanced::TO_THE_END : Balanced::LOOK);
            out.first_loss = balance_loss(out.tau);
            out.first_lines = out.lines_made = out.tau.lines_made;
            // (A cell that loses less on the whole is not looked into.)
            while (out.rounds < counts.loss_rounds && balance_loss(out.tau) > counts.loss_share) {
                const KeptLines::Asked asked = kept.ask(out.tau, LOSS_HELD, out.rounds % 2 == 0);
                out.elements = asked.of;
                if (asked.elements == 0) {
                    break;
                }
                ++out.rounds;
                out.asked += asked.elements;
                whole = out.rounds == counts.loss_rounds;
                out.tau = made(whole ? Balanced::TO_THE_END : Balanced::LOOK);
                out.lines_made += out.tau.lines_made;
            }
            if (!whole) {
                // It was cut short: the same lines, balanced to the end.
                kept.stand();
                out.tau = made(Balanced::TO_THE_END);
            }
            return out;
        }

    }  // namespace detail

}  // namespace bolt
