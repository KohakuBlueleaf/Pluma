#include "ledger.hpp"

#include <algorithm>

#include "formula_state.hpp"

namespace bolt::detail {

    SharedLedger& shared_ledger() {
        static SharedLedger shared;
        return shared;
    }

    void FormulaState::book_ledger(const ClosedTau& closed, const PatchSet& set, Real seconds) const {
        const Tau& tau = closed.tau;
        SharedLedger& shared = shared_ledger();
        std::lock_guard<std::mutex> lock(shared.mutex);
        FormulaLedger& l = shared.ledger;
        l.cells += 1;
        l.patches += set.count();
        l.fragments += static_cast<long>(set.fragments().size());
        l.lines += closed.lines_made;
        l.crossings += tau.crossings;
        l.segments += tau.segments;
        l.unplaced += tau.unplaced;
        l.arrivals += tau.arrivals;
        l.law_lost += tau.law_lost;
        l.matrix_values += made->matrix;
        l.sx_values += made->sx;
        l.sz_values += made->sz;
        l.ex_values += made->ex;
        l.ez_values += made->ez;
        l.stored_values += made->stored;
        l.balance_sweeps = std::max(l.balance_sweeps, tau.balance_sweeps);
        l.balance_weighted = std::max<LedgerReal>(l.balance_weighted, tau.balance_residual_weighted);
        l.balance_before = std::max<LedgerReal>(l.balance_before, tau.balance_residual_before);
        l.material_weight += tau.material_weight;
        l.material_excess += tau.material_excess;
        l.material_shortfall += tau.material_shortfall;
        l.material_loss += tau.material_loss;
        l.b_x_worst = std::max<LedgerReal>(l.b_x_worst, tau.b_x_worst);
        l.b_z_worst = std::max<LedgerReal>(l.b_z_worst, tau.b_z_worst);
        l.response_top = std::max<LedgerReal>(l.response_top, tau.response_top);
        for (const Real v : tau.in_mixed) {
            l.in_mixed_worst = std::max<LedgerReal>(l.in_mixed_worst, v);
        }
        l.quad_loss += tau.quad_loss;
        l.quad_measure += tau.quad_measure;
        l.quad_loss_worst = std::max<LedgerReal>(l.quad_loss_worst, tau.quad_loss_worst);
        l.balance_components += tau.balance_components;
        l.balance_components_raw += tau.balance_components_raw;
        l.balance_components_unequal += tau.balance_components_unequal;
        l.balance_after = std::max<LedgerReal>(l.balance_after, tau.balance_residual);
        l.balance_min = std::min<LedgerReal>(l.balance_min, tau.balance_factor_min);
        l.balance_max = std::max<LedgerReal>(l.balance_max, tau.balance_factor_max);
        l.balance_unscaled_entries += tau.balance_unscaled_entries;
        l.balance_unscaled_states += tau.balance_unscaled_states;
        l.balance_unmatched += tau.balance_unmatched_mass;
        l.balance_no_solution += tau.balance_stop == 3 ? 1 : 0;
        l.balance_rounded += tau.balance_stop == 0 ? 1 : 0;
        l.balance_settled += tau.balance_stop == 1 ? 1 : 0;
        l.balance_flat += tau.balance_stop == 2 ? 1 : 0;
        l.balance_limit += tau.balance_stop == 4 ? 1 : 0;
        l.unreached_states += tau.unreached_states;
        l.dropped_slivers += set.dropped_slivers();
        l.mass_branches += tau.mass_branches;
        l.mass_wide += tau.mass_wide;
        l.mass_narrow += tau.mass_narrow;
        if (correction) {
            l.moment_values += correction->stored_moments();
            l.moment_residual = std::max<LedgerReal>(l.moment_residual, correction->energy_residual());
        }
        l.seconds += seconds;
        l.measure_gap_max = std::max<LedgerReal>(l.measure_gap_max, made->measure_gap);
        l.measure_gap_sum += made->measure_gap_mean;
    }

}  // namespace bolt::detail
