#include "formula_state.hpp"

#include <algorithm>
#include <cstdio>
#include <string>

namespace bolt::detail {

    void FormulaState::report_lines(const ClosedTau& closed) const {
        const Tau& tau = closed.tau;
        std::fprintf(stderr,
                     "lines of cell '%s': %ld at first; %d times more for %ld elements in all of %ld, %ld "
                     "made and %ld in the end; loss over the measure %.3e, then %.3e\n",
                     name.c_str(), closed.first_lines, closed.rounds, closed.asked, closed.elements, closed.lines_made,
                     tau.lines, double(closed.first_loss), double(balance_loss(tau)));
    }

    void FormulaState::report_tables(const Tau& tau, const PatchSet& set) const {
        std::fprintf(
            stderr,
            "formula tables of cell '%s' (%d in-entries, %d states): sweeps %d, stop %d, by the logarithms "
            "%d, "
            "residual %.3e -> %.3e; "
            "support components %ld (%ld kept the raw table, %ld proven unequal%s%s); quadrature loss / "
            "sum e "
            "%.3e (worst element %.3e); material per unit of arrival weight: excess %.3e, shortfall %.3e, "
            "loss %.3e "
            "(arrival weight %.3e), worst column of B_x %.6f and B_z %.6f, largest branches + budgets "
            "%.6f, "
            "largest MIXED share of an in-entry %.6f; first rays R (the branches and narrow lines that "
            "leave an in-entry's first event): mean over "
            "the arrivals from the in-entries %.6f, largest R of an in-entry %.6f, largest D + M + R of an "
            "in-entry %.6f (D the passage, M the "
            "wide density, at most 1); of R (arrival weight) the part whose leaving side holds NO PATCH "
            "%.3e and the part whose direction "
            "no square of the leaving patch holds %.3e (R needs neither: kept, not lost); where the lines "
            "of the arrivals' responses go (arrival "
            "weight): from inside to leaving states %.3e, lost %.3e; from the in-entries (the wide "
            "density, the "
            "rest being R) to leaving states %.3e, lost %.3e; of the material loss: on a side with no "
            "patch %.3e, in no square %.3e (arrival weight); meetings of a state's line with its own plane "
            "(a rounding artefact, excluded): %ld\n%s",
            name.c_str(), entries->in_count(), set.leaving_count(), tau.balance_sweeps, tau.balance_stop,
            tau.balance_by_logarithms, double(tau.balance_residual_before), double(tau.balance_residual),
            tau.balance_components, tau.balance_components_raw, tau.balance_components_unequal,
            tau.balance_note.empty() ? "" : ": ", tau.balance_note.c_str(),
            double(tau.quad_measure > 0 ? tau.quad_loss / tau.quad_measure : Real(0)), double(tau.quad_loss_worst),
            double(tau.material_weight > 0 ? tau.material_excess / tau.material_weight : Real(0)),
            double(tau.material_weight > 0 ? tau.material_shortfall / tau.material_weight : Real(0)),
            double(tau.material_weight > 0 ? tau.material_loss / tau.material_weight : Real(0)),
            double(tau.material_weight), double(tau.b_x_worst), double(tau.b_z_worst), double(tau.response_top),
            double(tau.in_mixed.empty() ? Real(0) : *std::max_element(tau.in_mixed.begin(), tau.in_mixed.end())),
            double(tau.rays_mean), double(tau.rays_worst), double(tau.sent_worst), double(tau.first_rays_no_patch),
            double(tau.first_rays_no_square), double(tau.z_to_states), double(tau.z_lost), double(tau.x_to_states),
            double(tau.x_lost), double(tau.unrepresented_no_patch), double(tau.unrepresented_no_square),
            tau.own_plane_hits, tau.report.c_str());
    }

    // The material's lobes of this cell: by material and lobe index, per unit of arrival weight.
    void FormulaState::report_lobes(const Tau& tau) const {
        for (const auto& [key, acc] : tau.by_lobe) {
            const Material& m = scene->materials[static_cast<std::size_t>(key / 16)];
            std::fprintf(stderr,
                         "  material %d (rho %.2f %.2f %.2f, metallic %.2f, roughness %.2f%s) lobe line "
                         "%d: arrival weight %.3e; per unit: "
                         "budget %.5f, raw mean %.5f, stored %.5f, dropped %.5f, loss %.5f\n",
                         key / 16, double(m.rho.x), double(m.rho.y), double(m.rho.z), double(m.metallic),
                         double(m.roughness), m.coat.present() ? ", coat" : "", key % 16, double(acc.weight),
                         double(acc.budget / acc.weight), double(acc.raw / acc.weight), double(acc.stored / acc.weight),
                         double(acc.dropped / acc.weight), double(acc.loss / acc.weight));
            if (acc.reference_weight > 0.0) {
                std::fprintf(stderr,
                             "    fine reference (a quadrature of %d points of the law's integral of this "
                             "lobe, on %s of the arrivals' weight): "
                             "budget %.5f, the law's integral %.5f, ratio %.5f\n",
                             counts.fine_reference,
                             std::to_string(double(acc.reference_weight / acc.weight)).substr(0, 6).c_str(),
                             double(acc.reference_budget / acc.reference_weight),
                             double(acc.reference_value / acc.reference_weight),
                             double(acc.reference_value > 0 ? acc.reference_budget / acc.reference_value : Real(0)));
            }
        }
    }

}  // namespace bolt::detail
