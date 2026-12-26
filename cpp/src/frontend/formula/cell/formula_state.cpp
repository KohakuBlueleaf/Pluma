#include "formula_state.hpp"

#include <chrono>
#include <stdexcept>

#include "ledger.hpp"

namespace bolt::detail {

    FormulaState::~FormulaState() {
        if (counts.report && events > 0) {
            std::fprintf(stderr,
                         "formula events of cell '%s' (the answers to real lines, a camera's, a lamp's, the "
                         "relation's): %ld surface events, "
                         "%ld of them at a point no patch holds (the base's own answer): %ld on the back of a "
                         "piece lying in a face (no patch by "
                         "construction: the back is a piece of its own), %ld where no entry piece was found "
                         "for a piece lying in a face, %ld at a "
                         "border where the entry piece found holds no fragment of the piece, %ld other\n%s",
                         name.c_str(), events.load(), events_no_patch.load(), events_back_in_face.load(),
                         events_no_entry.load(), events_border.load(), events_other.load(), no_patch_text.c_str());
            std::fprintf(stderr,
                         "formula answers of cell '%s' (the response of real light events, a channel mean, one "
                         "unit arriving each): whole %.6e = lines "
                         "(branches and narrow lattices) %.6e + wide rows on leaving states %.6e + "
                         "wide rows dropped %.6e + absorbed/dropped draws %.6e; radiance events' wide rows "
                         "with no patch on the far side, dropped %.6e\n",
                         name.c_str(), static_cast<double>(ev_total.value()), static_cast<double>(ev_lines.value()),
                         static_cast<double>(ev_rows_states.value()), static_cast<double>(ev_rows_dropped.value()),
                         static_cast<double>(ev_total.value() - ev_lines.value() - ev_rows_states.value() -
                                             ev_rows_dropped.value()),
                         static_cast<double>(ev_radiance_dropped.value()));
        }
    }

    CertificateContext FormulaState::certificate_context() const {
        CertificateContext c;
        c.scene = scene.get();
        c.pieces = &pieces;
        c.patches = patches.get();
        c.locator = locator.get();
        c.entries = entries.get();
        c.geometry = &lines.geometry;
        c.place = &place;
        c.medium = medium != nullptr;
        return c;
    }

    void FormulaState::make(const CellEntries& given) {
        const auto t0 = std::chrono::steady_clock::now();
        entries = std::make_shared<const CellEntries>(given);
        auto set = std::make_shared<PatchSet>(*scene, pieces, world_origin, lines.geometry, *entries, medium,
                                              counts.deposit == FormulaCounts::Deposit::WEIGHTS);
        const ClosedTau closed =
            closed_tau(lines, *scene, *set, pieces, *entries, counts, lobe ? &lobe : nullptr, at ? &at : nullptr);
        const Tau& tau = closed.tau;
        made = std::make_shared<Operator>(form_operator(tau, *set, *entries));
        // Nothing that is not finite leaves `express`: the kind tests its own tables.
        if (!tau.table_fault.empty()) {
            throw std::runtime_error("formula cell '" + name +
                                     "': a table fails the kind's own test: " + tau.table_fault);
        }
        const std::string bad = first_non_finite(tau, *made);
        if (!bad.empty()) {
            throw std::runtime_error("formula cell '" + name + "': a number of its tables is not finite: " + bad);
        }
        if (counts.report) {
            report_lines(closed);
            report_tables(tau, *set);
            report_lobes(tau);
        }
        if (counts.order > 0) {
            correction = std::make_shared<const Correction>(tau, *set, *entries, lines.geometry);
        }
        book_cost(closed, *set);
        patches = set;
        set->neighbour_table(&neighbours);
        fixable = set;
        locator = std::make_shared<const EntryLocator>(lines.geometry, *entries);
        const Real seconds = std::chrono::duration<Real>(std::chrono::steady_clock::now() - t0).count();
        book_ledger(closed, *set, seconds);
    }

    void FormulaState::book_cost(const ClosedTau& closed, const PatchSet& set) {
        const Tau& tau = closed.tau;
        // What making it cost, for the cost table's builder row: the tables' lines and
        // their segments, the crossings of the content, the law's lines and the values of
        // B formed; the arrival tables are what the cell keeps beside its blocks.
        MadeCost& cost = made->part.made;
        cost.lines = closed.lines_made + tau.probes + set.shape_probes();
        cost.segments = tau.segments;
        cost.operations = {{"formula: geometry probes included in lines", tau.probes},
                           {"formula: medium shape probes included in lines", set.shape_probes()},
                           {"formula: lines' crossings of the content", tau.crossings},
                           {"formula: law lines drawn", tau.law_draws},
                           {"formula: B values formed", made->matrix}};
        cost.stored = {{"formula: arrival tables S_x, S_z", made->sx + made->sz},
                       {"formula: first ray weights", entries->in_count()}};
        if (correction) {
            cost.stored.push_back(
                {"formula: first moments of S_x, E_x (4) and S_z, E_z (5 slots)", correction->stored_moments()});
        }
    }

}  // namespace bolt::detail
