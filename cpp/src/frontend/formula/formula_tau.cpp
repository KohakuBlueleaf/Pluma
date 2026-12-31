#include "formula_tau.hpp"

#include <utility>

#include "tables/balance/balance.hpp"
#include "lines/entry_lines.hpp"
#include "lines/content/in_order.hpp"
#include "tables/material_matrix.hpp"
#include "tables/note_tables.hpp"
#include "lines/state_lines.hpp"
#include "tables/sums.hpp"
#include "tables/table_tests.hpp"

namespace bolt::detail {

    using namespace tables;

    namespace {

        // The uniform patch states that no line has reached.
        long count_unreached(const TabledCell& cell, const std::vector<Real>& arrived) {
            long unreached = 0;
            for (int a = 0; a < cell.nA; ++a) {
                const Patch& P = cell.patches.patch(cell.patches.patch_of_arriving(a));
                if (!(arrived[static_cast<std::size_t>(a)] > 0.0) && !P.box && P.face < 0) {
                    unreached += 1;
                }
            }
            return unreached;
        }

        // The lines of all elements, added up; `kept` (or null) holds them from one call to the next.
        Collector follow_lines(const TabledCell& cell, const Places& places, const Elements& elements,
                               KeptLines::Lines* kept, Tau* tau) {
            const Content content(cell);
            const LineWalk walk(cell, elements, content, places);
            const EntryLines of_entries(cell, elements, content, places, walk);
            const StateLines of_states(cell, elements, content, places, walk);
            const std::vector<Real>* const densities = elements.later() ? &elements.densities() : nullptr;
            const Standing entry_lines{kept != nullptr ? &kept->of_entry : nullptr, densities,
                                       [&](long i) { return elements.again(static_cast<int>(i)); }};
            const Standing state_lines{
                kept != nullptr ? &kept->of_state : nullptr, densities,
                [&](long a) { return elements.again(cell.nin + cell.patches.leaving_of(static_cast<int>(a))); }};
            Collector total;
            total.begin(static_cast<std::size_t>(cell.nA));
            in_order(static_cast<long>(cell.nin), &total, entry_lines,
                     [&](long i, Collector& c) { of_entries.follow(i, c); });
            tau->unreached_states = count_unreached(cell, total.arrived);
            in_order(static_cast<long>(cell.nA), &total, state_lines,
                     [&](long a, Collector& c) { of_states.follow(a, c); });
            tau->lines_made = elements.later() ? 0 : total.lines;
            for (int i = 0; elements.later() && i < cell.nin; ++i) {
                tau->lines_made += entry_lines.again(i) ? kept->of_entry[static_cast<std::size_t>(i)].lines : 0;
            }
            for (int a = 0; elements.later() && a < cell.nA; ++a) {
                tau->lines_made += state_lines.again(a) ? kept->of_state[static_cast<std::size_t>(a)].lines : 0;
            }
            return total;
        }

    }  // namespace

    Tau compute_tau(const UnifiedCell& lines, const Scene& scene, const PatchSet& patches,
                    const std::vector<Piece>& pieces, const CellEntries& entries, const FormulaCounts& counts,
                    const LobeBudgetFn* lobe, const EventAtFn* at, KeptLines* kept_lines, Balanced balanced) {
        const TabledCell cell{lines, scene, patches, pieces, entries, counts, lobe, at};
        KeptLines::Lines* const kept = kept_lines != nullptr ? kept_lines->lines_.get() : nullptr;
        Tau tau;
        const Places places(cell);
        const Elements elements(cell, kept);
        Sums sums = sum_up(cell, follow_lines(cell, places, elements, kept, &tau), &tau);
        std::vector<Real> weights = cell.noting ? weights_of_slots(tau) : std::vector<Real>{};
        Balance balance(cell, sums, &tau);
        balance.make(balanced);
        balance.hand_out(places);
        if (counts.report) {
            tau.report = balance.report();
        }
        fill_matrix(cell, &sums, &tau);
        find_mixed(cell, &tau);
        if (cell.noting && kept != nullptr) {
            note_tables(cell, *kept, sums, balance, tau, std::move(weights), counts.tables.get());
        }
        const std::string fault = first_fault(cell, sums, balance.graph(), tau);
        if (tau.table_fault.empty()) {
            tau.table_fault = fault;
        }
        return tau;
    }

}  // namespace bolt::detail
