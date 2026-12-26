// The numbers of a cell's tables in words.
#pragma once

#include <string>
#include <vector>

#include "slots.hpp"

namespace bolt::detail::tables {

    // THE MEASUREMENT of the tables as they are handed out, by class of element (0 in-entries,
    // 1 surface states, 2 boxes), no element left out (an element with a target and an empty row
    // counts with a ratio of 0): `ratio` the row sum of the candidate over the element's exact
    // measure (what the sweeps began with is the raw table's; the declared components' are the
    // lines' own), the segments and the largest single weight over the measure, the geometric
    // furnace F_b = (1 / e_b) sum_a e_a P(b <- a) of the handed table P (`transfer` by slot),
    // the two directions' gap |D_ab - D_ba| / (D_ab + D_ba) of D_ab = e_a P(b <- a) over the
    // pairs, and the refused part sum |D_ab - D_ba| over the sum of e.
    std::string table_report(const SlotGraph& g, const std::vector<Real>& exact, const std::vector<Real>& ratio,
                             const std::vector<long>& segments, const std::vector<Real>& largest,
                             const std::vector<char>& klass, const std::vector<Real>& transfer,
                             const std::vector<Real>& lost, const std::vector<Real>& sink_share, long unmatched);

}  // namespace bolt::detail::tables
