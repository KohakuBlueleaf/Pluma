// The tests of a cell's tables as they are handed out.
#pragma once

#include <string>

#include "../lines/cell_tables.hpp"
#include "slots.hpp"
#include "sums.hpp"

namespace bolt::detail::tables {

    // THE KIND'S OWN HARD TESTS of what it hands out (the first fault is named; the cell
    // throws with its name). Tolerances are the rounding of the sums only: eight units of the
    // last place of the type for each term added.
    std::string first_fault(const TabledCell& cell, const Sums& sums, const SlotGraph& graph, const Tau& tau);

}  // namespace bolt::detail::tables
