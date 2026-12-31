// What the tables of a cell are made of, left for whoever asked (FormulaTables).
#pragma once

#include "../lines/cell_tables.hpp"
#include "balance/balance.hpp"
#include "sums.hpp"

namespace bolt::detail::tables {

    // By slot (SlotGraph) the sums of the lines' weights, as the columns hold them before the balance.
    std::vector<Real> weights_of_slots(const Tau& tau);

    // Fills `out` from the finished tables; `lines` holds what the elements' lines found.
    void note_tables(const TabledCell& cell, const KeptLines::Lines& lines, const Sums& sums, const Balance& balance,
                     const Tau& tau, std::vector<Real> weights, FormulaTables* out);

}  // namespace bolt::detail::tables
