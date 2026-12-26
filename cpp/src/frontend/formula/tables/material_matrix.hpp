// The material's matrix B of a cell from the lines of its arrivals' responses.
#pragma once

#include "../lines/cell_tables.hpp"
#include "sums.hpp"

namespace bolt::detail::tables {

    // The columns of B_x and B_z by arriving state (Tau::matrix_x, matrix_z) and the first rays over the weight that
    // arrived; takes the law's lines out of `sums`.
    void fill_matrix(const TabledCell& cell, Sums* sums, Tau* tau);

    // What the cell hands over as MIXED, by in-entry (for the relation's `kept` to be added
    // to), and the worst column sums of B_x and B_z (the largest channel).
    void find_mixed(const TabledCell& cell, Tau* tau);

}  // namespace bolt::detail::tables
