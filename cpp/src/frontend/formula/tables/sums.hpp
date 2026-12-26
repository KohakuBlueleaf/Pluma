// The sums that all lines of a cell gave, as its tables are made of them.
#pragma once

#include <vector>

#include "../lines/cell_tables.hpp"
#include "../lines/collector.hpp"

namespace bolt::detail::tables {

    struct Sums {
        // By element: its EXACT measure (an in-entry's, a state's in the tables' basis), the weight of its lines that
        // ended in the sink with its moments, and, for the measurement of the tables, the segments its lines made and
        // the largest weight of one.
        std::vector<Real> exact, sink;
        std::vector<Moment> sink_mom;
        std::vector<long> segments;
        std::vector<Real> largest;
        // By arriving state, for the material's matrix and the rounding bounds of its tests: Collector.
        std::vector<Real> arrived_x, arrived_z;
        std::vector<long> x_den_ops, z_den_ops, x_num_terms, z_num_terms;
        std::vector<Real> x_den_mass, z_den_mass, response_allowance;
        std::vector<LawTerm> law, law_x;
    };

    // Takes the sums out of `total`, its accounts and first rays into `tau`, and fills the columns of `tau` with the
    // weights G[d, s] by source, in the order of the source and the destination.
    Sums sum_up(const TabledCell& cell, Collector total, Tau* tau);

}  // namespace bolt::detail::tables
