// The tables of a cell as a graph of its elements, and passes over it by many threads.
#pragma once

#include <cstddef>
#include <vector>

#include "../lines/cell_tables.hpp"

namespace bolt::detail::tables {

    // The nodes that one thread takes at a time, at least, of a pass over their rows.
    constexpr std::size_t ROWS_TOGETHER = 256;
    // The balance of a table, or of a part of one, with fewer slots is one thread's: a pass over it
    // is short beside handing it to a team and waiting for the last thread. No number depends on it.
    constexpr std::size_t SLOTS_TOGETHER = 65536;

    // THE SLOTS of the tables: by node (an in-entry, then a leaving state), the destinations
    // of its column, the arriving states first and then the out-entries, as they are stored;
    // `to` the node each belongs to and `rev` the slot of the same pair seen from the other end
    // (-1 where the other end has no such pair).
    struct SlotGraph {
        std::vector<int> start, to, rev;
    };

    SlotGraph slot_graph(const Tau& tau, const TabledCell& cell);

}  // namespace bolt::detail::tables
