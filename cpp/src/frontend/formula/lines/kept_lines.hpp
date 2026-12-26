// What stays of a cell's lines from one making of its tables to the next.
#pragma once

#include <vector>

#include "../formula_tau.hpp"
#include "collector.hpp"

namespace bolt::detail {

    struct KeptLines::Lines {
        // By in-entry, and by arriving state (the lines of the leaving state that is its reverse).
        std::vector<tables::Collector> of_entry, of_state;
        // By element, an in-entry or a leaving state after them: how many times as many places a side and
        // directions a side its lines have, and whether they are to be made anew.
        std::vector<int> places, directions;
        std::vector<char> again;
    };

}  // namespace bolt::detail
