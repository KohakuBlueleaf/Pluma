// One more for a cell in a count by cell.
#pragma once

#include <cstddef>
#include <vector>

namespace bolt {

    inline void bump(std::vector<long>& by_cell, int cell, std::size_t cells) {
        by_cell.resize(cells, 0);
        by_cell[static_cast<std::size_t>(cell)] += 1;
    }

}  // namespace bolt
