// The callbacks of a formula cell: its products after the solve, and its supports before it.
#pragma once

#include <memory>

#include "formula_state.hpp"

namespace bolt::detail {

    // Adds both to `cell` and tells `state` where its products stand among the cell's.
    void add_callbacks(const std::shared_ptr<FormulaState>& state, UnifiedCell* cell);

}  // namespace bolt::detail
