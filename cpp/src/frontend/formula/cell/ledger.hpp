// The one ledger of all formula cells made (formula_ledger).
#pragma once

#include <mutex>

#include "bolt/frontend/formula/formula_cell.hpp"

namespace bolt::detail {

    struct SharedLedger {
        std::mutex mutex;
        FormulaLedger ledger;
    };
    SharedLedger& shared_ledger();

}  // namespace bolt::detail
