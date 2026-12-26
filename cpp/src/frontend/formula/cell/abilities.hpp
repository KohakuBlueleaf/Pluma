// What a formula cell gives beside its answers: its declaration, and the certificates and tables of its diffuse
// surfaces.
#pragma once

#include <memory>

#include "formula_state.hpp"

namespace bolt::detail {

    // The identity, the costs and the premise of the cell.
    void declare(const FormulaState& state, UnifiedCell* cell);

    // THE CERTIFICATE of a diffuse surface point (Ability::DIFFUSE_SURFACE_POINT): asked by an event's handle,
    // decided by the kind's own material record and its patches (formula_certificate.cpp), never inferred; nothing
    // of the answers, the lines or the tables is changed by it. `certify=0` leaves the flag and the callback unset.
    void add_surface_abilities(const std::shared_ptr<const FormulaState>& state, UnifiedCell* cell);

}  // namespace bolt::detail
