// C by patch behind the full solve (docs/implementation/readers.md 7.1).
#pragma once

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/front/complement.hpp"
#include "bolt/backend/solve/relation.hpp"
#include "bolt/backend/solve/solution.hpp"

namespace bolt::front {

    // The record behind the full solve: C is what is left when the first flight that the solve followed again, and
    // what its lines laid after a turn, are taken out. No cell is given where the solve kept no histories.
    Complement complement_of(const Carrier& carrier, const AssembledScene& scene, const FieldSolution& solution,
                             const EntryRelation& relation);

}  // namespace bolt::front
