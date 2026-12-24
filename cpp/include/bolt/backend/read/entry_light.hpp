// The light of one unknown of a cell, from a solution by unknown or by cell (FieldSolution::by_cell).
#pragma once

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/solve/solution.hpp"

namespace bolt {

    // The flux on an in-entry (xu).
    inline Colour in_light(const FieldSolution& of, const EntryNumbering& num, std::size_t cell, int entry) {
        if (of.by_cell.empty()) {
            return of.xu[static_cast<std::size_t>(num.in(cell, static_cast<std::size_t>(entry)))];
        }
        return of.by_cell[cell] ? of.by_cell[cell]->in(entry) : Colour{};
    }
    // The flux an out-entry sends on (u).
    inline Colour out_light(const FieldSolution& of, const EntryNumbering& num, std::size_t cell, int entry) {
        if (of.by_cell.empty()) {
            return of.u[static_cast<std::size_t>(num.out(cell, static_cast<std::size_t>(entry)))];
        }
        return of.by_cell[cell] ? of.by_cell[cell]->out(entry) : Colour{};
    }
    // The value of a private unknown (u).
    inline Colour held_light(const FieldSolution& of, const EntryNumbering& num, std::size_t cell, int set,
                             int unknown) {
        if (of.by_cell.empty()) {
            return of.u[static_cast<std::size_t>(num.private_first[cell][static_cast<std::size_t>(set)] + unknown)];
        }
        return of.by_cell[cell] ? of.by_cell[cell]->held(set, unknown) : Colour{};
    }

}  // namespace bolt
