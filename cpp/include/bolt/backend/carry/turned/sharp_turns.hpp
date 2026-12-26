// What turns a line at an event, in the words by which it is told who brings a lamp's light (read/front/way.hpp): one
// test for the lines from the lamps and for those of the events (docs/read_halves.md 3c).
#pragma once

#include <cstdint>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/front/way.hpp"

namespace bolt {

    class SharpTurns {
    public:
        // `mirrors`: whether the flat mirrors that the cells name are told from the other sharp turns.
        SharpTurns(const Carrier& carrier, bool mirrors);

        // Whether what the cell answered with this key is a perfect flat mirror (Ability::FLAT_MIRRORS) that is told.
        bool is_flat_mirror(int cell, std::uint64_t key) const;
        // The turn of a line that leaves the event by the ray slot `slot` along `direction` (the cell's frame), which
        // is not the way it came.
        front::Turn at(const UnifiedCell& cell, int number, const Answer& event, int slot, Vec3 direction) const;

    private:
        // By cell: the keys of its flat mirrors, ascending.
        std::vector<std::vector<std::uint64_t>> mirrors_;
    };

    // The same of one event alone, its cell's ray part `rays` as it was asked; the flat mirrors the cell names are
    // told.
    front::Turn turn_of(const UnifiedCell& cell, const RayPart& rays, const Answer& event, int slot, Vec3 direction);

}  // namespace bolt
