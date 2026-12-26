// The beams of lamps' light that may lie over some event of a group of neighbours (docs/read_halves.md 3c): asked once
// for the group's rectangle, each of its events tries those alone.
#pragma once

#include <unordered_map>
#include <vector>

#include "bolt/backend/carry/turned/turned_beams.hpp"
#include "bolt/backend/read/front/lamps/known_lamps.hpp"

namespace bolt::front {

    class GroupBeams {
    public:
        // On all threads.
        GroupBeams(const TurnedBeams& beams, const KnownLamps& lamps);

        // Of a group of these lamps', or null: each of its events asks for itself (TurnedBeams::over).
        const std::vector<int>* of(const LampGroup* group) const {
            const auto found = of_.find(group);
            return found == of_.end() ? nullptr : &found->second;
        }

    private:
        std::unordered_map<const LampGroup*, std::vector<int>> of_;
    };

}  // namespace bolt::front
