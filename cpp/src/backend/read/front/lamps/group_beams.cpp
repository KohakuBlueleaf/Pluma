#include "bolt/backend/read/front/lamps/group_beams.hpp"

#include <cstddef>
#include <optional>
#include <utility>

namespace bolt::front {

    GroupBeams::GroupBeams(const TurnedBeams& beams, const KnownLamps& lamps) {
        std::vector<const LampGroup*> groups;
        for (const std::vector<LampGroup>& tile : lamps.groups()) {
            for (const LampGroup& group : tile) {
                groups.push_back(&group);
            }
        }
        std::vector<std::optional<std::vector<int>>> found(groups.size());
#pragma omp parallel for schedule(dynamic, 16)
        for (std::size_t k = 0; k < groups.size(); ++k) {
            const LampGroup& g = *groups[k];
            const Vec2 middle = Real(0.5) * (g.lo + g.hi), half = Real(0.5) * (g.hi - g.lo);
            found[k] = beams.over(
                g.cell, {g.point + middle.x * g.u + middle.y * g.v, half.x * g.u, half.y * g.v, g.normal}, g.events);
        }
        of_.reserve(groups.size());
        for (std::size_t k = 0; k < groups.size(); ++k) {
            if (found[k]) {
                of_.emplace(groups[k], std::move(*found[k]));
            }
        }
    }

}  // namespace bolt::front
