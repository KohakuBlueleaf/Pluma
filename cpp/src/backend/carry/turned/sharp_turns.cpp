#include "bolt/backend/carry/turned/sharp_turns.hpp"

#include <algorithm>

namespace bolt {

    SharpTurns::SharpTurns(const Carrier& carrier, bool mirrors) : mirrors_(static_cast<std::size_t>(carrier.count())) {
        for (int c = 0; c < carrier.count(); ++c) {
            const Abilities& a = carrier.cell(c).abilities;
            std::vector<std::uint64_t>& keys = mirrors_[static_cast<std::size_t>(c)];
            if (mirrors && a.has(Ability::FLAT_MIRRORS)) {
                for (const FlatMirror& m : a.mirrors) {
                    keys.push_back(m.key);
                }
            }
            std::sort(keys.begin(), keys.end());
        }
    }

    bool SharpTurns::is_flat_mirror(int cell, std::uint64_t key) const {
        const std::vector<std::uint64_t>& keys = mirrors_[static_cast<std::size_t>(cell)];
        return std::binary_search(keys.begin(), keys.end(), key);
    }

    namespace {

        bool is_lobe(const RayPart& rays, const Answer& event, int slot, Vec3 direction) {
            return slot >= event.lines - std::clamp(event.handle.lattice, 0, event.lines) ||
                   (rays.line_kernel && rays.line_kernel(event.handle, slot, Toward{false, direction}));
        }

    }  // namespace

    front::Turn SharpTurns::at(const UnifiedCell& cell, int number, const Answer& event, int slot,
                               Vec3 direction) const {
        return is_lobe(cell.rays, event, slot, direction)     ? front::Turn::LOBE
               : is_flat_mirror(number, event.visibility.key) ? front::Turn::FLAT_MIRROR
                                                              : front::Turn::SHARP;
    }

    front::Turn turn_of(const UnifiedCell& cell, const RayPart& rays, const Answer& event, int slot, Vec3 direction) {
        const std::vector<FlatMirror>& mirrors = cell.abilities.mirrors;
        return is_lobe(rays, event, slot, direction) ? front::Turn::LOBE
               : cell.abilities.has(Ability::FLAT_MIRRORS) &&
                       std::any_of(mirrors.begin(), mirrors.end(),
                                   [&](const FlatMirror& m) { return m.key == event.visibility.key; })
                   ? front::Turn::FLAT_MIRROR
                   : front::Turn::SHARP;
    }

}  // namespace bolt
