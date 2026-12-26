// The pairs of a lamp and a cell that turns light whose light by a way, SHARP or ONE_LOBE (read/front/way.hpp), comes
// from the lamp's side: by them a line of a read is told what to leave out (docs/read_halves.md 3c).
#pragma once

#include <cstddef>
#include <cstdint>
#include <unordered_set>

#include "bolt/backend/read/front/way.hpp"

namespace bolt {

    class TurnedPairs {
    public:
        // `first`: the cell of the first event, or of the passage that turned the light, on its way from the lamp.
        void add(int lamp, int first, front::Way way) { pairs_.insert(key(lamp, first, way)); }
        bool has(int lamp, int first, front::Way way) const { return pairs_.count(key(lamp, first, way)) != 0; }
        std::size_t count() const { return pairs_.size(); }
        // The same of what a cell has of sources without extent (a point, a spot, a sun), by lobes alone, however many
        // one after another, of which `first` has the first. No line can meet
        // them: it is asked where an event would connect its lobe to them, and says nothing of the cell's lamps with an
        // extent, as `has` says nothing of these.
        void add_bare(int source, int first) { bare_.insert(key(source, first, front::Way::ONE_LOBE)); }
        bool has_bare(int source, int first) const {
            return !bare_.empty() && bare_.count(key(source, first, front::Way::ONE_LOBE)) != 0;
        }
        std::size_t bare_count() const { return bare_.size(); }

    private:
        static std::uint64_t key(int lamp, int first, front::Way way) {
            return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(lamp)) << 32) |
                   (static_cast<std::uint64_t>(static_cast<std::uint32_t>(first)) << 1) |
                   (way == front::Way::ONE_LOBE ? 1 : 0);
        }
        std::unordered_set<std::uint64_t> pairs_, bare_;
    };

}  // namespace bolt
