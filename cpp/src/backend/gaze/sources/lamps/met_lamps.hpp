// The lamps that the region of a frame has met, and their tree (docs/gaze.md 7).
#pragma once

#include <cstdint>
#include <set>
#include <vector>

#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/gaze/demand.hpp"
#include "../points/near_lamps.hpp"

namespace bolt::gaze {

    // Those that a look of the region came to, that a line of its looks ended on or found the light of, or that are
    // near one of the pieces of `faces`.
    std::set<int> met_lamps(const SourceIndex& index, const Region& region, const std::vector<LitFace>& faces);

    // The index without the branches that hold no met lamp. The others are as they are there, with the box, the power
    // and the number of ALL their lamps, so that a lamp met or lost changes no branch; a branch with met lamps on one
    // side only has these on the left and no right side.
    class MetTree {
    public:
        MetTree(const SourceIndex& index, const std::set<int>& met);

        int root() const { return root_; }
        const SourceIndex::Branch& branch(int id) const { return branches_[static_cast<std::size_t>(id)]; }
        std::size_t branches() const { return branches_.size(); }
        // The key of its numbers: its box and how many lamps it holds.
        std::uint64_t key(int id) const { return keys_[static_cast<std::size_t>(id)]; }
        // The branches that are one lamp.
        const std::vector<int>& lamps() const { return lamps_; }

    private:
        int root_ = -1;
        std::vector<SourceIndex::Branch> branches_;
        std::vector<std::uint64_t> keys_;
        std::vector<int> lamps_;
    };

}  // namespace bolt::gaze
