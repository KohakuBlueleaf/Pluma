// The light waves by the blocks that the waves of demand left standing (docs/gaze.md 13; private to backend/gaze): what
// they need is brought to these, and the light they end with goes back to the entries.
#pragma once

#include <memory>
#include <vector>

#include "bolt/backend/gaze/drive.hpp"
#include "../demand/operator_levels.hpp"
#include "../demand/waves/wave_links.hpp"

namespace bolt::gaze {

    // A cell of the solve with what stands of it.
    struct Standing {
        const Asset* asset = nullptr;
        const OperatorLevels* levels = nullptr;
        std::shared_ptr<const AtCut> at;
    };
    std::vector<Standing> standing_of(const std::vector<const Asset*>& assets, const Region& region);

    // The links between what stands, by those between the unknowns (links_of).
    void to_blocks(const std::vector<Standing>& cells, std::vector<std::vector<SenderLinks>>* links);
    // What sources laid on a cell, summed over every block; the rounds of the rings are in it.
    CellSource to_blocks(const Standing& cell, const CellSource& source);
    // Even inside every block.
    CellLight to_unknowns(const Asset& asset, const AtCut& at, const CellLight& light);

}  // namespace bolt::gaze
