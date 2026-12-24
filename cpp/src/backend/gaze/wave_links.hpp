// What an asked entry reads, as links from the unknowns of the cells in the solve ((LOOK) of
// docs/gaze.md 2), kept by the pair of cells so that a wave can leave out a sender that is still.
#pragma once

#include <vector>

#include "bolt/backend/gaze/drive.hpp"

namespace bolt::gaze {

    // x[to] += weight times the out-entry `from`: y, and z where the asked entry takes it as field.
    struct LookLink {
        int from = -1, to = -1;
        Real weight = 0;
        bool through = false;
    };

    // x[to] += weight times an unknown the row of a line's end reads (`set` -1: an in-entry).
    struct RowLink {
        int set = -1, from = -1, to = -1;
        Colour weight{};
        // An in-entry of an end that names no unknown of `incident`: it reads CellSource::met as well.
        bool met = false;
    };

    // The links from one cell in the solve (`sender`, its place in Region::cells).
    struct SenderLinks {
        int sender = -1;
        std::vector<LookLink> looks;
        bool passes = false;  // whether any of them takes z
        std::vector<RowLink> rows;
        // The rows on CellSource::incident (LineEnd::laid).
        std::vector<RowLink> laid;
    };

    // By receiving cell, in the order of Region::cells: its senders in that order.
    std::vector<std::vector<SenderLinks>> links_of(const std::vector<const Asset*>& assets, const Region& region);

    // The links in their order again, one for all that lead from one unknown to another.
    void gather(SenderLinks* links);

}  // namespace bolt::gaze
