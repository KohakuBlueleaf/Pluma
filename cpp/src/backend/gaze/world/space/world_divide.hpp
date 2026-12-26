// The division of a piece among those it meets first (docs/gaze.md 4), by the empty space's own `land`.
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <shared_mutex>
#include <vector>

#include "bolt/backend/empty/table.hpp"
#include "bolt/backend/gaze/world.hpp"
#include "../asset/world_entries.hpp"

namespace bolt::gaze {

    // The faces of the cells met so far as one Interface, which `land` reads: it grows by a cell when a piece
    // first may meet it (its region and faces) and by the cell's pieces when a piece does meet it. Only what
    // `land` reads is filled: regions, grids, pieces, and two parts, one exposed and one shared, that stand for
    // all.
    class FacesMet {
    public:
        FacesMet();
        World::Division divide(const Carrier& carrier, int cell, int piece, Vec3 d, const std::vector<int>& may_meet,
                               const std::function<const CutCell&(int)>& cut);

    private:
        struct Slot {
            int number = -1, first_piece = -1;  // first_piece -1: no pieces yet
        };
        void add_region(const UnifiedCell& cell, int c);
        void add_pieces(const CutCell& cut, int c);
        // The faces of the cells listed, in one order.
        std::vector<FaceRef> faces_of(const std::vector<int>& cells) const;
        std::vector<int> without_pieces(const std::vector<int>& cells) const;

        std::shared_mutex mutex_;
        Interface faces_;
        std::map<int, Slot> slots_;
        std::vector<int> cell_of_;
        std::unique_ptr<ReceiverIndex> index_;
    };

}  // namespace bolt::gaze
