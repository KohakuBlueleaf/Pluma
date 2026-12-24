// The faces that the sources light, and the lamps near a piece of them (docs/gaze.md 7): of a near lamp the
// look brings the light that meets no other region before, of every other lamp connections do.
#pragma once

#include <map>
#include <set>
#include <vector>

#include "bolt/backend/gaze/demand.hpp"

namespace bolt::gaze {

    // A position piece of a face with any demand.
    struct LitPiece {
        int piece = -1;
        // D of section 4 for this piece alone, the largest channel.
        Real demand = 0;
        // Those near it, or near the block it stands in (docs/gaze.md 13), whose row brings them.
        std::set<int> near;
    };

    struct LitFace {
        Face face;
        bool asked = false;
        Real demand = 0;  // D(face)
        std::vector<LitPiece> pieces;
        // The lamps' cells that a look from the face met first or that a line of it met without a turn.
        std::set<int> seen;
    };

    class NearLamps {
    public:
        NearLamps(World& world, const Region& region, const GazeCounts& counts);

        // The faces of the cells in the solve that have any demand, by cell and face.
        const std::vector<LitFace>& faces() const { return faces_; }
        // Whether the lamp's cell is near the piece of the in-entry, or its block.
        bool near(Port in, int lamp) const;

    private:
        void find_seen(const Region& region);

        World& world_;
        std::vector<LitFace> faces_;
        // By cell and piece, where there is any.
        std::map<std::pair<int, int>, std::set<int>> near_;
    };

}  // namespace bolt::gaze
