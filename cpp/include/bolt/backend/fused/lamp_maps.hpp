// The maps of the lamps that a read takes each for itself (docs/gaze.md 8, "The lamps' maps"): for which lamps, how
// many, and the maps. One frame's; whoever makes the frame says how often a lamp's light is taken.
#pragma once

#include <map>
#include <string>
#include <vector>

#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/lamp/lamp_side.hpp"
#include "bolt/backend/read/inputs.hpp"

namespace bolt::fused {

    // The most maps a side of a lamp's piece (0: no maps), the most lattice points for a line they take the place of,
    // and the key of the maps' numbers.
    struct MapCounts {
        int side = 0;
        Real price = 0;
        std::uint64_t stream = 0;
    };

    class LampMaps {
    public:
        // Chooses the lamps among `lamps`, each event of theirs standing for `lines` lines of the picture. `cells`: the
        // cells the read is given, by number; those of the lamps with maps are changed for copies with the maps'
        // points, which this holds and which `carrier` below has to be made of.
        LampMaps(const std::vector<gaze::OwnLamp>& lamps, Real lines, const PieceScale& pieces, const MapCounts& counts,
                 std::vector<const UnifiedCell*>* cells);
        LampMaps(const LampMaps&) = delete;
        LampMaps& operator=(const LampMaps&) = delete;

        void make(const Carrier& carrier);
        std::vector<ReadLightMap> given() const;
        std::size_t count() const { return maps_.size(); }
        long lattice_points() const { return made_.lattice_points; }
        // How many maps for how many lamps, as text; `taken`: the lamps the solve took.
        std::string report(std::size_t taken) const;

    private:
        const PieceScale pieces_;
        const MapCounts counts_;
        std::vector<UnifiedCell> lamps_;
        std::vector<int> cells_;
        // By count a side: how many lamps have it.
        std::map<int, int> sides_;
        std::vector<LampSide::LightMap> maps_;
        PencilCounts made_;
    };

}  // namespace bolt::fused
