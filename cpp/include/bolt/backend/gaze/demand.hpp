// Demand goes back and the region grows (docs/gaze.md 4, 6).
#pragma once

#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>

#include "bolt/backend/gaze/instrument.hpp"
#include "bolt/backend/gaze/look.hpp"
#include "bolt/backend/gaze/transposed.hpp"

namespace bolt::gaze {

    // What the waves ask of the world: a cell's operator, called from several threads at once, and what the
    // in-entries that look out in one wave see.
    struct Transport {
        std::function<const Asset&(int cell)> asset;
        std::function<std::vector<std::vector<Relation>>(const std::vector<Looking>& looks)> look_out;
    };

    struct AtCut;

    // What one wave of demand did: the cells it went over, those that joined, the faces asked, how often a cell began
    // again; whether anything of the region changed; the price after it.
    struct DemandWave {
        int moved = 0, joined = 0, asked = 0;
        long begun_again = 0;
        bool changed = false;
        Real price = 0;
        // Of the shortest window that proves something: its length, its r, and H with its bound. 0, infinite and -1:
        // none does, or the wave did not ask.
        int window = 0;
        Real ratio = std::numeric_limits<Real>::infinity(), held = -1;
        long multiply_adds = 0;
    };

    // What the first of the waves that change nothing of the region any more begins with: by cell what comes to it in
    // that wave and what it holds with that, even inside every block; of a cell not in the solve only D of the whole.
    struct WavesFrom {
        struct OfCell {
            bool joined = false, opens = false;
            CellDemand coming, demand;
            Colour brought{}, whole{};
            // What a closed node with lamps costs those who see it in part, beside its demand (section 13).
            Real in_part = 0;
        };
        int wave = -1;
        Real price = 0;
        std::map<int, OfCell> cells;
    };

    struct Region {
        // The cells in the solve, in the order they joined, and the wave each joined in.
        std::vector<int> cells;
        std::map<int, int> joined;
        // The cells where a line of the measurement has a broad event.
        std::set<int> seen;
        // The faces asked, and what each of their in-entries sees.
        std::set<Face> asked;
        std::map<Port, Relation> relations;
        // By cell with merged pieces: by in-entry the first of its group, under which the group's relation stands; -1
        // for an entry by itself (docs/gaze.md 13).
        std::map<int, std::vector<int>> first_of_group;
        // By cell in the solve what stands of its unknowns, where the operator is taken by blocks; empty: every
        // unknown. Such a region has no demand of the cells that are not in the solve.
        std::map<int, std::shared_ptr<const AtCut>> cuts;
        // The faces with merged pieces, and those asked that a row of the measurement names, which have none.
        std::size_t merged_faces = 0, named_faces = 0;
        // The faces of cells in the solve that received demand and were not asked, with D(face).
        std::map<Face, Real> stopped;
        // The demand of every cell that received any, in the solve or not (then it is held).
        std::map<int, CellDemand> demand;
        int waves = 0;
        // The last wave that released demand held from an earlier one: the comparison of section 6 begins there.
        int fixed_since = 0;
        // By wave: the r of section 6 of the shortest window that proves something; infinite where none does.
        std::vector<Real> ratios;
        // By wave, of a region told apart by the rule of section 13; and with GazeCounts::keep_waves the state from
        // which the last ones go.
        std::vector<DemandWave> by_wave;
        std::shared_ptr<const WavesFrom> from;
        // The bound of what was still on its way when the waves ended: the largest D of a face and
        // of a cell not in the solve, with R (section 6) in the place of the demand.
        Real rest = 0;
        // H and B of section 6, in beams; the price it ended at.
        Real held = 0, reads = 0, price = 0;
        LookCounts looks;
        long multiply_adds = 0;
        // How often a cell began again with other blocks, and the rows taken back because something was told apart
        // (section 13).
        long begun_again = 0, taken_back = 0;
        // The nodes the waves opened: for their demand, and for lamps in them that are seen in part or from near; and
        // every cell that a look or the camera came to.
        std::vector<int> opened_by_demand, opened_by_lamps, reached;
        // Where the region was handed over while the waves went on (StandsStill): the rows it had then that stand no
        // more, and whether a node has opened since, so that the world is another.
        std::vector<Port> gone_since;
        bool opened_since = false;

        // The entry under which the relation of an in-entry stands, whether that is a group's, and the relation (null:
        // it has none).
        Port row_of(Port in) const;
        bool merged(Port in) const;
        const Relation* relation_of(Port in) const;
    };

    // Throws std::runtime_error, with the last ratios, where the waves do not end within
    // `counts.max_waves`. `Region::looks` is filled where the transport is a world's.
    Region find_region(const Transport& transport, const Measurement& measurement, const GazeCounts& counts);
    Region find_region(World& world, const Measurement& measurement, const GazeCounts& counts);

    // Called once, after the first counts.still_waves waves in a row that left the region as it was, with the region as
    // it stands (its cells, faces, relations and demand, and the wave it is of); the waves go on from there. The
    // relations are handed over, and the region that find_region returns has only those made later.
    using StandsStill = std::function<void(Region&& region)>;
    Region find_region(const Transport& transport, const Measurement& measurement, const GazeCounts& counts,
                       const StandsStill& stands_still);
    Region find_region(World& world, const Measurement& measurement, const GazeCounts& counts,
                       const StandsStill& stands_still);

}  // namespace bolt::gaze
