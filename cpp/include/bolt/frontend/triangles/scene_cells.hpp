// The scene's regions as the cells the assembly takes (docs/implementation/unified_cell.md 5.1): each
// region with its own counts, its blocked set, its in-plane footprint and its cuts, placed in the world as the scene
// gives it.
#pragma once

#include <vector>

#include "bolt/backend/interface/interface.hpp"
#include "bolt/scene/types.hpp"

namespace bolt {

    // A cell's counts given by the run: {n, K}; 0 takes the next source.
    struct CellCounts {
        int n = 0, K = 0;
    };

    // One AssemblyCell a region of the scene, in the identity placement. A cell's counts:
    // the run's override for it if set, else the region's own if set, else the run's
    // defaults n and K.
    std::vector<AssemblyCell> assembly_cells(const Scene& scene, int n, int K,
                                             const std::vector<CellCounts>& counts = {});

    // The scene's interface: assembly_cells put together with the raster of the cuts; the interface's defaults n and K
    // are the run's.
    Interface build_interface(const Scene& scene, int n, int K, int cut_side,
                              const std::vector<CellCounts>& counts = {});

}  // namespace bolt
