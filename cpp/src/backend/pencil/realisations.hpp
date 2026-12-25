// The two realisations of the map, each in its own file (visibility_map.hpp has the
// one that is called, make_map).
#pragma once

#include "bolt/backend/pencil/regions.hpp"

namespace bolt {

    // The map by the carrier's walk of every lattice line (lines.cpp).
    PencilMap map_by_lines(const Carrier& carrier, const Pencil& pencil, PencilCounts* counts, bool lamp_end);

    struct CameraRegions {
        const CarryCamera& camera;
        std::vector<RegionEntry>& entries;
        bool groups;  // whether the map keeps what overlaps each lattice cell, too
    };

    // Merge meetings at faces into the camera's hits, retaining the reader's entries separately. `met`: the cells whose
    // region the view meets.
    void raster_regions(const Carrier& carrier, const PencilView& view, const std::vector<int>& met,
                        CameraRegions& regions, std::vector<PencilHit>& hits, PencilCounts& counts);

    // The faces that the view's lines cross of the cells in `met` that carry light (face_crossings.cpp).
    PencilCrossings cross_faces(const Carrier& carrier, const PencilView& view, const std::vector<int>& met,
                                PencilCounts* counts);

    // The map by the rasterisation of the lent triangles, the cells that do not lend
    // answered by lines and merged (raster.cpp).
    PencilMap map_by_raster(const Carrier& carrier, const Pencil& pencil, PencilCounts* counts, bool lamp_end,
                            const PencilClip* clip = nullptr, PencilWork* work = nullptr,
                            CameraRegions* camera = nullptr);

}  // namespace bolt
