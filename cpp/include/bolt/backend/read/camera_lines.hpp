// The lines a pinhole camera asks (docs/read_halves.md 2, 1 to 3): a regular lattice of positions in each pixel, the
// first meeting of each by the camera's map (docs/implementation.md 7.2), and what is proven of the sky there (7.3).
#pragma once

#include <functional>
#include <vector>

#include "bolt/backend/carry/camera.hpp"
#include "bolt/backend/pencil/regions.hpp"
#include "bolt/backend/pencil/visibility_map.hpp"
#include "bolt/backend/read/pixel_cut.hpp"
#include "bolt/backend/read/reader.hpp"

namespace bolt {

    // A cell of the carrier, by its number, as the line will ask it; empty: the carrier's own.
    using CellAsked = std::function<const UnifiedCell&(int cell)>;

    // The first meeting of the line of lattice point `p` of the camera's map: from `o` along `d`. The place where it
    // enters is in the frame of the cell that is asked next: in a copy of the cell that differs by rounding, a line at
    // an edge would start beside the surface that it met.
    FirstMeeting meeting_of(const Carrier& carrier, const PencilMap& map, const std::vector<int>& field_only,
                            const std::vector<RegionEntry>& entries, int p, Vec3 o, Vec3 d,
                            const CellAsked& asked = {});

    class CameraLines {
        const Carrier& carrier_;
        const PencilMap& map_;

    public:
        // `lattice` x `lattice` lines a pixel. Makes the camera's `map` by `mode`; it and the carrier must
        // outlive the lines.
        CameraLines(const Carrier& carrier, const CarryCamera& camera, int lattice, PencilMode mode, PencilMap& map,
                    PencilCounts& counts);

        // Proves the sky's beams in bulk for the lines' first events (7.3); once, before the lines are read.
        void prove_sky(const Reader& reader, ReadStats* stats);

        // Of line q = row x width + column of the lattice of all lines.
        FirstMeeting first_meeting(int q, const CellAsked& asked = {}) const;

        // The camera at `lattice` times the pixels: its pixel centres are the lines.
        CarryCamera fine;
        // Where the lines enter the regions (by raster), and the cells that give their field only (by lines).
        std::vector<RegionEntry> entries;
        std::vector<int> field_only;
        Reader::SkyFirstEvents sky;
        // What cuts a line's pixel.
        PixelCutter cutter;
    };

}  // namespace bolt
