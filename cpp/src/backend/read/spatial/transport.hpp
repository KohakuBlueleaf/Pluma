#pragma once

#include "bolt/backend/read/reader.hpp"
#include "bolt/core/sum.hpp"
#include <map>
#include <span>
#include <tuple>
#include <vector>

namespace bolt {
    // A certified first meeting and the disjoint terms of its observation. No frontend handles survive the walk.
    struct SpatialSample {
        enum class Pilot { NONE, FIELD, MIXED };
        int cell = -1, surface = -1, side = 0, chart = -1;
        Vec3 local{};
        Pilot pilot = Pilot::NONE;
        bool branched = false, retry = false;
        Vec3 position{}, normal{};
        Colour reflectance{}, field{}, direct{}, continuation{};
        Colour result{};
        LookupTally tally{};

        auto key() const { return std::tuple{cell, surface, side}; }
        void decide(const SpatialSample& other);
    };

    // The step of a cell's nodes in world units, independent of the visible extent and the samples: the longest side of
    // a grid cell of its faces.
    Real node_spacing(const UnifiedCell& cell);
    // The surface at x that a line of a pinhole camera stands for, up to the factor that all its lines share; 0: it is
    // seen edge on, or lies behind.
    Real surface_of_line(Vec3 x, Vec3 normal, Vec3 eye, Vec3 forward);

    // Finish one repetition on the fine camera lattice. Mark rejected probes for a ray retry.
    void compose_mixed(const Reader&, const Carrier&, const CarryCamera&, std::span<SpatialSample>, ReadStats&);
    void compose_spatial(const Carrier&, const CarryCamera&, bool hybrid, std::span<SpatialSample>, ReadStats&);
}  // namespace bolt
