// The sources drive the solve (docs/gaze.md 7).
#pragma once

#include <array>
#include <functional>
#include <string>

#include "bolt/backend/gaze/sources.hpp"

namespace bolt::gaze {

    // The light on a cell in the solve, by its own numbering: x on the in-entries, y (reflected light
    // only) and z on the out-entries (section 2), p by private set. The emission is added when the light
    // is handed to the read. An unknown that no light reached is exactly zero.
    struct CellLight {
        std::vector<Colour> in, out, through;
        std::vector<std::vector<Colour>> sets;
        // With GazeCounts::history: x by its history (docs/gaze.md 11).
        std::array<std::vector<Colour>, SOLVED> apart;
    };

    // What one wave changed: the cells that worked in it, and the unknowns that got light.
    struct WaveCount {
        int cells = 0;
        long unknowns = 0;
        // Of them those to which it brought more than `solve_stop` of the light they have.
        long changing = 0;
        // Of the windows of section 6 that ended with this wave the one with the least bound: its length in
        // waves and its largest ratio to the one before it. 0 and -1: none had a ratio below 1.
        Real ratio = -1;
        int window = 0;
        // The unknowns closed after it, the multiply-adds, and the bound of what is left out (Light::rest).
        long closed = 0, multiply_adds = 0;
        Real rest = 0;
    };

    struct Light {
        // The cells that light reached: one of the solve that is not here was never touched.
        std::map<int, CellLight> cells;
        // Of them those whose light is by the blocks that stand, not by unknown (docs/gaze.md 13): an unknown asks its
        // block (light_on, CellSolution).
        std::map<int, std::shared_ptr<const AtCut>> blocks;
        int waves = 0;
        std::vector<WaveCount> by_wave;
        // The bound of what is left out of an unknown, over the light it has: the largest of all.
        Real rest = 0;
        long multiply_adds = 0, unknowns_touched = 0;
    };

    // The light on a cell by its unknowns; empty vectors where none reached it.
    CellLight light_on(const Asset& asset, const Light& light, int cell);

    // By wave, as text: the unknowns still changing, in percent of all that light reached.
    std::string still_changing(const Light& light);

    // The assets of the cells in the solve, called before the waves and from one thread.
    using AssetOf = std::function<const Asset&(int cell)>;

    // Throws std::runtime_error, with the least ratio, where the waves do not end within `max_waves`. `history`:
    // whether the light is kept apart by its history (then `sources` hold it too).
    Light drive(const AssetOf& asset_of, const Region& region, const Sources& sources, int max_waves,
                bool history = false);
    Light drive(World& world, const Region& region, const Sources& sources, const GazeCounts& counts);

}  // namespace bolt::gaze
