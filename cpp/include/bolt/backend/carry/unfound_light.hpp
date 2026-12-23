// The light no line of a read finds (carry/unfound.hpp), made from the sources without extent alone: no light of the
// solve is in it, and the solve takes nothing from it (docs/read_halves.md 3a).
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/unfound.hpp"
#include "bolt/backend/solve/solution.hpp"
#include "bolt/core/real.hpp"

namespace bolt {

    // A source without extent over one cell of the world, as a sheet: two coordinates, by which it says its lines, and
    // the cells of it whose light is followed.
    struct UnfoundSheet {
        struct Corner {
            Vec3 point, direction;  // world
        };
        struct Cell {
            Real a0 = 0.0, a1 = 0.0, b0 = 0.0, b1 = 0.0;
        };
        std::function<Corner(Real a, Real b)> corner;
        std::function<Colour(const Cell&)> power;
        // The lines are parallel and start outside the scene; else they start at one point, in the cell `origin_cell`
        // of the carrier (-1: in none).
        bool far = false;
        int origin_cell = -1;
        // Only light whose first event is in this cell of the carrier is followed. Every path has one such cell, so
        // the sheets of one source may overlap: nothing is laid twice.
        int turned_by = -1;
        // Of the numbers drawn for its cells, by their order.
        std::uint64_t key = 0;
        std::vector<Cell> cells;
    };

    struct UnfoundCounts {
        // A line that has lost its beam and carries less than this share of its lattice cell's light goes on by a draw
        // (carry/goes_on.hpp); a beam as in every other walk (WalkOptions::branch_target).
        Real branch_target = 0.0;
        // Arrivals at a patch are kept apart by `directions` x `directions` cells on each face of a cube.
        int directions = 0;
        // The most events and answers of a path.
        int max_events = 0, max_steps = 0;
    };

    struct UnfoundWork {
        // `singles`: the beams of one line.
        long long answers = 0, beams = 0, singles = 0;
        long arrivals = 0;
        // The cells the sheets were for (UnfoundSheet::turned_by), and those of them no line of any sheet met first.
        int turning = 0, unmet = 0;
    };

    // `solution`: its form alone is read, the sizes and the products' names. Null where there is no such light.
    std::unique_ptr<Unfound> unfound_light(const Carrier& carrier, const AssembledScene& scene,
                                           const FieldSolution& solution, const std::vector<UnfoundSheet>& sheets,
                                           const UnfoundCounts& counts, UnfoundWork* work = nullptr);

}  // namespace bolt
