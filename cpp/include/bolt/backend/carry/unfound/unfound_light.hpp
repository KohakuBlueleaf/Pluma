// The light no line of a read finds (carry/unfound/unfound.hpp), made from the sources without extent alone: no light
// of the solve is in it, and the solve takes nothing from it (docs/read_halves.md 3a).
#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/unfound/unfound.hpp"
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
        // How a line leaves that point where it lies on a surface (EmitterGroup::leaving); else it starts inside.
        std::optional<Line> leaves;
        // The part of a lamp that the point stands for, as two edges of a parallelogram (0: a source without extent).
        std::array<Vec3, 2> part{};
        // Which of the points of its piece it starts at; of a source without extent, which of its sheets it is.
        int point = 0;
        // The lines take one line of a narrow lobe where they first come to an event, and end at the next; else they
        // take its sharp turns. `share`, in [0, 1), says which of the event's lines of lobes it is, and stands for all
        // of them with others drawn evenly; `numbers`: the two of the line, or the shift of the lattice where the cell
        // gives the lobe as one (Handle::shift). (turned_light alone.)
        struct LobeLine {
            Real share = 0.0;
            Vec2 numbers{};
            // The sheets of the pair share the lobe: how wide the part is that a line of it stands for, over all.
            Real part = 1.0;
        };
        std::optional<LobeLine> lobe;
        // How often a cell of it may be divided into its quarters (turned_light alone does).
        int levels = 0;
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
