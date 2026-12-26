// Light that no line of a read finds (carry/unfound/unfound.hpp) where it lands: a line, or a beam between four lines
// that went the same way, laid over the patches it covers; and the record made of what was laid.
#pragma once

#include <array>
#include <memory>
#include <utility>
#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/unfound/unfound.hpp"
#include "bolt/backend/solve/solution.hpp"

namespace bolt {

    // What was laid, in its order; a caller with several threads joins their parts.
    struct UnfoundDeposits {
        // By unknown: what a row laid after the response, what arrived before it, and what crossed an in-entry.
        std::vector<std::pair<int, Colour>> laid, incident, entered;
        // An arrival at a side held by direction squares; `irradiance` across the beam, the patch's mean, of this line
        // alone.
        struct Arrival {
            int cell = -1, patch = -1;
            ArrivalPlace place;
            // The point it arrives at (world).
            Vec3 at{};
            Colour irradiance{};
        };
        std::vector<Arrival> arrivals;
        long long answers = 0;  // the cells asked for it

        void append(UnfoundDeposits&& other);
        bool empty() const { return laid.empty() && incident.empty() && entered.empty() && arrivals.empty(); }
    };

    // A line of light at an event: the line as its cell was asked, what the cell answered, and in the world the point,
    // the direction it came by, the share of its light it still carries and where that comes from.
    struct LightAt {
        int cell = -1;
        Line line;
        Answer answer;
        Vec3 point{}, direction{};
        Colour weight{};
        ArrivalPlace place;
    };

    // Whether four lines, the corners of a beam in their order round it, met one surface: near one plane, facing one
    // side, and not folded over.
    bool one_surface(const Carrier& carrier, const std::array<LightAt, 4>& corners);

    // Lays the light `power` of a line, or of a beam over the quad between its corners, at as many points as resolve
    // the patches it covers, each with its part of the beam. A cell with no unknowns in the numbering takes nothing.
    void lay_line(const Carrier& carrier, const EntryNumbering& numbering, const LightAt& line, Colour power,
                  UnfoundDeposits* out);
    void lay_beam(const Carrier& carrier, const EntryNumbering& numbering, const std::array<LightAt, 4>& corners,
                  Colour power, UnfoundDeposits* out);

    // The record of what was laid: arrivals at a patch are kept apart by `directions` x `directions` cells on each face
    // of a cube. `solution`: its form alone is read, the sizes and the products' names. Null where nothing was laid.
    std::unique_ptr<Unfound> unfound_of(const Carrier& carrier, const AssembledScene& scene,
                                        const FieldSolution& solution, const UnfoundDeposits& deposits, int directions);
    // Its two parts: where the light comes from, with its strength, which needs no solution (null where nothing was
    // laid); and the same light by unknown and product, in the form of a solution.
    std::unique_ptr<Unfound> unfound_places(std::size_t cells, const UnfoundDeposits& deposits, int directions);
    void give_unfound_field(const Carrier& carrier, const AssembledScene& scene, const FieldSolution& solution,
                            const UnfoundDeposits& deposits, Unfound* unfound);

}  // namespace bolt
