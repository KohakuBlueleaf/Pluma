// The front half's reading of the light (docs/read_halves.md, FRONT B): the solved field at the places a record
// names, through the reconstruction, and the sum (R) of a camera line. It asks no world.
#pragma once

#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "bolt/backend/read/front/control.hpp"
#include "bolt/backend/read/front/record.hpp"
#include "bolt/backend/read/camera/line_answer.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/backend/read/reconstruct.hpp"

namespace bolt::front {

    // What stands of the light when a record is read (ReadInputs has the same). Each must outlive the reading.
    struct LightInputs {
        const AssembledScene* scene = nullptr;
        const FieldSolution* solution = nullptr;
        // By cell what the solution holds of it, null: all; and for the cells it holds in part, what nothing asked for.
        const std::vector<char>* known = nullptr;
        const FieldSolution* unanswered = nullptr;
        // What the continued lines cannot find, for the rows that ask for it; null: no row may.
        const Unfound* unfound = nullptr;
    };

    class Light {
    public:
        // `cells`: read here only, for what names and carries the unknowns (the products' names, the faces); they may
        // go afterwards.
        Light(const Carrier& cells, const LightInputs& inputs, const ReadOptions& options);

        // `control`: null, every continued line is taken as it was followed.
        LineAnswer read(const Record& record, std::size_t line, const Control* control, ReadStats& stats) const;

        // One step of a record, but a crossing or Flight's: its light for a run of that share. What is beside it (the
        // tally, the paths) goes to `out`.
        Colour take(const Record& record, const Step& step, Real share, LineAnswer& out, ReadStats& stats) const;
        // The light of a row of the solution, per unit share, and nothing beside it.
        Colour of_row(const Record& record, const Row& row, ReadStats& stats) const;

    private:
        // A named product: its values (null: the solution has none), and whether it is the arrival at the patches.
        struct Product {
            const std::vector<Colour>* values = nullptr;
            bool arrival = false;
        };
        struct Cell {
            CellGeometry geometry;
            // Of the solution, of what was not answered (a cell held in part), and of what no line can find.
            std::vector<Product> products, open, unfound;
            std::unique_ptr<EntryLocator> locator;
            // Made for the first row that asks for it (reconstruction()).
            mutable std::once_flag once;
            mutable std::unique_ptr<const Reconstruction> built;
        };
        // The value of a row, what the reconstruction changed in it, its range, and its weight on arrivals.
        struct RowValue {
            Colour field{}, delta{}, span{}, arrival_weight{};
        };
        char held(int cell) const {
            return in_.known == nullptr ? ReadInputs::KNOWN : (*in_.known)[static_cast<std::size_t>(cell)];
        }
        // On `field`, the solution or what it did not answer, whose products are `products`.
        RowValue row(const Record& record, const Row& row, const FieldSolution& field,
                     const std::vector<Product>& products, ReadStats& stats) const;
        // The light that leaves the face, times `scale`; false: no entry holds the place.
        bool face(const Face& face, const FieldSolution& field, Colour scale, Colour* value, LookupTally* tally) const;
        Colour radiance(const FieldSolution& field, std::size_t cell, bool in, int local) const;
        const Reconstruction& reconstruction(std::size_t cell) const;

        LightInputs in_;
        const AssembledScene& scene_;
        bool reconstruct_;
        Reconstruction::EdgeMode edge_;
        std::vector<Cell> cells_;
    };

}  // namespace bolt::front
