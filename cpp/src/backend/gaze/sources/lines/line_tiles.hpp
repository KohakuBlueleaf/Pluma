// The tiles that the lines of one part of a source stand for, and how a round of lines says where the next goes
// (docs/gaze.md 7).
#pragma once

#include <cstddef>
#include <vector>

#include "pencil_sheet.hpp"

namespace bolt::gaze {

    // A line's share of its part: a tile of the sheet, or a box of the unit square of places by the unit square of
    // directions.
    struct LineTile {
        SheetTile place, turn;
        bool on_sheet = true;

        Real share() const;
        // Makes it the tile that `quarters` made it of; false: it is the whole.
        bool widen();
        // Whether another tile of the same division lies in it.
        bool holds(const LineTile& other) const;
    };

    // With no sheet the places and the directions are divided in turn, the larger share first.
    std::vector<LineTile> quarters(const LineTile& tile);
    std::vector<LineTile> quarters_of_all(const std::vector<LineTile>& tiles);

    // What a line found: what its light is worth, and whether some of it lies after a sharp turn.
    struct LineFound {
        Real value = 0;
        bool turned = false;
    };

    // What the lines of the first round found, of all sources together.
    class FirstRound {
    public:
        FirstRound() = default;
        explicit FirstRound(const std::vector<std::vector<LineFound>>& found);
        // The light a line has in the mean, and that of all of them.
        Real even() const { return all_ / static_cast<Real>(count_); }
        Real whole() const { return all_; }
        // The same as the others tell it, without a line of that value; infinite where it is alone.
        Real even_without(Real value) const;
        Real whole_without(Real value) const { return static_cast<Real>(count_) * even_without(value); }

    private:
        Real all_ = 0;
        std::size_t count_ = 0;
    };

    struct NextRound {
        // By tile of this round, what its own line counts.
        std::vector<Real> counts;
        // The tiles of the next round, in the order of their division, and what their estimates count.
        std::vector<LineTile> tiles;
        std::vector<Real> weights;
        long divided = 0;
    };
    // `tiles` in the order of their division, `weights` what the estimate of each counts, `found` by tile. A tile may
    // hold `most_share` of the light of all lines, or more where the lines about it agree, and an even share of it
    // where some lies after a sharp turn. `is_first`: `found` is a part of `first`.
    NextRound next_round(const std::vector<LineTile>& tiles, const std::vector<Real>& weights,
                         const std::vector<LineFound>& found, const FirstRound& first, bool is_first, Real most_share);

}  // namespace bolt::gaze
