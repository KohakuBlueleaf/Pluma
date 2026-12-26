#include "line_tiles.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "../../in_parallel.hpp"
#include "bolt/core/sum.hpp"

namespace bolt::gaze {

    namespace {

        // The tiles a thread decides on at once.
        constexpr std::size_t DECIDED = 256;
        // The squares round the smallest one with another line in it whose density is asked too (docs/gaze.md 7).
        constexpr int WIDER = 2;
        // A tile is divided into so many.
        constexpr int QUARTERS = 4;

        // What a tile is expected to hold by the lines of the others: in the smallest square of the division that holds
        // any, with whether their light turned, and the most by that square and the WIDER next: the light, and how far
        // the lines of a square lie apart, which is what a line there can be wrong by.
        struct Expected {
            Real near = 0, most = 0, spread = 0;
            bool turned = false;
        };

        // The tiles stand in the order of their division, so those of one square of it stand together.
        Expected beside(const std::vector<LineTile>& tiles, const std::vector<LineFound>& found, std::size_t k) {
            Expected out;
            Real value = 0, share = 0, squared = 0;
            bool turned = false;
            std::size_t begin = k, end = k + 1;
            const auto take = [&](std::size_t of) {
                value += found[of].value;
                turned = turned || found[of].turned;
                share += tiles[of].share();
                squared += found[of].value * (found[of].value / tiles[of].share());
            };
            const Real own = tiles[k].share();
            LineTile square = tiles[k];
            for (int squares = 0; squares <= WIDER && square.widen();) {
                while (begin > 0 && square.holds(tiles[begin - 1])) {
                    take(--begin);
                }
                while (end < tiles.size() && square.holds(tiles[end])) {
                    take(end++);
                }
                if (!(share > 0)) {
                    continue;
                }
                const Real here = value * (own / share);
                if (squares == 0) {
                    out.near = here;
                    out.turned = turned;
                }
                out.most = std::max(out.most, here);
                const Real mean = value / share;
                out.spread = std::max(out.spread, own * std::sqrt(std::max(squared / share - mean * mean, Real(0))));
                ++squares;
            }
            return out;
        }

    }  // namespace

    Real LineTile::share() const {
        const Real s = place.side * place.side;
        return on_sheet ? s : s * turn.side * turn.side;
    }

    bool LineTile::widen() {
        SheetTile& of = on_sheet || place.side < turn.side ? place : turn;
        if (!(of.side < 1)) {
            return false;
        }
        const Real side = 2 * of.side;
        of = {{side * std::floor(of.corner.x / side), side * std::floor(of.corner.y / side)}, side};
        return true;
    }

    bool LineTile::holds(const LineTile& other) const {
        const auto in = [](const SheetTile& t, const SheetTile& o) {
            return o.side <= t.side && o.corner.x >= t.corner.x && o.corner.x < t.corner.x + t.side &&
                   o.corner.y >= t.corner.y && o.corner.y < t.corner.y + t.side;
        };
        return in(place, other.place) && in(turn, other.turn);
    }

    std::vector<LineTile> quarters(const LineTile& tile) {
        const bool places = tile.on_sheet || tile.place.side >= tile.turn.side;
        std::vector<LineTile> out(QUARTERS, tile);
        for (int k = 0; k < QUARTERS; ++k) {
            SheetTile& of = places ? out[static_cast<std::size_t>(k)].place : out[static_cast<std::size_t>(k)].turn;
            of = {of.at({Real(k % 2) / 2, Real(k / 2) / 2}), of.side / 2};
        }
        return out;
    }

    std::vector<LineTile> quarters_of_all(const std::vector<LineTile>& tiles) {
        std::vector<LineTile> out;
        for (const LineTile& tile : tiles) {
            const std::vector<LineTile> parts = quarters(tile);
            out.insert(out.end(), parts.begin(), parts.end());
        }
        return out;
    }

    FirstRound::FirstRound(const std::vector<std::vector<LineFound>>& found) {
        CompensatedSum all;
        for (const std::vector<LineFound>& of : found) {
            for (const LineFound& f : of) {
                all.add(f.value);
                ++count_;
            }
        }
        all_ = all.value();
    }

    Real FirstRound::even_without(Real value) const {
        return count_ > 1 ? (all_ - value) / static_cast<Real>(count_ - 1) : std::numeric_limits<Real>::infinity();
    }

    NextRound next_round(const std::vector<LineTile>& tiles, const std::vector<Real>& weights,
                         const std::vector<LineFound>& found, const FirstRound& first, bool is_first, Real most_share) {
        std::vector<int> levels(tiles.size(), 0);
        in_parallel((tiles.size() + DECIDED - 1) / DECIDED, [&](std::size_t block) {
            for (std::size_t k = block * DECIDED; k < std::min(tiles.size(), (block + 1) * DECIDED); ++k) {
                const Real whole = is_first ? first.whole_without(found[k].value) : first.whole(),
                           even = is_first ? first.even_without(found[k].value) : first.even(),
                           most = most_share * whole;
                const Expected expected = beside(tiles, found, k);
                // (No tile holds more than there is.)
                for (Real left = std::min({expected.most, expected.spread, whole}); most > 0 && left > most;
                     left /= QUARTERS) {
                    ++levels[k];
                }
                if (even > 0 && expected.near > even && (expected.turned || !tiles[k].on_sheet)) {
                    levels[k] = std::max(levels[k], 1);
                }
            }
        });
        NextRound out;
        out.counts = weights;
        for (std::size_t k = 0; k < tiles.size(); ++k) {
            if (levels[k] == 0) {
                continue;
            }
            ++out.divided;
            std::vector<LineTile> parts{tiles[k]};
            for (int level = 0; level < levels[k]; ++level) {
                parts = quarters_of_all(parts);
            }
            // Two estimates of one light, joined by the numbers of their lines.
            const Real own = 1 / static_cast<Real>(parts.size() + 1);
            out.counts[k] = own * weights[k];
            out.tiles.insert(out.tiles.end(), parts.begin(), parts.end());
            out.weights.insert(out.weights.end(), parts.size(), (1 - own) * weights[k]);
        }
        return out;
    }

}  // namespace bolt::gaze
