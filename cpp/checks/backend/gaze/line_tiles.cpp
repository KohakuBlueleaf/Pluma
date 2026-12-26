// The rounds of lines of a source without extent (docs/gaze.md 7) on a density that is known: one bright square on a dark
// sheet, larger and smaller than a tile, whose light turned or did not, and the same for lines with a place and a
// direction; and a lit sheet, even or with one thin dark strip. The light of all rounds is right in the mean, and none is counted twice: the weights of all lines that
// stand for one place add up to one.
#include "../../../src/backend/gaze/sources/lines/line_tiles.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

#include "bolt/core/keyed.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int LEVELS = 4, STREAMS = 4000;
    constexpr Real STANDARD_ERRORS = 4, DARK = 0.002;

    struct Case {
        const char* name;
        // The bright square, its side in tiles of the first round; of a lit sheet the dark strip, its width.
        Real side;
        bool on_sheet, turned;
        // What a tile may hold of the whole; the scatter there is to be against that of the first round alone, and the
        // lines against its lines.
        Real most_share, scatter, lines = std::numeric_limits<Real>::infinity();
        bool lit = false;
    };

    // The sum of all rounds over the light there is, and that of the first round alone.
    struct Sums {
        Real all = 0, first = 0, weight = 0;
        std::size_t lines = 0;
    };

    Sums one_stream(const Case& c, std::uint64_t stream) {
        const Vec2 lo{0.23, 0.41};
        const Real side = c.side / (1 << LEVELS);
        const auto density = [&](Vec2 x) {
            if (c.lit) {
                return x.x >= lo.x && x.x < lo.x + side ? DARK : Real(1);
            }
            return x.x >= lo.x && x.x < lo.x + side && x.y >= lo.y && x.y < lo.y + side ? Real(1) : DARK;
        };
        // With a direction the light also falls off over it, to 1 in the mean.
        const auto by_turn = [&](Vec2 v) { return c.on_sheet ? Real(1) : 2 * v.x; };
        const Real light = c.lit ? 1 - (1 - DARK) * side : DARK + (1 - DARK) * side * side;

        std::vector<LineTile> tiles{{{}, {}, c.on_sheet}};
        for (int level = 0; level < LEVELS; ++level) {
            tiles = quarters_of_all(tiles);
        }
        std::vector<Real> weights(tiles.size(), 1);
        FirstRound first;
        Sums out;
        for (std::uint64_t round = 0; !tiles.empty(); ++round) {
            std::vector<LineFound> found(tiles.size());
            for (std::size_t k = 0; k < tiles.size(); ++k) {
                const auto u = [&](int draw) { return keyed_uniform(stream, round, k, draw); };
                const Real f = density(tiles[k].place.at({u(0), u(1)})) * by_turn(tiles[k].turn.at({u(2), u(3)}));
                found[k] = {f * tiles[k].share(), c.turned && f > DARK * 2};
            }
            if (round == 0) {
                first = FirstRound({found});
                out.first = first.whole() / light;
            }
            const NextRound next = next_round(tiles, weights, found, first, round == 0, c.most_share);
            for (std::size_t k = 0; k < tiles.size(); ++k) {
                out.all += next.counts[k] * found[k].value / light;
                out.weight += next.counts[k] * tiles[k].share();
            }
            out.lines += tiles.size();
            tiles = next.tiles;
            weights = next.weights;
        }
        return out;
    }

    struct Moments {
        Real sum = 0, squares = 0;
        void add(Real x) {
            sum += x;
            squares += x * x;
        }
        Real mean() const { return sum / STREAMS; }
        Real scatter() const { return std::sqrt(std::max(Real(0), squares / STREAMS - mean() * mean())); }
    };

    bool holds(const Case& c) {
        Moments all, first;
        Real weight_off = 0, lines = 0;
        for (int stream = 0; stream < STREAMS; ++stream) {
            const Sums s = one_stream(c, static_cast<std::uint64_t>(stream));
            all.add(s.all);
            first.add(s.first);
            weight_off = std::max(weight_off, std::abs(s.weight - 1));
            lines += static_cast<Real>(s.lines) / STREAMS;
        }
        const Real allowed = STANDARD_ERRORS * all.scatter() / std::sqrt(Real(STREAMS));
        const bool ok = std::abs(all.mean() - 1) <= allowed && all.scatter() <= c.scatter * first.scatter() &&
                        lines <= c.lines * static_cast<Real>(1 << (2 * LEVELS)) &&
                        weight_off <= std::sqrt(std::numeric_limits<Real>::epsilon());
        std::printf("%-44s mean %.4f (within %.4f of 1), scatter %.3f, of the first round alone %.3f, lines %.0f, "
                    "weights off by %.1e%s\n",
                    c.name, all.mean(), allowed, all.scatter(), first.scatter(), lines, weight_off, ok ? "" : "  FAILS");
        return ok;
    }

}  // namespace

int main() {
    constexpr Real NEVER = std::numeric_limits<Real>::infinity();
    // A spot far smaller than a tile is seen by its own line only: there the scatter stays what it is.
    const Case cases[] = {
        {"a spot over six tiles", 2.45, true, false, 0.01, 0.8},
        {"a spot over six tiles, after a turn", 2.45, true, true, NEVER, 0.9},
        {"after a turn, and by its share", 2.45, true, true, 0.01, 0.8},
        {"a spot over a third of a tile", 0.577, true, false, 0.01, 1.2},
        {"a spot over a thirtieth of a tile", 0.18, true, false, 0.01, 1.2},
        {"a spot over six tiles, with directions", 2.45, false, false, 0.01, 1},
        {"a sheet lit evenly", 0, true, false, 0.001, 1, 1, true},
        {"a lit sheet, a dark strip over two tiles", 2.45, true, false, 0.001, 0.8, 4, true},
        {"a lit sheet, a dark strip of half a tile", 0.5, true, false, 0.0005, 0.8, 4, true},
        {"a lit sheet, a dark strip of a tenth", 0.1, true, false, 0.0005, 1, 4, true},
    };
    bool ok = true;
    for (const Case& c : cases) {
        ok = holds(c) && ok;
    }
    return ok ? 0 : 1;
}
