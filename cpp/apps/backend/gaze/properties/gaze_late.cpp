// Property: what only the last waves let in (docs/gaze.md 4, 6, 7). The chains of chain_model.hpp give the demand that
// each side and each pane ends with. At a price just below such an end the side is asked, or the pane joins, by the
// last of the demand alone, many waves after its neighbours took part, and at a price just above it never is. So at a
// pair of prices about every end the region changes by one step of which the sums say what it is, and the light with
// it: light that was laid for the smaller region must be gone, and the light of the larger one there, once.
//
// The sources may begin before the region is found (GazeCounts::still_waves, key `still`); then what the last waves
// change is laid anew. Said for each run: the wave after which they began, and how many pieces were laid anew. A run in
// which they began after the last wave (still=100000) is the one to hold the others against.
//
// The ends are not listed by hand: from the highest price on, the largest demand that is held at a price is the next.
//
// window_late and screen_late are the same with a clear pane before the lamp (truth_cases.hpp). What the clear pane
// changes by joining is who brings the lamp's light, not how much there is. Its own end follows from no sum (it hangs
// on what the look finds and on the lines that made its table), so the price at which it joins is found by halving, for
// each stream, and the light held just above and just below. That light is found by points drawn on the lamp: the mean
// over `streams` streams is held, with its standard error.
//
// Usage: gaze_late CASE[,CASE...] [key=value ...], of chain_contact, chain_even, chain_slow, chain_rooms, spot_late,
// window_late, screen_late (which wants few points: look=2 points=1 tries=1, and a fine table: lp=8 ld=8)
//
// near: how far from the end the prices are, as shares of it, a list (1e-3,1e-6); streams (1; 8 with a clear pane).
//
// sky_late and sky_late_h: the same chain with nothing behind it but the sky, uniform or bright at the horizon.
//
// own_screen and own_late: the same before a lamp that sends its light by its own lines (truth_cases.hpp); the second
// has another pane beside the chain, lit by the same lines from the start, whose light is held at every price too.
//
// A pane that is simply clear never joins (window_late): the side before it finds what comes through by lines, and its
// demand goes with them past the pane. So the other cases take a screen, which few lines get through (docs/gaze.md 5).
//
// screen_open, screen_thin and screen_sky: a screen that some entries find a way through, one that hardly any does,
// and one with the sky behind it.
//
// spot_late: the last pane of a chain is lit from behind by a spot light, whose lines are aimed at the cells in the
// solve.
//
// And the keys of ../solve_keys.hpp but price and held.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../../common/arguments.hpp"
#include "../../../common/entry.hpp"
#include "../solve_keys.hpp"
#include "bolt/core/numerics.hpp"

using namespace bolt;
using namespace bolt::truth;

namespace {

    std::vector<std::string> split(const std::string& list) {
        std::vector<std::string> out;
        std::istringstream in(list);
        for (std::string item; std::getline(in, item, ',');) {
            out.push_back(item);
        }
        return out;
    }

    // What the sums say at a price.
    struct Said {
        ChainAnswer chain;
        // The panes whose light is held: the chain's, without the one that stands for a lamp behind a clear pane.
        int panes = 0;
        // The largest demand that is held at this price, and whose it is.
        Real next = 0.0;
        std::string whose = "none";
    };

    Said said_at(const TruthCase& c, Real beams, Real price) {
        const bool behind = !c.before_light.empty();
        Said s;
        s.chain = chain_answer(behind ? c.before_light : c.chain, c.straight, beams, price, c.before);
        const std::size_t n = (behind ? c.before_light : c.chain).size() - (behind ? 1 : 0);
        s.panes = std::min(s.chain.joined, static_cast<int>(n));
        const auto held = [&](Real demand, const std::string& name) {
            if (demand > s.next) {
                s.next = demand;
                s.whose = name;
            }
        };
        for (std::size_t p = 0; p < static_cast<std::size_t>(s.panes); ++p) {
            if (!s.chain.front_asked[p]) {
                held(s.chain.front_demand[p], c.names[p] + " front asked");
            }
            if (!s.chain.back_asked[p]) {
                held(s.chain.back_demand[p], c.names[p] + " back asked");
            }
        }
        if (static_cast<std::size_t>(s.panes) < n) {
            held(s.chain.demand[static_cast<std::size_t>(s.panes)],
                 c.names[static_cast<std::size_t>(s.panes)] + " joins");
        }
        return s;
    }

    // The mean light that leaves a side less what the sums say, as a share of it, its largest channel; by stream.
    struct Sides {
        std::map<std::pair<int, int>, std::vector<Colour>> found;
    };

    struct Solve {
        int in_solve = 0, waves = 0, last_joined = 0, sides_not_as_said = 0;
        // The wave in which the clear pane joined, or -1.
        int window = -1;
        std::string by;
        // The wave after which the sources began (-1: the last), and the pieces laid anew since.
        int begun = -1;
        long anew = 0;
    };

    Solve solve_one(const TruthCase& c, const SolveKeys& keys, int n, Real price, int stream, const Said& said,
                    gaze::AssetStore& store, Sides* sides, int* left_out) {
        gaze::GazeCounts g = keys.gaze(price);
        g.stream += static_cast<std::uint64_t>(1000 * stream);
        GazeSolved s(make_case(c.name, keys.cells(n), keys.count("rooms", "5")).cells, c.camera, keys.full().passage,
                     keys.full().cut_side, g, store);
        const gaze::Region& region = s.frame().region;
        Solve r;
        r.waves = region.waves;
        r.begun = s.frame().sources_begun_at;
        r.anew = s.frame().pieces_anew;
        const int panes = static_cast<int>(c.before_light.empty() ? c.chain.size() : c.before_light.size() - 1);
        for (const auto& [cell, wave] : region.joined) {
            r.in_solve += cell < panes ? 1 : 0;
            r.window = c.clear_pane && cell == panes ? wave : r.window;
            r.last_joined = std::max(r.last_joined, wave);
        }
        long lines = 0, field = 0;
        for (const auto& [port, relation] : region.relations) {
            lines += relation.by == gaze::Through::LINES ? 1 : 0;
            field += relation.by == gaze::Through::FIELD ? 1 : 0;
        }
        r.by = std::to_string(lines) + " by lines, " + std::to_string(field) + " in the field";
        for (int p = 0; p < std::min(said.panes, r.in_solve); ++p) {
            for (const int face : {PLUS_Z, MINUS_Z}) {
                const std::size_t at = static_cast<std::size_t>(p);
                const bool asked = face == PLUS_Z ? said.chain.front_asked[at] : said.chain.back_asked[at];
                r.sides_not_as_said += asked == (region.asked.count({p, face}) != 0) ? 0 : 1;
                sides->found[{p, face}].push_back(mean_leaving(s, p, face, left_out));
            }
        }
        for (const TruthCase::Beside& b : c.beside) {
            if (s.known(b.cell)) {
                sides->found[{b.cell, b.face}].push_back(mean_leaving(s, b.cell, b.face, left_out));
            }
        }
        return r;
    }

    // The largest difference of a side from the sums over the sides and channels, the mean over streams, and the
    // standard error of that one.
    void print_light(const TruthCase& c, const Said& said, const Sides& sides) {
        Real worst = 0.0, error = 0.0;
        std::string where = "-";
        for (const auto& [side, found] : sides.found) {
            const std::size_t p = static_cast<std::size_t>(side.first);
            Colour truth;
            if (p < static_cast<std::size_t>(said.panes)) {
                truth = side.second == PLUS_Z ? said.chain.front[p] : said.chain.back[p];
            }
            for (const TruthCase::Beside& b : c.beside) {
                truth = b.cell == side.first && b.face == side.second ? b.leaving : truth;
            }
            const Real t[3] = {truth.x, truth.y, truth.z};
            for (int channel = 0; channel < 3; ++channel) {
                const Real count = static_cast<Real>(found.size());
                Real mean = 0.0, square = 0.0;
                const auto share = [&](const Colour& f) {
                    return (channel == 0 ? f.x : channel == 1 ? f.y : f.z) / t[channel] - Real(1.0);
                };
                for (const Colour& f : found) {
                    mean += share(f) / count;
                }
                for (const Colour& f : found) {
                    square += (share(f) - mean) * (share(f) - mean);
                }
                if (std::fabs(mean) >= std::fabs(worst)) {
                    worst = mean;
                    error = found.size() > 1 ? std::sqrt(square / (count * (count - Real(1.0)))) : Real(0.0);
                    where = c.names[p] + (side.second == PLUS_Z ? " front" : " back");
                }
            }
        }
        std::printf(" | light over the sums - 1: %+.1e", static_cast<double>(worst));
        if (error > 0.0) {
            std::printf(" +- %.1e", static_cast<double>(error));
        }
        std::printf(" at most, on %s\n", where.c_str());
    }

    // The price at which the clear pane joins, by stream, and the light just above and just below it.
    void hold_clear_pane(const TruthCase& c, const SolveKeys& keys, int n, Real beams, int streams, Real near) {
        Sides above, below, unused;
        int found = 0, off = 0, left_out = 0;
        for (int stream = 0; stream < streams; ++stream) {
            // One store of assets for all prices of a stream.
            gaze::AssetStore store;
            const auto joined = [&](Real price) {
                return solve_one(c, keys, n, price, stream, said_at(c, beams, price), store, &unused, &left_out).window;
            };
            Real out = beams, in = beams * numerics().solve_stop;
            if (joined(out) >= 0 || joined(in) < 0) {
                std::printf("    stream %d: the clear pane %s at the price %.3g\n", stream,
                            joined(out) >= 0 ? "is in the solve" : "does not join",
                            static_cast<double>(joined(out) >= 0 ? out : in));
                continue;
            }
            while (out / in > Real(1.0) + near) {
                const Real middle = std::sqrt(out * in);
                (joined(middle) >= 0 ? in : out) = middle;
            }
            // The sides of A and B are the same on both sides of so narrow a gap, or it is said.
            const Said said = said_at(c, beams, in);
            const Solve before = solve_one(c, keys, n, out, stream, said_at(c, beams, out), store, &above, &left_out);
            const Solve after = solve_one(c, keys, n, in, stream, said, store, &below, &left_out);
            off += before.sides_not_as_said + after.sides_not_as_said;
            ++found;
            std::printf(
                "    stream %d: joins at %.9g, in wave %d of %d (the last other cell in wave %d), sources begun after "
                "wave %d, %ld pieces laid anew; entries before "
                "%s, after %s\n",
                stream, static_cast<double>(in), after.window, after.waves, before.last_joined, after.begun, after.anew,
                before.by.c_str(), after.by.c_str());
        }
        if (found == 0) {
            return;
        }
        std::printf("    sides not as the sums say: %d; pieces without demand, left out: %d\n    not in the solve", off,
                    left_out);
        print_light(c, said_at(c, beams, 0.0), above);
        std::printf("    in the solve    ");
        print_light(c, said_at(c, beams, 0.0), below);
        // The measure of it: the light of these sides if the lamp's came twice, or not at all.
        for (const Real times : {Real(2.0), Real(0.0)}) {
            TruthCase wrong;
            wrong.before_light = c.before_light;
            wrong.before = c.before;
            wrong.names = c.names;
            wrong.before_light.back().emit = times * wrong.before_light.back().emit;
            const Said is = said_at(c, beams, 0.0), would = said_at(wrong, beams, 0.0);
            std::printf("    with the lamp's light %s: pane A front %+.2f, pane B back %+.2f\n",
                        times > 0.0 ? "twice" : "gone",
                        static_cast<double>(would.chain.front[0].y / is.chain.front[0].y - 1.0),
                        static_cast<double>(would.chain.back[1].y / is.chain.back[1].y - 1.0));
        }
        // What the joining changes, stream by stream: the noise both have is not in it.
        for (const auto& [side, a] : above.found) {
            const std::vector<Colour>& b = below.found.at(side);
            Real mean = 0.0, square = 0.0, largest = 0.0;
            const Real count = static_cast<Real>(a.size());
            const auto change = [&](std::size_t i) { return b[i].y / a[i].y - Real(1.0); };
            for (std::size_t i = 0; i < a.size(); ++i) {
                mean += change(i) / count;
                largest = std::max(largest, std::fabs(change(i)));
            }
            for (std::size_t i = 0; i < a.size(); ++i) {
                square += (change(i) - mean) * (change(i) - mean);
            }
            std::printf(
                "    by joining, %s %s: %+.1e +- %.1e, in one stream at most %.1e\n",
                c.names[static_cast<std::size_t>(side.first)].c_str(), side.second == PLUS_Z ? "front" : "back",
                static_cast<double>(mean),
                static_cast<double>(count > 1.0 ? std::sqrt(square / (count * (count - Real(1.0)))) : Real(0.0)),
                static_cast<double>(largest));
        }
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    bolt::setup::Arguments taken;
    if (!bolt::setup::take_arguments(
            argc, argv, {"CASE[,CASE...] [key=value ...]", 1, solve_key_names({"near", "streams"})}, &taken)) {
        return 2;
    }
    if (taken.positional.size() != 1) {
        throw std::invalid_argument("a chain of truth_cases.hpp is needed");
    }
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    const SolveKeys keys(taken.keys);
    const int n = keys.count("n", "2");
    for (const std::string& name : split(taken.positional[0])) {
        TruthCase c = make_case(name, keys.cells(n), keys.count("rooms", "5"));
        if (c.chain.empty() && c.before_light.empty()) {
            throw std::invalid_argument(name + " is no chain: its region has no sums");
        }
        c.camera.width = keys.count("width", "48");
        c.camera.height = keys.count("height", "48");
        const int streams = keys.count("streams", c.clear_pane ? "8" : "1");
        // The beams are the instrument's, the same at every price.
        const Real beams = [&] {
            gaze::AssetStore store;
            GazeSolved s(make_case(name, keys.cells(n), keys.count("rooms", "5")).cells, c.camera, keys.full().passage,
                         keys.full().cut_side, keys.gaze(std::numeric_limits<Real>::max()), store);
            // On the first pane: by the weight of the lines that met it first.
            Real on_chain = 0.0;
            for (const gaze::FirstEvent& e : s.frame().measurement.events) {
                on_chain += e.cell == 0 ? e.weight : Real(0.0);
            }
            return on_chain;
        }();
        std::printf("%s, n %d K %d, %g beams on the chain, %d streams: %s\n", name.c_str(), n, keys.cells(n).K,
                    static_cast<double>(beams), streams, c.calculation.c_str());
        std::vector<gaze::AssetStore> stores(static_cast<std::size_t>(streams));
        Said now = said_at(c, beams, std::numeric_limits<Real>::max());
        while (now.next > 0.0) {
            const Real end = now.next;
            std::printf("  at %.17g: %s\n", static_cast<double>(end), now.whose.c_str());
            for (const std::string& share : split(keys.text("near", "1e-3,1e-6"))) {
                const Real off = parse_real(share.c_str(), nullptr);
                for (const Real side : {Real(1.0), Real(-1.0)}) {
                    const Real price = end * (Real(1.0) + side * off);
                    const Said said = said_at(c, beams, price);
                    Sides sides;
                    Solve all;
                    int regions_off = 0, left_out = 0;
                    long anew = 0;
                    for (int stream = 0; stream < streams; ++stream) {
                        const Solve r = solve_one(c, keys, n, price, stream, said,
                                                  stores[static_cast<std::size_t>(stream)], &sides, &left_out);
                        regions_off += r.in_solve != said.panes || r.sides_not_as_said > 0;
                        anew = std::max(anew, r.anew);
                        all = r;
                    }
                    std::printf("    %s%s: %d panes by the sums, %s; %d waves, the last cell joined in wave %d; %s",
                                side > 0.0 ? "above by " : "below by ", share.c_str(), said.panes,
                                regions_off == 0
                                    ? "the region as they say"
                                    : ("ANOTHER REGION in " + std::to_string(regions_off) + " streams").c_str(),
                                all.waves, all.last_joined, all.by.c_str());
                    if (all.begun >= 0) {
                        std::printf("; sources begun after wave %d, at most %ld pieces laid anew", all.begun, anew);
                    }
                    if (left_out > 0) {
                        std::printf(" | %d pieces without demand left out", left_out);
                    }
                    print_light(c, said, sides);
                }
            }
            // Just below this end, by what no two ends differ less than.
            now = said_at(c, beams, end * (Real(1.0) - Real(4.0) * numerics().solve_stop));
        }
        if (c.clear_pane) {
            std::printf("  the clear pane, by halving\n");
            hold_clear_pane(c, keys, n, beams, streams,
                            parse_real(split(keys.text("near", "1e-3,1e-6")).back().c_str(), nullptr));
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    return bolt::setup::run_program(program_main, argc, argv);
}
