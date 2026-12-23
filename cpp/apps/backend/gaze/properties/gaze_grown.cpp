// Property: the world grown (docs/gaze.md 9, item 4). A closed world is solved, and solved again with unrelated closed
// rooms added, bright inside and black outside, against its outside, beside it and far away, until it has two, four and
// eight times its cells. No light passes between them, so the light on the first world's cells is the same in the mean.
// It is not the same number by number: the connections to sources are shared out over the index of all of them, so an
// added source changes which are drawn. For the same reason the gaze's counters of the solve hardly move at one price,
// while those of the index (connections, regions and sources tested) move, and grow more slowly than the world.
//
// Three things are printed for every larger world:
//
// the change by one stream of keyed numbers, entry by entry where a cell's entries are the same, by the mean of each
// face where an added room touches a wall and divides it anew; beside it the noise, the same world by a second stream.
// It shows a grown world that is noisier than the first. It does not show a small shift: a change under the noise is
// not told from none.
//
// the mean change over `streams` streams, with its standard error: of the light that the first world's cells give back
// (what leaves them less what they emit), all together, and on the cell where it is largest in standard errors. Both
// worlds are solved by the same streams and the difference is taken stream by stream, so the noise they share is not in
// it. Beside it the size from which a change is told from noise: "not seen" leaves room for a change as large as the
// measured one plus that size, and never means equal. The size is three standard errors, and never less than three over
// the connections of all streams: a draw rarer than that may be in none of them, and what is seen then is only the
// weight it takes from the others, with hardly any scatter. With 8 streams about one row in fifty is told by chance;
// such a row is asked again with more streams, and so is a row whose size is too large for the question.
//
// the lines of the gaze's report that moved.
//
// Usage: gaze_grown CASE|SCENE [key=value ...]
//
// place: behind,beside,far (a list); times: 2,4,8 (a list); bright: the added walls' radiance (100); streams: how many
// the mean is taken over (8, at least 2).
//
// against: scenes that hold the first world cell for cell, in its order, and more (scenes/street.py), in the place of
// the added rooms.
//
// And the keys of ../solve_keys.hpp.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../../common/arguments.hpp"
#include "../../../common/entry.hpp"
#include "../solve_keys.hpp"
#include "../worlds.hpp"
#include "bolt/core/numerics.hpp"

using namespace bolt;
using namespace bolt::truth;

namespace {

    std::vector<std::string> split(const std::string& list, char at) {
        std::vector<std::string> out;
        std::istringstream in(list);
        for (std::string item; std::getline(in, item, at);) {
            out.push_back(item);
        }
        return out;
    }

    Real most(Colour c) {
        return std::max({std::fabs(c.x), std::fabs(c.y), std::fabs(c.z)});
    }

    // The mean radiance that leaves each face of a cell.
    std::vector<Colour> by_face(Solved& s, int c) {
        const CellEntries& e = s.entries(c);
        const std::size_t faces = s.carrier().cell(c).geometry.faces.size();
        std::vector<Colour> sum(faces);
        std::vector<Real> weight(faces, 0.0);
        for (int o = 0; o < e.out_count(); ++o) {
            const std::size_t at = static_cast<std::size_t>(o);
            const std::size_t f =
                static_cast<std::size_t>(e.pieces[static_cast<std::size_t>(e.out_ref[at].piece)].face);
            sum[f] = sum[f] + e.out_measure[at] * s.leaving(c, o);
            weight[f] += e.out_measure[at];
        }
        for (std::size_t f = 0; f < faces; ++f) {
            sum[f] = weight[f] > 0.0 ? (1.0 / weight[f]) * sum[f] : Colour{};
        }
        return sum;
    }

    // The light of one solve less that of another on the first `cells` cells, as shares of the brightest entry of the
    // first: entry by entry where the entries are the same, else by the mean of each face.
    struct Change {
        int bits = 0, entries = 0, faces = 0, apart = 0;
        Real largest = 0.0, rms = 0.0;
        // The change of all the light together, as a share of it: noise averages out here, a loss does not.
        Real total = 0.0;
        std::string where = "-";
    };

    Change change_between(Solved& first, Solved& second, int cells, const std::vector<std::string>& names) {
        Change r;
        Real brightest = 0.0, square = 0.0, weight = 0.0, light = 0.0, moved = 0.0;
        const auto take = [&](Colour a, Colour b, Real measure, int c) {
            const Real d = most(a - b);
            if (d > r.largest) {
                r.largest = d;
                r.where = names[static_cast<std::size_t>(c)];
            }
            brightest = std::max(brightest, most(a));
            square += measure * d * d;
            weight += measure;
            light += measure * (a.x + a.y + a.z);
            moved += measure * ((b.x - a.x) + (b.y - a.y) + (b.z - a.z));
        };
        for (int c = 0; c < cells; ++c) {
            if (!first.carrier().cell(c).geometry.has_region()) {
                continue;
            }
            if (first.known(c) != second.known(c)) {
                ++r.apart;
                std::printf("  %s is in one solve and not in the other\n", names[static_cast<std::size_t>(c)].c_str());
                continue;
            }
            if (!first.known(c)) {
                continue;
            }
            const CellEntries& e = first.entries(c);
            if (e.out_count() == second.entries(c).out_count()) {
                bool same = true;
                for (int o = 0; o < e.out_count(); ++o) {
                    const Colour a = first.leaving(c, o), b = second.leaving(c, o);
                    same = same && same_bits(a, b);
                    take(a, b, e.out_measure[static_cast<std::size_t>(o)], c);
                }
                ++(same ? r.bits : r.entries);
                continue;
            }
            const std::vector<Colour> a = by_face(first, c), b = by_face(second, c);
            for (std::size_t f = 0; f < a.size(); ++f) {
                take(a[f], b[f], PI * first.carrier().cell(c).geometry.faces[f].scale(), c);
            }
            ++r.faces;
        }
        if (brightest > 0.0) {
            r.largest /= brightest;
            r.rms = std::sqrt(square / weight) / brightest;
            r.total = moved / light;
        }
        return r;
    }

    void print_change(const char* what, const Change& r) {
        std::printf("  %-44s largest %.2e, rms %.2e of the brightest; all the light %+.2e | cells: %d the same to the "
                    "bit, %d by entry, %d by face, %d in one solve only | largest on %s\n",
                    what, static_cast<double>(r.largest), static_cast<double>(r.rms), static_cast<double>(r.total),
                    r.bits, r.entries, r.faces, r.apart, r.where.c_str());
    }

    // The lines of the two summaries that are not the same.
    void compare_counters(const std::string& a, const std::string& b) {
        const std::vector<std::string> first = split(a, '\n'), second = split(b, '\n');
        int moved = 0;
        for (std::size_t i = 0; i < std::max(first.size(), second.size()); ++i) {
            const std::string x = i < first.size() ? first[i] : "", y = i < second.size() ? second[i] : "";
            if (x != y) {
                ++moved;
                std::printf("    was: %s\n    is:  %s\n", x.c_str(), y.c_str());
            }
        }
        std::printf("  counters: %zu lines, %d of them moved\n", first.size(), moved);
    }

    // The flux that each of the first `cells` cells gives back, the channels together: what leaves it less what its
    // source puts on its out-entries. Cells without an answer are not in it.
    std::map<int, Real> given_back(Solved& s, int cells) {
        std::map<int, Real> flux;
        const auto all = [](Colour c) { return c.x + c.y + c.z; };
        for (int c = 0; c < cells; ++c) {
            const UnifiedCell& cell = s.carrier().cell(c);
            if (!cell.geometry.has_region() || !s.known(c)) {
                continue;
            }
            const CellEntries& e = s.entries(c);
            Real sum = 0.0;
            for (int o = 0; o < e.out_count(); ++o) {
                sum += e.out_measure[static_cast<std::size_t>(o)] * all(s.leaving(c, o));
            }
            if (cell.callbacks.express_source && cell.declaration.source != SourceAsks::RAYS) {
                for (const SourceVector& v : cell.callbacks.express_source(e)) {
                    if (v.set.kind == SetKind::OUT) {
                        for (const Colour& emitted : v.values) {
                            sum -= all(emitted);
                        }
                    }
                }
            }
            flux[c] = sum;
        }
        return flux;
    }

    // A change is told from noise from this many standard errors of the mean on, and from this many draws: what
    // happens less than 3 times in all draws happens in none of them once in twenty (e^-3).
    constexpr Real TOLD = 3.0;

    // The light of the first world's cells, stream by stream, and the connections drawn for it in all of them.
    struct ByStream {
        std::vector<std::map<int, Real>> light;
        long draws = 0;
        void add(Solved& s, int cells) {
            light.push_back(given_back(s, cells));
            if (const auto* gaze = dynamic_cast<const GazeSolved*>(&s)) {
                draws += gaze->frame().sources.connections;
            }
        }
    };

    struct Mean {
        Real value = 0.0, error = 0.0;
        Real in_errors() const { return error > 0.0 ? std::fabs(value) / error : Real(0.0); }
    };

    Mean mean_of(const std::vector<Real>& x) {
        const Real n = static_cast<Real>(x.size());
        Mean m;
        for (const Real v : x) {
            m.value += v / n;
        }
        Real square = 0.0;
        for (const Real v : x) {
            square += (v - m.value) * (v - m.value);
        }
        m.error = std::sqrt(square / (n * (n - 1.0)));
        return m;
    }

    // The mean over streams of the grown world's light less the first's, as shares of the first's; [i] is stream i.
    void print_mean_change(const ByStream& one, const ByStream& other, const std::vector<std::string>& names) {
        const std::vector<std::map<int, Real>>& first = one.light;
        const std::vector<std::map<int, Real>>& grown = other.light;
        // By cell, the difference by stream and the first world's light; a cell that some stream left out is not held.
        std::map<int, std::vector<Real>> change;
        std::map<int, Real> light;
        for (std::size_t i = 0; i < first.size(); ++i) {
            for (const auto& answered : grown[i]) {
                change[answered.first];
            }
            for (const auto& [c, flux] : first[i]) {
                change[c];
                const auto found = grown[i].find(c);
                if (found != grown[i].end()) {
                    change[c].push_back(found->second - flux);
                    light[c] += flux / static_cast<Real>(first.size());
                }
            }
        }
        std::vector<Real> together(first.size(), 0.0);
        Real whole = 0.0, worst_light = 0.0;
        int held = 0, left_out = 0, worst = -1;
        Mean largest;
        for (const auto& [c, by_stream] : change) {
            if (by_stream.size() != first.size()) {
                ++left_out;
                continue;
            }
            ++held;
            whole += light[c];
            for (std::size_t i = 0; i < by_stream.size(); ++i) {
                together[i] += by_stream[i];
            }
            const Mean m = mean_of(by_stream);
            if (light[c] > 0.0 && (worst < 0 || m.in_errors() > largest.in_errors())) {
                worst = c;
                largest = m;
                worst_light = light[c];
            }
        }
        if (!(whole > 0.0)) {
            std::printf("  mean over %zu streams: the cells held give no light back\n", first.size());
            return;
        }
        const Mean m = mean_of(together);
        const Real told =
            std::max(TOLD * m.error / whole, other.draws > 0 ? TOLD / static_cast<Real>(other.draws) : Real(0.0));
        std::printf(
            "  mean over %zu streams: the light given back changes by %+.2e +- %.1e of it, %.1f standard errors: %s "
            "(told from %.1e on) | %d cells held, %d left out\n",
            first.size(), static_cast<double>(m.value / whole), static_cast<double>(m.error / whole),
            static_cast<double>(m.in_errors()), std::fabs(m.value / whole) > told ? "a CHANGE" : "no change seen",
            static_cast<double>(told), held, left_out);
        if (worst >= 0) {
            std::printf("    the cell of the most standard errors, %.1f: %s, %+.2e +- %.1e of its light\n",
                        static_cast<double>(largest.in_errors()), names[static_cast<std::size_t>(worst)].c_str(),
                        static_cast<double>(largest.value / worst_light),
                        static_cast<double>(largest.error / worst_light));
        }
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    bolt::setup::Arguments taken;
    if (!bolt::setup::take_arguments(
            argc, argv,
            {"CASE|SCENE [key=value ...]", 1, solve_key_names({"place", "times", "bright", "streams", "against"})},
            &taken)) {
        return 2;
    }
    if (taken.positional.size() != 1) {
        throw std::invalid_argument("a case or a scene is needed");
    }
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    const SolveKeys keys(taken.keys);
    const auto world = [&] {
        return world_by_name(taken.positional[0], keys.cells(), keys.count("rooms", "5"), keys.count("width", "96"),
                             keys.count("height", "54"));
    };
    const int streams = keys.count("streams", "8");
    if (streams < 2) {
        throw std::invalid_argument("streams is at least 2: a mean over one has no standard error");
    }
    std::vector<SolveKeys> by_stream;
    for (int i = 0; i < streams; ++i) {
        std::map<std::string, std::string> own = taken.keys;
        own["stream"] = std::to_string(keys.count("stream", "11") + 1000 * i);
        by_stream.emplace_back(own);
    }
    // Every world has a store of its own: what an earlier one made would be missing from a later one's count.
    Kept alone, alone_again;
    const std::unique_ptr<Solved> first = solved_by(by_stream[0], world(), alone);
    // The same world by a second stream: what a change by one stream must be told from.
    const std::unique_ptr<Solved> first_again = solved_by(by_stream[1], world(), alone_again);
    const int cells = first->carrier().count();
    std::printf("%s, solve %s: %d cells\n%s\n", taken.positional[0].c_str(), keys.text("solve", "full").c_str(), cells,
                first->summary().c_str());
    const Change noise = change_between(*first, *first_again, cells, world().names);
    print_change("noise: the first world by another stream", noise);
    // The solves past the second are not kept.
    const auto over_streams = [&](Solved& one, Solved& two, const std::function<WorldCells()>& made) {
        ByStream all;
        all.add(one, cells);
        all.add(two, cells);
        for (int i = 2; i < streams; ++i) {
            Kept kept;
            all.add(*solved_by(by_stream[static_cast<std::size_t>(i)], made(), kept), cells);
        }
        return all;
    };
    const ByStream first_light = over_streams(*first, *first_again, world);
    // Each world is made anew for each solve: a cell's copies share what binds them to their entries.
    const auto hold = [&](const std::string& what, const std::function<WorldCells()>& larger) {
        const std::vector<std::string> names = larger().names;
        Kept kept, kept_again;
        const std::unique_ptr<Solved> second = solved_by(by_stream[0], larger(), kept);
        const std::unique_ptr<Solved> second_again = solved_by(by_stream[1], larger(), kept_again);
        std::printf("%s: %d cells\n", what.c_str(), second->carrier().count());
        if (keys.text("solve", "full") == "full") {
            std::printf("  %s\n", second->summary().c_str());
        }
        const Change change = change_between(*first, *second, cells, names);
        const Change grown_noise = change_between(*second, *second_again, cells, names);
        print_change("change: the grown world against the first", change);
        print_change("noise: the grown world by another stream", grown_noise);
        // Two streams differ by twice the variance of one; the two worlds by the sum of theirs.
        const Real expected = std::sqrt(0.5 * (noise.rms * noise.rms + grown_noise.rms * grown_noise.rms));
        if (expected > 0.0) {
            std::printf(
                "  the change is %.2f of what the two worlds' noise gives; the grown world's noise is %.2f of the "
                "first's\n",
                static_cast<double>(change.rms / expected),
                static_cast<double>(noise.rms > 0.0 ? grown_noise.rms / noise.rms : Real(0.0)));
        } else {
            std::printf("  neither world has noise: the change is a change\n");
        }
        print_mean_change(first_light, over_streams(*second, *second_again, larger), names);
        if (keys.text("solve", "full") != "full") {
            compare_counters(first->summary(), second->summary());
        }
    };
    for (const std::string& larger : split(keys.text("against", ""), ',')) {
        hold(larger, [&] {
            return world_by_name(larger, keys.cells(), keys.count("rooms", "5"), keys.count("width", "96"),
                                 keys.count("height", "54"));
        });
    }
    if (!taken.keys.count("against")) {
        for (const std::string& place : split(keys.text("place", "behind,beside,far"), ',')) {
            for (const std::string& times : split(keys.text("times", "2,4,8"), ',')) {
                hold(place + ", " + times + " times", [&] {
                    return grown(world(), keys.cells(), place, std::atoi(times.c_str()), keys.real("bright", "100"));
                });
            }
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    return bolt::setup::run_program(program_main, argc, argv);
}
