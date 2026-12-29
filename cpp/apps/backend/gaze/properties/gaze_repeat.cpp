// Property: a frame of the gaze is the same however often it is made and by however many threads (docs/gaze.md 2:
// nothing depends on the order in which cells were touched, nor on the threads).
//
// One world is solved from nothing several times, each time with assets of its own: at the thread counts given, each
// twice. Every solve is held against the first, stage by stage in the order of the frame, so that the first stage
// that parts is seen and not only the light at the end: the cells' assets, what the beams met, the region, what the
// entries see, the ends of their lines, the demand, what the sources laid, the light. Printed: the numbers that are not
// the same to the bit, and the largest difference as a share of the largest number of that stage.
//
// Usage: gaze_repeat CASE|SCENE [threads=12,1] [key=value ...]   (the keys of ../solve_keys.hpp; solve is gaze)
//
// once=1: one solve at the first count, a number a stage made from all its bits, for a comparison across processes.
//
// cut: the threads by which the scene is cut into cells (0: those of the solve), to tell the cells from their solve.
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../../common/arguments.hpp"
#include "../../../common/entry.hpp"
#include "../solve_keys.hpp"
#include "../worlds.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"

using namespace bolt;
using namespace bolt::truth;

namespace {

    // The numbers of one stage in a fixed order; places (cells, entries, counts) apart from values.
    struct StageNumbers {
        std::string name;
        std::vector<long> places;
        std::vector<Real> values;
        // Where each cell's part begins, in values and in places, for the stages that go by cell.
        struct Part {
            int cell;
            std::size_t values, places;
        };
        std::vector<Part> parts;
        void begin(int cell) { parts.push_back({cell, values.size(), places.size()}); }
        void put(long p) { places.push_back(p); }
        void put(Real v) { values.push_back(v); }
        void put(Colour c) { values.insert(values.end(), {c.x, c.y, c.z}); }
        void put(const std::vector<Colour>& v) {
            put(static_cast<long>(v.size()));
            for (const Colour& c : v) {
                put(c);
            }
        }
        void put(const std::vector<std::vector<Colour>>& v) {
            put(static_cast<long>(v.size()));
            for (const std::vector<Colour>& one : v) {
                put(one);
            }
        }
        void put(const std::vector<std::pair<Unknown, Colour>>& row) {
            put(static_cast<long>(row.size()));
            for (const auto& [u, w] : row) {
                put(static_cast<long>(u.set.kind));
                put(static_cast<long>(u.set.index));
                put(static_cast<long>(u.index));
                put(w);
            }
        }
    };

    std::vector<StageNumbers> stages_of(GazeSolved& solved) {
        const gaze::Frame& f = solved.frame();
        std::vector<StageNumbers> s(8);
        const char* const names[] = {"the beams' first events",
                                     "the region: cells and faces asked",
                                     "what the entries see",
                                     "the ends of their lines",
                                     "the demand",
                                     "what the sources laid",
                                     "the light",
                                     "the assets of the cells solved"};
        for (std::size_t k = 0; k < s.size(); ++k) {
            s[k].name = names[k];
        }
        for (const gaze::FirstEvent& e : f.measurement.events) {
            s[0].put(static_cast<long>(e.beam));
            s[0].put(static_cast<long>(e.cell));
            s[0].put(e.row);
        }
        for (const int c : f.region.cells) {
            s[1].put(static_cast<long>(c));
        }
        for (const gaze::Face& a : f.region.asked) {
            s[1].put(static_cast<long>(a.cell));
            s[1].put(static_cast<long>(a.face));
        }
        for (const auto& [port, r] : f.region.relations) {
            for (const std::size_t k : {std::size_t(2), std::size_t(3)}) {
                s[k].put(static_cast<long>(port.cell));
                s[k].put(static_cast<long>(port.entry));
            }
            for (const gaze::Seen& seen : r.seen) {
                s[2].put(static_cast<long>(seen.out.cell));
                s[2].put(static_cast<long>(seen.out.entry));
                s[2].put(seen.measure);
            }
            s[2].put(r.lost);
            s[2].put(r.through);
            s[3].put(static_cast<long>(r.tried));
            s[3].put(static_cast<long>(r.went_on));
            for (const gaze::LineEnd& e : r.ends) {
                s[3].put(static_cast<long>(e.cell));
                s[3].put(e.row);
                s[3].put(e.laid);
            }
            for (const gaze::EmissionMet& e : r.emitted) {
                s[3].put(static_cast<long>(e.cell));
                s[3].put(e.flux);
            }
        }
        for (const auto& [c, d] : f.region.demand) {
            s[4].put(static_cast<long>(c));
            s[4].put(d.in);
            s[4].put(d.out);
            s[4].put(d.through);
            s[4].put(d.sets);
        }
        for (const auto& [c, l] : f.sources.laid) {
            s[5].put(static_cast<long>(c));
            s[5].put(l.in);
            s[5].put(l.out);
            s[5].put(l.met);
            s[5].put(l.sets);
            s[5].put(l.incident);
        }
        for (const auto& [c, l] : f.light.cells) {
            s[6].put(static_cast<long>(c));
            s[6].put(l.in);
            s[6].put(l.out);
            s[6].put(l.through);
            s[6].put(l.sets);
        }
        // By cell in the order of their numbers, not of their joining.
        const std::set<int> cells(f.region.cells.begin(), f.region.cells.end());
        for (const int c : cells) {
            const gaze::Asset& a = solved.world().asset(c);
            s[7].begin(c);
            s[7].put(static_cast<long>(c));
            for (const EntryPiece& p : a.entries.pieces) {
                s[7].put(static_cast<long>(p.face));
                s[7].put(p.area);
            }
            s[7].put(a.reflected_share);
            for (const Real phi : a.through_share) {
                s[7].put(phi);
            }
            s[7].put(a.private_measure);
            s[7].put(a.emitted_out);
            s[7].put(a.emitted_private);
        }
        std::rotate(s.begin(), s.end() - 1, s.end());
        return s;
    }

    void compare(const std::string& what, const std::vector<StageNumbers>& a, const std::vector<StageNumbers>& b) {
        std::printf("%s\n", what.c_str());
        for (std::size_t k = 0; k < a.size(); ++k) {
            if (a[k].places != b[k].places || a[k].values.size() != b[k].values.size()) {
                std::size_t at = 0, other = 0;
                for (std::size_t i = 0; i < std::min(a[k].places.size(), b[k].places.size()); ++i) {
                    at = other == 0 && a[k].places[i] != b[k].places[i] ? i : at;
                    other += a[k].places[i] != b[k].places[i] ? 1 : 0;
                }
                std::printf(
                    "  %-36s OTHER PLACES: %zu and %zu places, %zu and %zu values; %zu places not the same, the "
                    "first number %zu\n",
                    a[k].name.c_str(), a[k].places.size(), b[k].places.size(), a[k].values.size(), b[k].values.size(),
                    other, at);
                continue;
            }
            // The cells whose part is not the same.
            std::string cells;
            for (std::size_t p = 0; p < a[k].parts.size(); ++p) {
                const std::size_t from = a[k].parts[p].values,
                                  to = p + 1 < a[k].parts.size() ? a[k].parts[p + 1].values : a[k].values.size();
                if (std::memcmp(a[k].values.data() + from, b[k].values.data() + from, (to - from) * sizeof(Real)) !=
                    0) {
                    std::vector<Real> x(a[k].values.begin() + static_cast<long>(from),
                                        a[k].values.begin() + static_cast<long>(to)),
                        y(b[k].values.begin() + static_cast<long>(from), b[k].values.begin() + static_cast<long>(to));
                    std::sort(x.begin(), x.end());
                    std::sort(y.begin(), y.end());
                    // Put in order of size, numbers that only stand elsewhere agree to rounding.
                    Real order = 0.0, most_of = 0.0;
                    for (std::size_t i = 0; i < x.size(); ++i) {
                        order = std::max(order, std::fabs(x[i] - y[i]));
                        most_of = std::max(most_of, std::fabs(x[i]));
                    }
                    char text[64];
                    std::snprintf(text, sizeof text, " %d (sorted %.1e)", a[k].parts[p].cell,
                                  static_cast<double>(most_of > 0.0 ? order / most_of : order));
                    cells += text;
                }
            }
            std::size_t apart = 0;
            Real largest = 0.0, size = 0.0;
            for (std::size_t i = 0; i < a[k].values.size(); ++i) {
                const Real x = a[k].values[i], y = b[k].values[i];
                apart += std::memcmp(&x, &y, sizeof(Real)) == 0 ? 0 : 1;
                largest = std::max(largest, std::fabs(x - y));
                size = std::max(size, std::fabs(x));
            }
            std::printf("  %-36s %zu of %zu numbers not the same to the bit, largest %.2e of the largest\n",
                        a[k].name.c_str(), apart, a[k].values.size(),
                        static_cast<double>(size > 0.0 ? largest / size : largest));
            if (!cells.empty()) {
                std::printf("      in the cells%s\n", cells.c_str());
            }
        }
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    bolt::setup::Arguments taken;
    if (!bolt::setup::take_arguments(
            argc, argv, {"CASE|SCENE [threads=12,1] [key=value ...]", 1, solve_key_names({"threads", "cut", "once"})},
            &taken)) {
        return 2;
    }
    if (taken.positional.size() != 1) {
        throw std::invalid_argument("a case or a scene is needed");
    }
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    const SolveKeys keys(taken.keys);
    // The report of the run made last (its counters; it holds no times), and of the first.
    std::string report, first_report;
    const auto solve = [&](int threads) {
        omp_set_num_threads(keys.count("cut", "0") > 0 ? keys.count("cut", "0") : threads);
        WorldCells w = world_by_name(taken.positional[0], keys.cells(), keys.count("rooms", "5"),
                                     keys.count("width", "96"), keys.count("height", "54"));
        omp_set_num_threads(threads);
        gaze::AssetStore store;
        GazeSolved s(std::move(w.cells), w.camera, keys.full().passage, keys.full().cut_side,
                     keys.gaze(keys.real("price", "0")), store);
        report = s.summary();
        return stages_of(s);
    };
    std::vector<int> threads;
    std::istringstream list(keys.text("threads", "12,1"));
    for (std::string item; std::getline(list, item, ',');) {
        threads.push_back(std::max(1, std::atoi(item.c_str())));
    }
    if (keys.count("once", "0") != 0) {
        // One solve, a line a stage: for two processes to be held against each other.
        for (const StageNumbers& s : solve(threads.front())) {
            std::uint64_t h = mix64(s.places.size() ^ mix64(s.values.size()));
            for (const long p : s.places) {
                h = mix64(h ^ static_cast<std::uint64_t>(p));
            }
            for (const Real& v : s.values) {
                std::uint64_t bits = 0;
                std::memcpy(&bits, &v, sizeof(Real));
                h = mix64(h ^ bits);
            }
            std::printf("stage %016llx %zu numbers: %s\n", static_cast<unsigned long long>(h), s.values.size(),
                        s.name.c_str());
        }
        return 0;
    }
    std::vector<StageNumbers> before;
    const std::vector<StageNumbers> first = solve(threads.front());
    first_report = report;
    std::printf("%s: held against the first run, at %d threads\n", taken.positional[0].c_str(), threads.front());
    for (std::size_t t = 0; t < threads.size(); ++t) {
        for (int again = t == 0 ? 1 : 0; again < 2; ++again) {
            const std::vector<StageNumbers> now = solve(threads[t]);
            const std::string what = "at " + std::to_string(threads[t]) + " threads, run " + std::to_string(again + 1);
            compare(what, first, now);
            std::printf("  %-36s %s\n", "the counters of the report",
                        report == first_report ? "0 of them another" : ("NOT THE SAME:\n" + report).c_str());
            // Two later runs that agree with each other and not with the first say that the first was the odd one.
            if (!before.empty()) {
                compare(what + ", against the run before it", before, now);
            }
            before = now;
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    return bolt::setup::run_program(program_main, argc, argv);
}
