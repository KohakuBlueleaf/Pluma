// gaze_region SCENE n K: the measurement and the region of the gaze (docs/gaze.md 3, 4, 6). Printed, a
// line for each price: the cells, faces and entries, the waves and their last ratios, the looks and the
// multiply-adds, and the measurement of one random light computed twice, from the camera's rows and the
// light and from the demand and the light's sources: <c, x> = <w, b> for x = A x + b. Then, at the first
// price, the cells that join when the directions of a look, the lines of a beam or the keys change.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "../../common/arguments.hpp"
#include "../../common/entry.hpp"
#include "bolt/backend/gaze/demand.hpp"
#include "bolt/backend/gaze/instrument.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "gaze_scene.hpp"

using namespace bolt;
using namespace bolt::gaze;

namespace {

    using Clock = std::chrono::steady_clock;
    double since(Clock::time_point t) {
        return std::chrono::duration<double>(Clock::now() - t).count();
    }

    Real largest(Colour c) {
        return std::max({c.x, c.y, c.z});
    }

    // The light x, y, z, p of a cell is held in the same form as its demand.
    using Light = std::map<int, CellDemand>;

    template <class Each> void over(CellDemand& d, Each&& each) {
        for (std::vector<Colour>* part : {&d.in, &d.out, &d.through}) {
            std::for_each(part->begin(), part->end(), each);
        }
        for (std::vector<Colour>& set : d.sets) {
            std::for_each(set.begin(), set.end(), each);
        }
    }

    Colour& on(CellDemand& d, const Unknown& u) {
        const auto k = static_cast<std::size_t>(u.index);
        return u.set.kind == SetKind::IN ? d.in.at(k) : d.sets.at(static_cast<std::size_t>(u.set.index)).at(k);
    }

    // b + A x for the transport the region ended with, every block and relation applied forward.
    Light forward(World& world, const gaze::Region& region, const Light& b, Light& x) {
        Light next = b;
        for (const int c : region.cells) {
            const Asset& a = world.asset(c);
            CellDemand& from = x.at(c);
            CellDemand& to = next.at(c);
            for (const Block& block : a.broad.blocks) {
                apply_block(
                    block,
                    block.from.kind == SetKind::IN ? from.in : from.sets.at(static_cast<std::size_t>(block.from.index)),
                    block.to.kind == SetKind::OUT ? to.out : to.sets.at(static_cast<std::size_t>(block.to.index)));
            }
            for (std::size_t k = 0; k < a.through.vals.size(); ++k) {
                Colour& z = to.through.at(static_cast<std::size_t>(a.through.rows[k]));
                z = z + a.through.vals[k] * from.in.at(static_cast<std::size_t>(a.through.cols[k]));
            }
        }
        for (const auto& [in, relation] : region.relations) {
            Colour& to = next.at(in.cell).in.at(static_cast<std::size_t>(in.entry));
            for (const Seen& seen : relation.seen) {
                const auto j = static_cast<std::size_t>(seen.out.entry);
                const CellDemand& from = x.at(seen.out.cell);
                const Real share = seen.measure / world.asset(seen.out.cell).entries.out_measure.at(j);
                to =
                    to + share * (relation.by == Through::FIELD ? from.out.at(j) + from.through.at(j) : from.out.at(j));
            }
            for (const LineEnd& end : relation.ends) {
                for (const auto& [unknown, weight] : end.row) {
                    to = to + weight * on(x.at(end.cell), unknown);
                }
            }
        }
        return next;
    }

    // |<c, x> - <w, b>| over <c, x>, the largest channel, for a light b of keyed numbers.
    Real two_ways(World& world, const Measurement& measurement, const gaze::Region& region, int most) {
        Light b;
        std::uint64_t count = 0;
        for (const auto& [cell, demand] : region.demand) {
            CellDemand fresh = no_demand(world.asset(cell));
            over(fresh, [&](Colour& v) { v = keyed_uniform(1, count++, 0, 0) * Colour{1, 1, 1}; });
            b.emplace(cell, std::move(fresh));
        }
        const auto seen_by_camera = [&](Light& x) {
            Colour sum{};
            for (const FirstEvent& e : measurement.events) {
                for (const auto& [unknown, weight] : e.row) {
                    sum = sum + weight * on(x.at(e.cell), unknown);
                }
            }
            return sum;
        };
        Light x = b;
        Colour light = seen_by_camera(x);
        for (int k = 0; k < most; ++k) {
            x = forward(world, region, b, x);
            const Colour next = seen_by_camera(x), change = next - light;
            light = next;
            if (k > 1 && largest({std::abs(change.x), std::abs(change.y), std::abs(change.z)}) <=
                             std::numeric_limits<Real>::epsilon() * largest(light)) {
                break;
            }
        }
        Colour from_demand{};
        for (auto& [cell, demand] : region.demand) {
            std::vector<Colour> w, s;
            CellDemand d = demand;
            over(d, [&](Colour& v) { w.push_back(v); });
            over(b.at(cell), [&](Colour& v) { s.push_back(v); });
            for (std::size_t k = 0; k < w.size(); ++k) {
                from_demand = from_demand + w[k] * s[k];
            }
        }
        Real worst = 0;
        for (int h = 0; h < 3; ++h) {
            worst = std::max(worst, light[h] > 0 ? std::abs(light[h] - from_demand[h]) / light[h] : Real(0));
        }
        return worst;
    }

    std::string change_of(const std::set<int>& from, const std::set<int>& to) {
        std::string text;
        for (const int c : to) {
            text += from.contains(c) ? "" : " +" + std::to_string(c);
        }
        for (const int c : from) {
            text += to.contains(c) ? "" : " -" + std::to_string(c);
        }
        return text.empty() ? " the same cells" : text;
    }

    std::set<int> cells_of(const gaze::Region& r) {
        return {r.cells.begin(), r.cells.end()};
    }

    void print(const gaze::Region& r, double seconds) {
        std::printf("  cells %zu (first %ld), faces %zu asked %zu stopped, entries asked %zu, cells touched %zu\n",
                    r.cells.size(),
                    std::count_if(r.joined.begin(), r.joined.end(), [](auto& j) { return j.second == 0; }),
                    r.asked.size(), r.stopped.size(), r.relations.size(), r.demand.size());
        const auto idle = std::count_if(r.cells.begin(), r.cells.end(), [&](int c) {
            const auto face = r.asked.lower_bound({c, 0});
            return face == r.asked.end() || face->cell != c;
        });
        std::printf(
            "  cells that joined and had no face asked %ld; H %.4g of B %.4g beams: %.4f; the price it ended at %g\n",
            static_cast<long>(idle), double(r.held), double(r.reads), double(r.held / r.reads), double(r.price));
        std::printf("  waves %d, the transport fixed since %d, rest %.3g, ratios:", r.waves, r.fixed_since,
                    double(r.rest));
        for (std::size_t k = r.ratios.size() - std::min<std::size_t>(r.ratios.size(), 6); k < r.ratios.size(); ++k) {
            std::printf(" %.3f", double(r.ratios[k]));
        }
        std::size_t seen = 0, ends = 0, by_lines = 0, by_field = 0;
        for (const auto& [in, relation] : r.relations) {
            seen += relation.seen.size();
            ends += relation.ends.size();
            by_lines += relation.by == Through::LINES;
            by_field += relation.by == Through::FIELD;
        }
        std::printf(
            "\n  looks %ld, directions of faces %ld, their points %ld, regions drawn %ld, largest row off by %.3g\n",
            r.looks.looks, r.looks.directions, r.looks.points, r.looks.regions_drawn, double(r.looks.largest_row));
        std::printf(
            "  entries seen %zu; by lines %zu, in the field %zu; lines %ld (refused %ld), segments %ld, ends %zu\n",
            seen, by_lines, by_field, r.looks.lines, r.looks.lines_refused, r.looks.segments, ends);
        std::printf("  multiply-adds %ld, %.3f s\n", r.multiply_adds, seconds);
    }

}  // namespace

static int program_main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IOLBF, BUFSIZ);
    numerics_from_args(argc, argv);
    setup::Arguments args;
    const std::vector<std::string> keys{"prices", "held",   "line_price", "tries",  "beam",  "side",
                                        "look",   "points", "steps",      "target", "waves", "stream"};
    if (!setup::take_arguments(
            argc, argv,
            {"SCENE n K prices=P,... held=SHARE line_price=P tries=N beam=DEGREES side=N look=N points=N steps=N "
             "target=W waves=N stream=N",
             3, keys},
            &args)) {
        return 2;
    }
    if (args.positional.size() != 3 || args.keys.size() != keys.size()) {
        std::fprintf(stderr, "gaze_region: SCENE, n, K and every key must be given\n");
        return 2;
    }
    const auto real = [&](const char* key) { return static_cast<Real>(std::stod(args.keys.at(key))); };
    const auto whole = [&](const char* key) { return std::stoi(args.keys.at(key)); };
    GazeCounts counts;
    counts.held_most = real("held");
    counts.line_price = real("line_price");
    counts.max_tries = whole("tries");
    counts.beam_degrees = real("beam");
    counts.beam_side = whole("side");
    counts.look_side = whole("look");
    counts.look_points = whole("points");
    counts.line_steps = whole("steps");
    counts.branch_target = real("target");
    counts.max_waves = whole("waves");
    counts.stream = std::stoull(args.keys.at("stream"));
    std::vector<Real> prices;
    std::stringstream list(args.keys.at("prices"));
    for (std::string p; std::getline(list, p, ',');) {
        prices.push_back(static_cast<Real>(std::stod(p)));
    }

    FieldBuildCounts builder;
    builder.l_p = 2;
    builder.l_d = 2;
    builder.max_events = 64;
    builder.stream = 1;
    const setup::GazeScene scene = setup::gaze_scene(args.positional[0], std::stoi(args.positional[1]),
                                                     std::stoi(args.positional[2]), builder, 1920, 1080);
    const Carrier carrier(scene.pointers());
    AssetStore store;
    World world(carrier, builder, setup::CUT_SIDE, store);
    std::printf("%s: %d cells\n", args.positional[0].c_str(), carrier.count());

    const auto measured = [&](const GazeCounts& c) {
        const auto t = Clock::now();
        const Measurement m = measure(world, scene.camera, c);
        std::set<int> first;
        for (const FirstEvent& e : m.events) {
            first.insert(e.cell);
        }
        std::printf("measurement: %d beams, %ld lines, %ld segments, %zu events in %zu cells, %.3f s\n", m.beams,
                    m.lines, m.segments, m.events.size(), first.size(), since(t));
        std::vector<int> by_line = m.line_segments;
        std::sort(by_line.begin(), by_line.end(), std::greater<>());
        const std::size_t few = std::max<std::size_t>(1, by_line.size() / 100);
        const long most = std::accumulate(by_line.begin(), by_line.begin() + static_cast<long>(few), 0L);
        const auto beams = [](Colour c) { return double(std::max({c.x, c.y, c.z})); };
        std::printf(
            "  segments of a line: the most %d, the median %d, the hundredth part with the most has %.3f of all\n",
            by_line.front(), by_line[by_line.size() / 2], double(most) / double(m.segments));
        std::printf(
            "  not followed, in beams: by weight %.3g, by steps %.3g, by a cell's budget %.3g; the most of a beam "
            "%.3g\n",
            beams(m.cut.by_weight), beams(m.cut.by_steps), beams(m.cut.by_budget), double(m.largest_cut));
        // The rows alone: what each beam reads where every unknown holds what radiance 1 everywhere gives it,
        // the mean of the albedos it meets times what the sharp surfaces on the way let through.
        std::vector<Colour> read(static_cast<std::size_t>(m.beams));
        for (const FirstEvent& e : m.events) {
            const Asset& asset = world.asset(e.cell);
            for (const auto& [unknown, weight] : e.row) {
                const auto k = static_cast<std::size_t>(unknown.index);
                const Colour light = unknown.set.kind == SetKind::IN
                                         ? asset.entries.in_measure[k] * Colour{1, 1, 1}
                                         : asset.private_measure[static_cast<std::size_t>(unknown.set.index)][k];
                Colour& sum = read[static_cast<std::size_t>(e.beam)];
                sum = sum + weight * light;
            }
        }
        Colour low = read.front(), high = read.front(), mean{};
        for (const Colour& r : read) {
            low = {std::min(low.x, r.x), std::min(low.y, r.y), std::min(low.z, r.z)};
            high = {std::max(high.x, r.x), std::max(high.y, r.y), std::max(high.z, r.z)};
            mean = mean + (Real(1) / static_cast<Real>(m.beams)) * r;
        }
        std::printf("  under radiance 1 a beam reads %.4f %.4f %.4f in the mean, %.4f %.4f %.4f to %.4f %.4f %.4f\n",
                    double(mean.x), double(mean.y), double(mean.z), double(low.x), double(low.y), double(low.z),
                    double(high.x), double(high.y), double(high.z));
        return m;
    };
    const auto making = Clock::now();
    measure(world, scene.camera, counts);
    std::printf("the first measurement, with the assets of %ld cells: %.3f s\n", world.counts().assets, since(making));
    const Measurement measurement = measured(counts);
    std::set<int> first_region;
    for (const Real price : prices) {
        counts.price = price;
        std::printf("price %g\n", double(price));
        const auto t = Clock::now();
        const gaze::Region region = find_region(world, measurement, counts);
        print(region, since(t));
        std::printf("  the light of the camera from its rows and from the demand differ by %.3g\n",
                    double(two_ways(world, measurement, region, counts.max_waves)));
        if (first_region.empty()) {
            first_region = cells_of(region);
        }
    }
    counts.price = prices.front();
    const auto again = [&](const char* what, const GazeCounts& c, const Measurement& m) {
        const gaze::Region region = find_region(world, m, c);
        std::printf("  %s: cells %zu, faces %zu, entries %zu;%s\n", what, region.cells.size(), region.asked.size(),
                    region.relations.size(), change_of(first_region, cells_of(region)).c_str());
    };
    std::printf("at the price %g, against the first region:\n", double(counts.price));
    GazeCounts other = counts;
    other.look_side = 2 * counts.look_side;
    again("twice the directions of a look", other, measurement);
    other = counts;
    other.beam_side = 2 * counts.beam_side;
    again("twice the lines a side of a beam", other, measured(other));
    other = counts;
    other.stream = counts.stream + 1;
    again("another stream", other, measured(other));
    std::printf("assets %ld\n", world.counts().assets);
    return 0;
}

int main(int argc, char** argv) {
    return setup::run_program(program_main, argc, argv);
}
