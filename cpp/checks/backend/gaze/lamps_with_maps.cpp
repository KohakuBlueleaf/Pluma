// The lamps that a read takes each for itself, for which the frame makes maps (docs/gaze.md 8, "The lamps' maps"):
// where the world has no more than an event may connect to, all that the solve took; else those that span the asked
// share of the hemisphere at a place of the measurement, and never one the solve did not take, each with the number of
// such places. A lamp has as many maps as the lines they take the place of pay for. The maps of a lamp are as many as
// the points of its pieces, and their size goes by the pieces that are told. And the direct light under a lamp half
// behind a board, read with the maps (a place the maps are not sure of goes by a line), is that of many connections.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/lamp/emitter_points.hpp"
#include "bolt/backend/lamp/lamp_side.hpp"
#include "bolt/backend/read/connect.hpp"
#include "bolt/backend/read/lights.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/core/sum.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int LAMPS = 20, FLOOR = LAMPS, DRAWS = 16, POINTS = 4096, PLACES = 40;
    constexpr Real SHARE = 0.25, APART = 4, WIDE = 0.5, HEIGHT = 1, BOARD = 0.5, CLOSE = 0.03, ALIKE = 0.12;
    int failed = 0;

    void hold(const char* what, bool good, Real value) {
        std::printf("  %-86s %.4f  %s\n", what, static_cast<double>(value), good ? "good" : "NOT GOOD");
        failed += good ? 0 : 1;
    }
    class Nothing final : public Receiver {
        void add(const Unknown&, Colour) override {}
    };

    void box(Scene* s, Vec3 lo, Vec3 hi, int material, Real gap = 0) {
        const Vec3 top{hi.x, hi.y + gap, hi.z};
        s->regions.push_back(
            {"box", Real(0.5) * (lo + top), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (top - lo)});
        const int faces[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
        for (const auto& f : faces) {
            for (const std::array<int, 3>& t : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
                Triangle triangle;
                triangle.material = material;
                triangle.mesh = static_cast<int>(s->regions.size());
                for (std::size_t c = 0; c < 3; ++c) {
                    const int k = f[t[c]];
                    triangle.p[c] = {k & 1 ? hi.x : lo.x, k & 2 ? hi.y : lo.y, k & 4 ? hi.z : lo.z};
                }
                s->triangles.push_back(triangle);
            }
        }
    }

    // A row of lamps over a floor, and a board under half of the first.
    std::vector<UnifiedCell> street() {
        auto s = std::make_shared<Scene>();
        s->name = "street";
        s->camera.width = s->camera.height = 1;
        s->materials.resize(2);
        s->materials[0].rho = {0.8, 0.8, 0.8};
        s->materials[1].emitted = {5, 5, 5};
        for (int k = 0; k < LAMPS; ++k) {
            box(s.get(), {APART * k - WIDE, HEIGHT, -WIDE}, {APART * k + WIDE, HEIGHT + Real(0.1), WIDE}, 1);
        }
        box(s.get(), {-2, -0.1, -2}, {APART * LAMPS, 0, 2}, 0, 0.02);
        box(s.get(), {-1, BOARD, -1}, {0, BOARD + Real(0.02), 1}, 0);
        return unified_scene(s, 8, 4, {}, {}).cells;
    }
}  // namespace

int main() {
    std::vector<UnifiedCell> made = street();
    std::vector<const UnifiedCell*> cells;
    for (const UnifiedCell& c : made) {
        cells.push_back(&c);
    }
    const Carrier carrier(cells);
    gaze::AssetStore store;
    const gaze::World world(carrier, FieldBuildCounts{}, 1, store);
    gaze::Frame frame;
    for (int k = 0; k < LAMPS; k += 2) {
        frame.sources.taken.insert(k);
    }
    std::printf("which lamps\n");
    gaze::FirstEvent event;
    const auto at = [&](std::vector<Real> x) {
        frame.measurement.events.clear();
        for (const Real place : x) {
            event.place = {place, HEIGHT - Real(0.1), 0};
            frame.measurement.events.push_back(event);
        }
    };
    at({});
    auto lamps = gaze::lamps_for_themselves(world, frame, LAMPS, SHARE);
    hold("no more lamps than draws: all that were taken", lamps.size() == LAMPS / 2, static_cast<Real>(lamps.size()));
    lamps = gaze::lamps_for_themselves(world, frame, 0, SHARE);
    hold("every lamp at every event: the same", lamps.size() == LAMPS / 2, static_cast<Real>(lamps.size()));
    lamps = gaze::lamps_for_themselves(world, frame, DRAWS, SHARE);
    hold("more lamps than draws, nothing measured: none", lamps.empty(), static_cast<Real>(lamps.size()));
    at({0, 3 * APART, 4 * APART});
    lamps = gaze::lamps_for_themselves(world, frame, DRAWS, SHARE);
    hold("places under lamps 0, 3 and 4, of which 3 was not taken: 0 and 4",
         lamps.size() == 2 && lamps[0].cell == 0 && lamps[1].cell == 4, static_cast<Real>(lamps.size()));
    at({0, 0, 0, 4 * APART});
    lamps = gaze::lamps_for_themselves(world, frame, DRAWS, SHARE);
    hold("  three places under lamp 0 and one under 4: that many events", lamps.size() == 2 && lamps[0].events == 3 && lamps[1].events == 1,
         static_cast<Real>(lamps.empty() ? 0 : lamps[0].events));
    lamps = gaze::lamps_for_themselves(world, frame, LAMPS, SHARE);
    hold("  no more lamps than draws: each at all four", std::all_of(lamps.begin(), lamps.end(), [](const gaze::OwnLamp& l) { return l.events == 4; }),
         static_cast<Real>(lamps.size()));
    at({2 + Real(0.5) * APART});
    hold("a place between two lamps: none", gaze::lamps_for_themselves(world, frame, DRAWS, SHARE).empty(), 0);

    std::printf("the light under the first lamp, half behind a board\n");
    std::vector<Real> by_maps, by_lines;
    for (const int side : {0, 1, 4}) {
        std::vector<UnifiedCell> lamp{made[0]};
        EmitterPointCounts points;
        points.points = std::max(side, 1);
        refine_emitter_points(lamp, points);
        std::vector<const UnifiedCell*> with = cells;
        with[0] = &lamp[0];
        const Carrier read(with);
        std::vector<SourceCarrier> of(with.size(), SourceCarrier::NONE);
        of[0] = SourceCarrier::FIELD;
        PencilCounts counts;
        const PieceScale pieces{0.01, 4};
        const auto maps = read_light_maps(read, pieces, LampCounts{}, of, {}, &counts);
        if (side > 0) {
            hold("maps, the points of the lamp's twelve pieces", maps.size() == static_cast<std::size_t>(12 * side * side), static_cast<Real>(maps.size()));
            PencilCounts coarse;
            const auto small = read_light_maps(read, PieceScale{}, LampCounts{}, of, {}, &coarse);
            hold("  lattice points over those of maps that were told no pieces", counts.lattice_points > 10 * coarse.lattice_points,
                 static_cast<Real>(counts.lattice_points) / static_cast<Real>(coarse.lattice_points));
            // The rule of the use: these maps where a line pays for them, and the half where it is one point short.
            const Real points = static_cast<Real>(counts.lattice_points), price = 4;
            const int paid = map_side(made[0], pieces, 4, points / price, price), below = map_side(made[0], pieces, 4, (points - 1) / price, price);
            hold("  a lamp whose use pays these maps has them", paid == side, static_cast<Real>(paid));
            hold("  one point short: half as many a side, or none", below == side / 2, static_cast<Real>(below));
            hold("  no more than asked for", map_side(made[0], pieces, side, 1000 * points, price) == side, 0);
        }
        if (side > 1) {
            continue;
        }
        std::vector<ReadLightMap> given;
        for (const LampSide::LightMap& m : maps) {
            given.push_back({m.cell, &m.map});
        }
        const LightMaps lights(read, given);
        const Connector connector(read);
        const auto& sources = connector.sources();
        const std::size_t first = static_cast<std::size_t>(std::find(sources.begin(), sources.end(), 0) - sources.begin());
        const std::vector<int> only{0};
        for (int i = 0; i < PLACES; ++i) {
            const UnifiedCell& floor = read.cell(FLOOR);
            Line line;
            line.start = Line::Start::INSIDE;
            line.carries = Line::Carries::RADIANCE;
            line.weight = {1, 1, 1};
            line.origin = floor.placement.to_local({3 * (i + Real(0.5)) / PLACES - Real(1.5), 0.01, 0.1});
            line.direction = floor.placement.to_local_direction({0, -1, 0});
            Nothing nothing;
            const Answer a = floor.rays.answer(line, nothing);
            const Vec3 x = floor.placement.to_world(a.point);
            ReadStats stats;
            if (side > 0) {
                by_maps.push_back(lights.direct(FLOOR, a, x, {1, 1, 1}, static_cast<std::uint64_t>(i), &stats, nullptr, &only).x);
            } else {
                CompensatedSum sum;
                for (int k = 0; k < POINTS; ++k) {
                    const auto number = [&](std::uint64_t what) { return keyed_uniform(3, static_cast<std::uint64_t>(k), static_cast<std::uint64_t>(i), what); };
                    sum += connector.connection(FLOOR, a, x, {1, 1, 1}, static_cast<std::uint64_t>(k), first, {number(1), number(2)}, &stats).x;
                }
                by_lines.push_back(sum.value() / POINTS);
            }
        }
    }
    const Real most = *std::max_element(by_lines.begin(), by_lines.end()), least = *std::min_element(by_lines.begin(), by_lines.end());
    hold("the case: the least light over the most", least < 0.3 * most, least / most);
    CompensatedSum sum, lines;
    Real worst = 0;
    for (std::size_t i = 0; i < by_lines.size(); ++i) {
        sum += by_maps[i];
        lines += by_lines[i];
        worst = std::max(worst, std::abs(by_maps[i] - by_lines[i]) / most);
    }
    hold("the sum over the places over that of the connections, less 1", std::abs(sum.value() / lines.value() - 1) < CLOSE, sum.value() / lines.value() - 1);
    hold("  the largest difference at a place, of the brightest", worst < ALIKE, worst);
    std::printf(failed ? "%d NOT GOOD\n" : "all good\n", failed);
    return failed ? 1 : 0;
}
