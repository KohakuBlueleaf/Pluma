// Flight by its halves (docs/read_halves.md 4b). A record made by hand on a floor whose light is known: the light half
// reads the scattered light at each event of a line, and calibrates by the first alone; where it has no answer, a line in
// doubt is Ray's, and one that was not is given its calibrating line's estimate. And a coated floor that mirrors a wall
// under a sun: the sun by its map and by connections is the same light at both events of a line. And the same floor under a
// sky, in the order of a frame that asks before it has the light: all lines land, their events are put into groups, all
// repetitions are served without the sky, the sky comes after, and the blocks are read from the last to the first; the
// picture is that of the read at once.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/frame/frame.hpp"
#include "bolt/backend/lamp/lamp_side.hpp"
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/flight_read.hpp"
#include "bolt/backend/read/front/complement_of.hpp"
#include "bolt/backend/read/front/flight_light.hpp"
#include "bolt/backend/read/camera/picture.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/scenes.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;
    using front::Run;
    using front::Step;

    constexpr Real ALBEDO = 0.5, IRRADIANCE = 3;
    constexpr int PIXELS = 24, EVENTS = 8, STEPS = 64, STREAM = 11, LINES = 2, REPETITIONS = 3, BLOCK = 50;
    // What stands in the record: C, the whole solved light, a lamp's light, what a line finds, and by the Ray rule alone.
    constexpr Real SCATTERED = 2, SOLVED = 5, LAMP = 7, FOUND = 0.3, BEYOND = 0.9, BRANCH = 0.25;
    int failures = 0;

    void hold(const char* what, Real value, Real expected) {
        const Real off = std::abs(value - expected) / std::max(std::abs(expected), Real(1));
        const bool good = off <= std::sqrt(numerics().check_legal_round);
        failures += good ? 0 : 1;
        std::printf("  %-78s %.6g, expected %.6g%s\n", what, double(value), double(expected), good ? "" : "  FAILED");
    }

    void quad(Scene* s, Vec3 at, Vec3 u, Vec3 v, int material) {
        for (const auto& corners : {std::array<Vec3, 3>{at, at + u, at + u + v}, std::array<Vec3, 3>{at, at + u + v, at + v}}) {
            Triangle t;
            t.p = corners;
            t.material = material;
            s->triangles.push_back(t);
        }
    }

    // A floor, coated or not, and a wall behind it, under a sun or a sky.
    Scene scene_of(bool coated, bool sky) {
        Scene s;
        s.name = "floor and wall";
        const auto box = [&](const char* name, Vec3 lo, Vec3 hi) {
            s.regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)});
        };
        box("floor", {-2, -0.1, -2}, {2, 0.1, 2});
        box("wall", {-2, 0.2, -2.3}, {2, 2.2, -2.1});
        Material floor, wall;
        floor.rho = wall.rho = {ALBEDO, ALBEDO, ALBEDO};
        if (coated) {
            floor.gltf = true;
            floor.metallic = 0;
            floor.roughness = 1;
            floor.coat.factor = 1;
            floor.coat.roughness = 0;
        }
        s.materials = {floor, wall};
        quad(&s, {-2, 0, -2}, {0, 0, 4}, {4, 0, 0}, 0);
        quad(&s, {-2, 0.2, -2.2}, {4, 0, 0}, {0, 2, 0}, 1);
        DirectionalLamp sun{};
        sun.direction = normalize(Vec3{0.2, -1, -0.6});
        sun.irradiance = {IRRADIANCE, IRRADIANCE, IRRADIANCE};
        if (sky) {
            s.environment = {1, 1, 1};
        } else {
            s.directionals.push_back(sun);
        }
        s.camera = look_at({0, 1.2, 3}, {0, 0, 0}, 20, PIXELS, PIXELS);
        return s;
    }

    FrameResult solved(const Scene& scene, CarryCamera* camera) {
        UnifiedScene u = unified_scene(std::make_shared<const Scene>(scene), 8, 4);
        LampCounts counts;
        counts.direction_side = 16;
        counts.max_events = EVENTS;
        counts.max_steps = STEPS;
        counts.stream = STREAM;
        counts.want_flight = true;
        counts.share = ShareSetting::NEEDED;
        FrameCounts fc;
        fc.want_flight = true;
        fc.handover_m = fc.table_s = 8;
        fc.cut_side = 1;
        fc.builder.l_p = fc.builder.l_d = 1;
        fc.builder.max_events = EVENTS;
        fc.builder.stream = STREAM;
        fc.builder.share = ShareSetting::NEEDED;
        fc.solve.max_rounds = 400;
        fc.order = 2;
        *camera = u.camera;
        return run_frame(std::move(u.cells), fc, standard_stages(counts));
    }

    ReadOptions options_of() {
        ReadOptions o;
        o.strategy = ReadStrategy::FLIGHT;
        o.push = 1;
        o.gather = GatherMode::SPLIT;
        o.g = LINES;
        o.max_events = EVENTS;
        o.max_steps = STEPS;
        o.stream = STREAM;
        return o;
    }

    // What a cell writes for a line.
    struct Notes final : Receiver {
        std::vector<front::Weight> row;
        void add(const Unknown& u, Colour w) override { row.push_back(front::Weight::of(u, w)); }
    };

    void by_hand() {
        std::printf("a record made by hand\n");
        CarryCamera unseen;
        const FrameResult frame = solved(scene_of(false, false), &unseen);
        const Carrier& cells = frame.carrier();
        FieldSolution solution = frame.solution();
        std::vector<Colour>& arrival = solution.products[0].at("arrival_field");
        std::fill(arrival.begin(), arrival.end(), Colour{SOLVED, SOLVED, SOLVED});
        for (Colour& c : solution.products[0].at("slopes")) {
            c = {};
        }
        front::Complement complement;
        complement.cells.resize(static_cast<std::size_t>(cells.count()));
        complement.cells[0].given = true;
        complement.cells[0].arriving.assign(arrival.size(), {SCATTERED, SCATTERED, SCATTERED});
        complement.cells[0].slopes.assign(2 * arrival.size(), {});
        front::Complement shut = complement;
        shut.cells[0].open.assign(arrival.size(), 1);
        const front::Scattered open_record(cells, complement), shut_record(cells, shut);

        // An event of the floor: its row is the albedo over pi on what arrives.
        const UnifiedCell& floor = cells.cell(0);
        Line line;
        line.start = Line::Start::INSIDE;
        line.carries = Line::Carries::RADIANCE;
        line.weight = {1, 1, 1};
        line.origin = floor.placement.to_local({0.3, 0.05, 0.2});
        line.direction = floor.placement.to_local_direction({0, -1, 0});
        Notes notes;
        const Answer a = floor.rays.answer(line, notes);
        const Real rho = ALBEDO / PI;

        front::Record record;
        const auto light = [&](Real v) {
            record.steps.push_back({Step::Kind::LIGHT, front::Part::NONE, static_cast<std::uint32_t>(record.light.size())});
            record.light.push_back({v, v, v});
        };
        const auto weights = [&](Real by) {
            const auto first = static_cast<std::uint32_t>(record.weights.size());
            for (front::Weight w : notes.row) {
                w.weight = by * w.weight;
                record.weights.push_back(w);
            }
            return first;
        };
        const auto run = [&](int from, Real divisor, int marks) {
            const auto r = static_cast<std::int32_t>(record.runs.size());
            record.runs.push_back({from, divisor, static_cast<std::uint32_t>(record.steps.size()), r + 1, static_cast<std::uint8_t>(marks)});
            return r;
        };
        const auto event = [&](Real by, bool first, bool doubt) {
            front::ScatteredRead read;
            read.cell = 0;
            read.first = weights(by);
            read.count = static_cast<std::int32_t>(notes.row.size());
            read.at = a.point;
            read.first_event = first;
            read.in_doubt = doubt;
            read.weight = {by, by, by};
            record.steps.push_back({Step::Kind::SCATTERED, front::Part::NONE, static_cast<std::uint32_t>(record.scattered.size())});
            record.scattered.push_back(read);
        };
        const auto ends = [&] {
            record.steps.push_back({Step::Kind::ROW, front::Part::NONE, static_cast<std::uint32_t>(record.rows.size())});
            record.rows.push_back({0, weights(1), static_cast<std::int32_t>(notes.row.size()), front::Row::Kind::EVENT, a.point});
        };
        // The camera's line: its event, the four lines of it, the first of which calibrates, and a sharp branch to a
        // second event. In doubt every line keeps its row, and one goes on past an event without a row.
        const auto build = [&](bool doubt) {
            record.clear();
            record.lines.push_back({0, 0, 0, true, false});
            record.receivers.push_back({0, a.flight_chart, a.point, {}, {0, 1, 0}, false});
            const int camera = run(-1, 1, 0);
            event(1, true, doubt);
            light(LAMP);
            const int mark = Run::CONTINUED | Run::TURNED | (doubt ? Run::IN_DOUBT : 0);
            for (int j = 0; j < LINES * LINES; ++j) {
                const int one = run(camera, LINES * LINES, mark | (j == 0 ? Run::OBSERVING : 0));
                light(FOUND);
                if (j == 0 || doubt) {
                    ends();
                }
                if (doubt && j == 1) {
                    run(one, 1, mark | Run::BEYOND);
                    light(BEYOND);
                }
            }
            run(camera, 1, 0);
            event(BRANCH, false, false);
        };
        const front::LightInputs inputs{&frame.scene(), &solution, nullptr, nullptr, nullptr};
        const front::FlightLight answers(cells, inputs, open_record, options_of()), refuses(cells, inputs, shut_record, options_of());
        ReadStats stats;
        const Real c = rho * SCATTERED, whole = rho * SOLVED;
        for (const bool doubt : {false, true}) {
            build(doubt);
            const front::FlightAnswer f = answers.read(record, 0, nullptr, stats);
            const std::string how = doubt ? "in doubt, with an answer: " : "no doubt: ";
            hold((how + "the line's light").c_str(), f.line.value.x, c + LAMP + FOUND + BRANCH * c);
            hold((how + "C where the line calibrates").c_str(), f.field.x, c);
            hold((how + "the second estimate").c_str(), f.continuation.x, whole);
        }
        const front::FlightAnswer ray = refuses.read(record, 0, nullptr, stats);
        hold("in doubt, without an answer: the Ray rule", ray.line.value.x, whole + LAMP + FOUND + BEYOND / (LINES * LINES));
        hold("  it calibrates nothing", ray.receives, 0);
        hold("  the second event, that was not in doubt: its weight is said to be unknown", ray.line.tally.unknown.x, BRANCH);
        build(false);
        const front::FlightAnswer one = refuses.read(record, 0, nullptr, stats);
        hold("not in doubt, without an answer: one line's estimate", one.line.value.x, whole + LAMP + FOUND);
        hold("events that took it", static_cast<Real>(stats.flight_by_line), 1);
    }

    void two_events() {
        std::printf("a coated floor that mirrors a wall\n");
        CarryCamera camera;
        const FrameResult frame = solved(scene_of(true, false), &camera);
        const front::Complement complement = front::complement_of(frame.carrier(), frame.scene(), frame.solution(), frame.products.get<EntryRelation>(product::KEPT_RELATION));
        // The sun is the empty space's.
        std::vector<SourceCarrier> of(static_cast<std::size_t>(frame.carrier().count()), SourceCarrier::NONE);
        for (int c = 0; c < frame.carrier().count(); ++c) {
            if (frame.carrier().cell(c).source.present()) {
                of[static_cast<std::size_t>(c)] = SourceCarrier::FIELD;
            }
        }
        const auto maps = read_light_maps(frame.carrier(), frame.scene(), LampCounts{}, of, {}, nullptr);
        std::array<LookupPicture, 2> pictures;
        for (const bool by_map : {false, true}) {
            ReadInputs inputs;
            inputs.scene = &frame.scene();
            inputs.solution = &frame.solution();
            inputs.complement = &complement;
            for (const LampSide::LightMap& m : maps) {
                inputs.light_maps.push_back({m.cell, &m.map});
            }
            ReadOptions options = options_of();
            options.arrival = by_map ? ArrivalMode::MAP : ArrivalMode::CONNECT;
            const Reader reader(frame.carrier(), inputs, options);
            pictures[by_map] = lookup_render(reader, frame.carrier(), camera, 1, 1, PencilMode::RASTER);
        }
        hold("maps", static_cast<Real>(maps.size()), 1);
        hold("the case: events behind the coat, as many as pixels or more", pictures[1].stats.flight_chain >= PIXELS * PIXELS, 1);
        Real worst = 0;
        for (std::size_t k = 0; k < pictures[0].mean.size(); ++k) {
            worst = std::max(worst, std::abs(pictures[0].mean[k] - pictures[1].mean[k]));
        }
        hold("the largest difference of a pixel, by the map and by connections", worst, 0);
    }
    void in_steps() {
        std::printf("the coated floor under a sky, in the order of a frame\n");
        CarryCamera camera;
        const FrameResult frame = solved(scene_of(true, true), &camera);
        const Carrier& cells = frame.carrier();
        const front::Complement complement = front::complement_of(cells, frame.scene(), frame.solution(), frame.products.get<EntryRelation>(product::KEPT_RELATION));
        ReadInputs inputs;
        inputs.scene = &frame.scene();
        inputs.solution = &frame.solution();
        inputs.complement = &complement;
        const ReadOptions options = options_of();
        const Reader reader(cells, inputs, options);
        const LookupPicture once = lookup_render(reader, cells, camera, 1, REPETITIONS, PencilMode::RASTER);

        LookupPicture picture = blank_picture(camera.width, camera.height, 1, REPETITIONS);
        const CameraLines view(cells, camera, 1, PencilMode::RASTER, picture.map, picture.map_counts);
        const front::ScatteredBefore before = front::said_of(complement);
        const LightMaps maps(cells, {}, true, 0, options.direct);
        front::WorldInputs asks;
        asks.scene = &frame.scene();
        asks.maps = &maps;
        asks.asks = true;
        const front::World blind(cells, asks, options);
        asks.asks = false;
        asks.scattered = &before;
        const front::World world(cells, asks, options);
        FlightLines lines(view, picture);
        const int n = PIXELS * PIXELS, blocks = (n + BLOCK - 1) / BLOCK;
        const auto end = [&](int b) { return std::min(n, (b + 1) * BLOCK); };
        std::vector<front::Landing> landed(static_cast<std::size_t>(blocks));
        std::vector<front::Record> records(static_cast<std::size_t>(blocks * REPETITIONS));
        std::vector<front::OpenSky> skies(records.size());
        ReadStats stats;
        for (int b = 0; b < blocks; ++b) {
            lines.land(blind, b * BLOCK, end(b), landed[static_cast<std::size_t>(b)], stats);
        }
        const auto known = known_lamps(cells, options, nullptr, picture, BLOCK, landed);
        std::size_t later = 0;
        for (int rep = 0; rep < REPETITIONS; ++rep) {
            for (int b = 0; b < blocks; ++b) {
                const auto k = static_cast<std::size_t>(rep * blocks + b);
                lines.serve(world, rep, b * BLOCK, end(b), landed[static_cast<std::size_t>(b)], records[k], stats, &skies[k],
                            known.get());
                later += skies[k].events.size();
            }
        }
        landed.clear();
        std::vector<char> named(static_cast<std::size_t>(cells.count()));
        for (std::size_t k = 0; k < records.size(); ++k) {
            world.sky(skies[k], records[k], stats);
            records[k].name_cells(&named);
        }
        lines.take_nodes(cells, nullptr);
        const front::Scattered scattered(cells, complement);
        const front::FlightLight light(cells, {&frame.scene(), &frame.solution(), nullptr, nullptr, nullptr}, scattered, options);
        for (int rep = 0; rep < REPETITIONS; ++rep) {
            for (int b = blocks; b-- > 0;) {
                lines.read(light, rep, b * BLOCK, end(b), records[static_cast<std::size_t>(rep * blocks + b)], stats);
            }
            lines.finish(rep, stats);
        }
        Real worst = 0, error = 0, most = 0;
        for (std::size_t k = 0; k < once.mean.size(); ++k) {
            worst = std::max(worst, std::abs(once.mean[k] - picture.mean[k]));
            error = std::max(error, std::abs(once.error[k] - picture.error[k]));
            most = std::max(most, once.error[k]);
        }
        hold("the case: events whose sky came later, as many as lines or more", later >= static_cast<std::size_t>(n * REPETITIONS), 1);
        hold("  the repetitions differ", most > 0, 1);
        hold("cells whose light is read: the floor and the wall", named[0] + named[1], 2);
        hold("the largest difference of a pixel", worst, 0);
        hold("the largest difference of its error", error, 0);
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    by_hand();
    two_events();
    in_steps();
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
