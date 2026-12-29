// Of the lines of a narrow lobe one goes on, picked by its weight, or a few where the lobe is most of the response
// (docs/implementation/read.md 7.1; one_by_weight, by_weight). A plate of
// rough metal, whose lobe is narrower than a direction square, seen steeply and at a flat angle. (a) The pick alone: every
// line has the chance of its weight, one that weighs nothing none, and chance times factor is 1; of several picks the
// factors bring every line its weight in the mean and all their weight at every time. (b) In a sky of radiance 1
// the one line brings what all of the lobe's do together, to rounding, at every event and every time: nothing is left to
// the draw. (c) Under a lamp that the line may hit and that is asked through the lobe as well, the mean is that of all.
// (d) Under an even sky that a board hides in part the light is that of all lines of the lattice, those that pass the
// board, in the mean; with a group of events, too, which is told of the sky, and sends fewer lines. (e) The same plate as
// a dielectric in a strong sun, which gives it more than the sky could through its lobe: it does not ask, its one line
// finds the sky, and the mean is the same. (f) How many lines go on, by the lobe's part in what the event answers to: one
// of a white dielectric, several of a brown one, whose lobe is most of its blue and not of its red, several of metal.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "bolt/backend/read/front/lamps/known_lamps.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int EVENTS = 40, STREAMS = 4000, NUMBERS = 1 << 16;
    constexpr Real REFLECTED = 0.9, ROUGHNESS = 0.2, EMITTED = 3, STANDARD_ERRORS = 5;
    int failures = 0;

    void hold(const char* what, bool good, const char* numbers) {
        failures += good ? 0 : 1;
        std::printf("  %-76s %s%s\n", what, numbers, good ? "" : "  FAILED");
    }

    void quad(Scene* s, Vec3 at, Vec3 u, Vec3 v, int material) {
        for (const auto& corners :
             {std::array<Vec3, 3>{at, at + u, at + u + v}, std::array<Vec3, 3>{at, at + u + v, at + v}}) {
            Triangle t;
            t.p = corners;
            t.material = material;
            s->triangles.push_back(t);
        }
    }
    void region(Scene* s, const char* name, Vec3 lo, Vec3 hi) {
        s->regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)});
    }

    // Under a sky of radiance 1, or under a lamp that stands upright behind the plate and looks at it.
    std::shared_ptr<Scene> scene_of(bool lamp) {
        auto s = std::make_shared<Scene>();
        s->name = "plate";
        s->camera.width = s->camera.height = 1;
        s->materials.resize(2);
        s->materials[0].rho = {REFLECTED, REFLECTED, REFLECTED};
        s->materials[0].gltf = true;
        s->materials[0].metallic = 1;
        s->materials[0].roughness = ROUGHNESS;
        s->materials[1].rho = {0, 0, 0};
        s->materials[1].emitted = {EMITTED, EMITTED, EMITTED};
        region(s.get(), "plate", {-1, -0.1, -1}, {1, 0.1, 1});
        quad(s.get(), {-1, 0, -1}, {0, 0, 2}, {2, 0, 0}, 0);
        if (lamp) {
            region(s.get(), "lamp", {1.5, 0.2, -1}, {1.7, 1.2, 1});
            quad(s.get(), {1.6, 0.2, -1}, {0, 0, 2}, {0, 1, 0}, 1);
        } else {
            s->environment = {1, 1, 1};
        }
        return s;
    }

    // A board over the half of the plate where x is above 0, black, at height BOARD.
    constexpr Real BOARD = 1, WIDE = 4;
    std::shared_ptr<Scene> under_a_board(bool sun) {
        auto s = scene_of(false);
        if (sun) {
            s->materials[0].metallic = 0;
            DirectionalLamp lamp{};
            lamp.direction = normalize(Vec3{0.3, -1, 0});
            lamp.irradiance = {30, 30, 30};
            s->directionals.push_back(lamp);
        }
        s->materials[1].emitted = {0, 0, 0};
        region(s.get(), "board", {0, BOARD - Real(0.05), -WIDE}, {WIDE, BOARD + Real(0.05), WIDE});
        quad(s.get(), {0, BOARD, -WIDE}, {WIDE, 0, 0}, {0, 0, 2 * WIDE}, 1);
        return s;
    }

    Real light_of(const front::Record& record) {
        std::vector<Real> share(record.runs.size());
        Real sum = 0;
        for (std::size_t r = 0; r < record.runs.size(); ++r) {
            const front::Run& run = record.runs[r];
            share[r] = (run.from < 0 ? Real(1) : share[static_cast<std::size_t>(run.from)]) / run.divisor;
            for (std::uint32_t s = run.first_step; s < record.steps_end(r); ++s) {
                if (record.steps[s].kind == front::Step::Kind::LIGHT) {
                    sum += share[r] * record.light[record.steps[s].at].y;
                }
            }
        }
        return sum;
    }

    void the_pick() {
        const std::array<Real, 6> weights{0, 3, 0, 1, 4, 0};
        std::array<long, 6> times{};
        Real apart = 0;
        for (int k = 0; k < NUMBERS; ++k) {
            const GoesOn g = one_by_weight(7, 6, (k + Real(0.5)) / NUMBERS, [&](int i) { return weights[static_cast<std::size_t>(i - 7)]; });
            const auto j = static_cast<std::size_t>(g.index - 7);
            ++times[j];
            apart = std::max(apart, std::fabs(g.factor * weights[j] - 8));
        }
        Real off = 0;
        for (std::size_t j = 0; j < weights.size(); ++j) {
            off = std::max(off, std::fabs(static_cast<Real>(times[j]) / NUMBERS - weights[j] / 8));
        }
        char text[200];
        std::snprintf(text, sizeof text, "chances off by %.2g, the weight by %.2g", double(off), double(apart));
        hold("weights 0 3 0 1 4 0", off <= Real(1) / NUMBERS && apart <= numerics().check_legal_round * 8, text);
        hold("the last number there is falls on one that weighs", one_by_weight(0, 6, std::nextafter(Real(1), Real(0)), [&](int i) { return weights[static_cast<std::size_t>(i)]; }).index == 4, "");
        std::array<Real, 6> brought{};
        Real unlike = 0;
        for (int k = 0; k < NUMBERS; ++k) {
            Real all = 0;
            by_weight(7, 6, 5, (k + Real(0.5)) / NUMBERS, [&](int i) { return weights[static_cast<std::size_t>(i - 7)]; },
                      [&](const GoesOn& g) {
                          const auto j = static_cast<std::size_t>(g.index - 7);
                          brought[j] += g.factor * weights[j] / NUMBERS;
                          all += g.factor * weights[j];
                      });
            unlike = std::max(unlike, std::fabs(all - 8));
        }
        off = 0;
        for (std::size_t j = 0; j < weights.size(); ++j) {
            off = std::max(off, std::fabs(brought[j] - weights[j]));
        }
        std::snprintf(text, sizeof text, "each off by %.2g in the mean, all together by %.2g", double(off), double(unlike));
        // (A sum of so many roundings of one size, which may all go one way.)
        hold("five picks of them", off <= Real(NUMBERS) * std::numeric_limits<Real>::epsilon() && unlike <= numerics().check_legal_round * 8, text);
        hold("nothing weighs anything", one_by_weight(0, 6, 0.5, [](int) { return Real(0); }).factor == 0, "");
    }

    void a_plate(bool lamp) {
        const UnifiedScene made = unified_scene(scene_of(lamp), 8, 4, {}, {});
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : made.cells) {
            cells.push_back(&c);
        }
        const Carrier bare(cells);
        gaze::AssetStore store;
        gaze::World held(bare, {4, 4, 16, 1}, 1, store);
        cells[0] = &held.asset(0).bound;
        const Carrier carrier(cells);
        const LightMaps maps(carrier, {});
        ReadOptions options;
        options.strategy = ReadStrategy::RAY;
        options.push = 1;
        options.gather = GatherMode::SPLIT;
        options.arrival = ArrivalMode::CONNECT;
        options.g = options.g_direct = 1;
        options.max_events = 4;
        options.max_steps = 32;
        front::WorldInputs in;
        in.maps = &maps;
        options.lobes = 1;
        const front::World one(carrier, in, options);
        options.lobes = 0;
        const front::World all(carrier, in, options);
        ReadStats stats;
        const auto light = [&](const front::World& world, int k, int r) {
            // From steep to flat.
            const Real slope = Real(0.15) + Real(1.35) * (k + Real(0.5)) / EVENTS;
            FirstMeeting m;
            m.direction = {std::cos(slope), -std::sin(slope), 0};
            m.origin = Vec3{Real(0.3) * std::cos(Real(k)), 0, Real(0.3) * std::sin(Real(k))} - (Real(0.05) / std::sin(slope)) * m.direction;
            m.cell = m.inside = 0;
            front::Landing landing;
            front::Record record;
            world.land(m, static_cast<std::uint64_t>(k), r, landing, stats);
            // (A line that comes to the lamp has an event there.)
            if (landing.events.empty() || landing.events[0].answer.handle.lattice < 2) {
                return Real(-1);
            }
            world.serve(landing, 0, record, stats);
            return light_of(record);
        };
        char text[200];
        if (!lamp) {
            Real apart = 0, least = 1;
            bool narrow = true;
            for (int k = 0; k < EVENTS; ++k) {
                for (int r = 0; r < 20; ++r) {
                    const Real a = light(one, k, r), b = light(all, k, r);
                    narrow = narrow && b >= 0;
                    apart = std::max(apart, std::fabs(a / b - 1));
                    least = std::min(least, a);
                }
            }
            std::snprintf(text, sizeof text, "at most %.2g of it off, the least light %.3f", double(apart), double(least));
            hold("the case: a lobe of many lines at every event", narrow, "");
            hold("one line brings what all bring", apart <= numerics().check_legal_round * 100 && least > Real(0.5), text);
            return;
        }
        Real apart = 0, sum = 0, sum_all = 0, squares = 0;
        for (int k = 0; k < EVENTS; k += 3) {
            Real mean = 0, other = 0, square = 0;
            for (int r = 0; r < STREAMS; ++r) {
                const Real a = light(one, k, r), b = light(all, k, r);
                mean += a / STREAMS;
                other += b / STREAMS;
                square += (a - b) * (a - b) / STREAMS;
            }
            const Real error = std::sqrt(std::max(Real(0), square - (mean - other) * (mean - other)) / STREAMS);
            apart = std::max(apart, error > 0 ? std::fabs(mean - other) / error : Real(0));
            sum += mean;
            sum_all += other;
            squares += error * error;
        }
        std::snprintf(text, sizeof text, "%.5f of it, %.2f errors; an event at most %.2f errors", double(sum / sum_all),
                      double(std::fabs(sum - sum_all) / std::sqrt(squares)), double(apart));
        hold("the mean of one line and one connection is that of all", sum_all > 0 && apart <= STANDARD_ERRORS && std::fabs(sum - sum_all) <= STANDARD_ERRORS * std::sqrt(squares), text);
    }

    void a_board(bool sun) {
        constexpr int SIDE = 8, DRAWS = 16, ROWS = 16, TIMES = 1500;
        const UnifiedScene made = unified_scene(under_a_board(sun), 8, 4, {}, {});
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : made.cells) {
            cells.push_back(&c);
        }
        const Carrier bare(cells);
        gaze::AssetStore store;
        gaze::World held(bare, {4, 4, 16, 1}, 1, store);
        cells[0] = &held.asset(0).bound;
        const Carrier carrier(cells);
        const LightMaps maps(carrier, {});
        ReadOptions options;
        options.strategy = ReadStrategy::RAY;
        options.push = 1;
        options.gather = GatherMode::SPLIT;
        options.arrival = ArrivalMode::CONNECT;
        options.g = options.g_direct = 1;
        options.sky_draws = DRAWS;
        options.max_events = 4;
        options.max_steps = 32;
        options.lobes = 1;
        front::WorldInputs in;
        in.maps = &maps;
        const front::World world(carrier, in, options);
        const front::Lamps lamps(carrier, maps, options, nullptr);
        const UnifiedCell& plate = *cells[0];
        // A camera line to the pixel `k`; seen so that the lobe looks to the board's edge.
        const auto from = [&](int k) {
            FirstMeeting m;
            const Vec3 x{Real(-0.8) + Real(0.05) * (k % SIDE), 0, Real(0.05) * (k / SIDE)};
            // (A dielectric has a narrow lobe at a flat angle alone; it looks to the board's far edge then.)
            m.direction = normalize(Vec3{sun ? Real(4) : Real(0.75), -1, 0.1});
            m.origin = x - Real(0.05) * m.direction;
            m.cell = m.inside = 0;
            return m;
        };
        ReadStats landing_stats, alone, together;
        std::vector<front::Landing> landings(1);
        for (int k = 0; k < SIDE * SIDE; ++k) {
            world.land(from(k), static_cast<std::uint64_t>(k), 0, landings[0], landing_stats);
        }
        front::KnownLamps known(carrier, nullptr, SIDE, DRAWS, ROWS, DRAWS);
        known.learn(landings, SIDE, 1, SIDE * SIDE, nullptr);
        Real apart = 0, sum = 0, truth = 0, whole = 0, squares = 0, squares_of_one = 0, least = 1e9;
        for (int k = 0; k < SIDE * SIDE; k += 13) {
            for (const bool grouped : {false, true}) {
                Real mean = 0, square = 0;
                for (int r = 0; r < TIMES; ++r) {
                    front::Landing landing;
                    front::Record record;
                    world.land(from(k), static_cast<std::uint64_t>(k), r, landing, landing_stats);
                    front::Landed& at = landing.events[0];
                    // The whole lattice, by hand: the board hides what passes height BOARD beyond x = 0.
                    Real passes = 0, all = 0;
                    for (int i = at.answer.lines - at.answer.handle.lattice; i < at.answer.lines; ++i) {
                        const LineDraw d = plate.rays.line(at.answer.handle, i, {0.5, 0.5});
                        const Vec3 w = plate.placement.to_world_direction(d.direction);
                        all += d.weight.y;
                        const Vec3 y = at.point + (BOARD / std::max(w.y, Real(1e-6))) * w;
                        passes += y.x > 0 && y.x < WIDE && std::fabs(y.z) < WIDE ? Real(0) : d.weight.y;
                    }
                    if (grouped) {
                        known.recognise(k, landing);
                    }
                    // What the event has straight, by the same numbers.
                    bool random = false;
                    const Real direct =
                        lamps.at_camera_event({at.cell, at.answer, at.point, at.stream, at.sample, at.key, at.group}, nullptr,
                                              landing_stats, random).y;
                    least = std::min(least, direct);
                    world.serve(landing, 0, record, grouped ? together : alone);
                    const Real apart_here = light_of(record) - direct - passes;
                    mean += apart_here / TIMES;
                    square += apart_here * apart_here / TIMES;
                    sum += apart_here;
                    truth += passes;
                    whole += all;
                    // One line brings all of the lobe or nothing.
                    squares += apart_here * apart_here;
                    squares_of_one += passes * (all - passes);
                }
                const Real error = std::sqrt(std::max(Real(0), square - mean * mean) / TIMES);
                apart = std::max(apart, error > 0 ? std::fabs(mean) / error : Real(0));
            }
        }
        char text[200];
        std::snprintf(text, sizeof text, "%.2f of it passes", double(truth / whole));
        hold("the case: the board hides a part of what the lobe sees", truth > Real(0.2) * whole && truth < Real(0.8) * whole, text);
        std::snprintf(text, sizeof text, "%.5f of it off, an event at most %.2f errors", double(sum / truth), double(apart));
        hold("the light of the whole lattice", apart <= STANDARD_ERRORS && std::fabs(sum / truth) < Real(0.01), text);
        const Real scatter = std::sqrt(squares / squares_of_one);
        std::snprintf(text, sizeof text, "%.2f of that of one line", double(scatter));
        if (sun) {
            hold("the case: more light straight than through the lobe", least > whole / (2 * TIMES * 5), "");
            hold("it is one line that finds the sky", scatter > Real(0.8), text);
            return;
        }
        hold("the scatter", scatter < Real(0.5), text);
        std::snprintf(text, sizeof text, "%ld without, %ld with", alone.connections, together.connections);
        hold("a group sends fewer lines", together.connections < alone.connections, text);
    }

    // The lines of its lobe that a camera event of a plate of that colour sends on, seen at a flat angle; at most.
    void how_many(const char* what, Vec3 colour, Real metallic, bool several) {
        auto scene = scene_of(false);
        scene->materials[0].rho = colour;
        scene->materials[0].metallic = metallic;
        const UnifiedScene made = unified_scene(scene, 8, 4, {}, {});
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : made.cells) {
            cells.push_back(&c);
        }
        const Carrier bare(cells);
        gaze::AssetStore store;
        gaze::World held(bare, {4, 4, 16, 1}, 1, store);
        cells[0] = &held.asset(0).bound;
        const Carrier carrier(cells);
        const LightMaps maps(carrier, {});
        ReadOptions options;
        options.strategy = ReadStrategy::RAY;
        options.push = 1;
        options.gather = GatherMode::SPLIT;
        options.arrival = ArrivalMode::CONNECT;
        options.g = options.g_direct = 1;
        options.max_events = 4;
        options.max_steps = 32;
        options.lobes = 1;
        front::WorldInputs in;
        in.maps = &maps;
        const front::World world(carrier, in, options);
        ReadStats stats;
        const UnifiedCell& plate = *cells[0];
        FirstMeeting m;
        m.direction = normalize(Vec3{4, -1, 0.1});
        m.origin = Vec3{0, 0, 0} - Real(0.05) * m.direction;
        m.cell = m.inside = 0;
        long most = 0;
        bool red = false, blue = false;
        for (int k = 0; k < EVENTS; ++k) {
            front::Landing landing;
            const long before = stats.chain_lines;
            world.land(m, static_cast<std::uint64_t>(k), 0, landing, stats);
            const Answer& a = landing.events[0].answer;
            Colour lobe{};
            for (int i = a.lines - a.handle.lattice; i < a.lines; ++i) {
                lobe = lobe + plate.rays.line(a.handle, i, {0.5, 0.5}).weight;
            }
            const Colour broad = plate.rays.line(a.handle, a.lines, {0.5, 0.5}).weight;
            red = red || lobe.x > broad.x;
            blue = blue || lobe.z > broad.z;
            most = std::max(most, stats.chain_lines - before);
        }
        char text[200];
        std::snprintf(text, sizeof text, "%ld; the lobe is %s of the red, %s of the blue", most, red ? "most" : "less", blue ? "most" : "less");
        hold(what, several ? most > 1 && most <= 8 && blue : most == 1 && !blue && !red, text);
    }

}  // namespace

int main() {
    std::printf("the pick\n");
    the_pick();
    std::printf("a plate under an even sky\n");
    a_plate(false);
    std::printf("a plate before a lamp\n");
    a_plate(true);
    std::printf("a plate under an even sky and a board\n");
    a_board(false);
    std::printf("the same in the sun, as a dielectric\n");
    a_board(true);
    std::printf("the lines that go on\n");
    how_many("white, a dielectric", {REFLECTED, REFLECTED, REFLECTED}, 0, false);
    how_many("brown, a dielectric", {REFLECTED, Real(0.3), Real(0.02)}, 0, true);
    how_many("metal", {REFLECTED, REFLECTED, REFLECTED}, 1, true);
    std::printf("%s\n", failures == 0 ? "all hold" : "NOT GOOD");
    return failures;
}
