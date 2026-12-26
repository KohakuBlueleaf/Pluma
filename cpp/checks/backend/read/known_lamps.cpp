// What groups of neighbouring events know of the lamps, and the light they take by it (docs/implementation/readers.md 7.1, "What
// neighbours know of a lamp"). A floor under a square lamp, and between them a board, in two cells, that ends over the
// middle of the lamp: at x the lamp is seen beyond -x. (a) A group left of the half shadow is told that the lamp is
// hidden, one right of it that it is whole, one within it neither, and there is no other. (b) The light is that of a
// quadrature over the part seen: to rounding and with no line where the lamp is whole or hidden, in the mean of the draws
// elsewhere, also of the more draws where the groups try for the edge of the half shadow. (c) The same with a floor whose law is no Lambert's, against connections to every point. (d) All of it a
// thousand times as large makes the same claims. (e) Of more lamps than a list holds a few draws have the mean of a
// connection to every one, and so have those of an event that knows nothing, chosen among candidates. (f) In a closed
// room whose walls all send radiance L each point of them takes albedo x L,
// with no line. (g) A lamp that has maps is asked by connections all the same where a group speaks of it, whatever its trial
// found, and read from the maps by an event in no group. (h) Where the one lamp that the event's cell saw is near and so is
// taken for itself, the draws among the others have the mean of a connection to every lamp all the same.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/lamp/lamp_side.hpp"
#include "bolt/backend/read/front/lamps/known_lamps.hpp"
#include "bolt/backend/read/front/lamps/lamps.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int SIDE = 64, TILE = 8, STREAMS = 400, NODES = 200, DRAWS = 16;
    constexpr Real ALBEDO = 0.5, EMITTED = 3, HALF_LAMP = 0.5, STANDARD_ERRORS = 5;
    int failures = 0;

    void hold(const char* what, bool good, const char* numbers) {
        failures += good ? 0 : 1;
        std::printf("  %-70s %s%s\n", what, numbers, good ? "" : "  FAILED");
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

    // The world, and events on it as if a picture of SIDE x SIDE pixels saw them, one a pixel.
    struct World {
        std::vector<UnifiedCell> made;
        std::unique_ptr<Carrier> carrier;
        std::vector<front::Landing> landings{1};

        explicit World(std::shared_ptr<Scene> scene) {
            scene->camera.width = scene->camera.height = 1;
            made = unified_scene(scene, 2, 2, {}, {}).cells;
            std::vector<const UnifiedCell*> cells;
            for (const UnifiedCell& c : made) {
                cells.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(cells);
        }
        // The event of the next pixel: of a line that starts at `from` in the cell and goes along `d`.
        void add(int cell, Vec3 from, Vec3 d) {
            class Nothing final : public Receiver {
                void add(const Unknown&, Colour) override {}
            } nothing;
            Line line;
            line.start = Line::Start::INSIDE;
            line.carries = Line::Carries::RADIANCE;
            line.weight = {1, 1, 1};
            const UnifiedCell& c = made[static_cast<std::size_t>(cell)];
            line.origin = c.placement.to_local(from);
            line.direction = c.placement.to_local_direction(normalize(d));
            front::Landed at;
            at.cell = cell;
            at.answer = c.rays.answer(line, nothing);
            at.point = c.placement.to_world(at.answer.point);
            at.key = mix64(landings[0].events.size());
            if (at.answer.kind != Answer::Kind::EVENT) {
                throw std::runtime_error("a line met no surface");
            }
            landings[0].first_event.push_back(static_cast<std::uint32_t>(landings[0].events.size()));
            landings[0].events.push_back(at);
        }
    };

    struct Light {
        Real mean = 0, error = 0, least = 0;
    };
    // The light of an event from its lamps, over the streams.
    Light light_of(const front::Lamps& lamps, const front::Landed& at, const front::LampGroup* group, ReadStats* stats,
                   int streams) {
        Real sum = 0, squares = 0, least = 0;
        for (int k = 0; k < streams; ++k) {
            bool random = false;
            const Real l = lamps.at_camera_event({at.cell, at.answer, at.point, 1, static_cast<std::uint64_t>(k), at.key, group},
                                                 nullptr, *stats, random).y;
            sum += l;
            squares += l * l;
            least = std::min(least, l);
        }
        const Real n = streams, mean = sum / n;
        return {mean, std::sqrt(std::max(Real(0), squares / n - mean * mean) / n), least};
    }

    // The irradiance at (x, 0, z) of the part of the lamp at height 2 that lies beyond -x.
    Real quadrature(Real x, Real z) {
        const Real lo = std::clamp(-x, -HALF_LAMP, HALF_LAMP), wide = HALF_LAMP - lo;
        Real sum = 0;
        for (int i = 0; i < NODES && wide > 0; ++i) {
            for (int j = 0; j < NODES; ++j) {
                const Real dx = lo + wide * (i + Real(0.5)) / NODES - x,
                           dz = 2 * HALF_LAMP * (j + Real(0.5)) / NODES - HALF_LAMP - z, r2 = dx * dx + dz * dz + 4;
                sum += 4 / (r2 * r2);
            }
        }
        return EMITTED * sum * wide * 2 * HALF_LAMP / (static_cast<Real>(NODES) * NODES);
    }

    struct Claims {
        long whole = 0, hidden = 0, part = 0, wrong = 0;
    };

    // `roughness`: 0, a floor of Lambert's law. `gloss`: a metal, whose lobe is part of the event's response as where it is
    // wide to the cell's squares, seen along the mirror image of the lamp's middle.
    Claims floor_and_board(Real roughness, Real size, bool gloss = false, bool tried = false) {
        const bool rough = roughness > 0;
        auto scene = std::make_shared<Scene>();
        scene->name = "floor, board and lamp";
        scene->materials.resize(3);
        scene->materials[0].rho = {ALBEDO, ALBEDO, ALBEDO};
        if (rough) {
            scene->materials[0].gltf = true;
            scene->materials[0].roughness = roughness;
            scene->materials[0].metallic = gloss ? 1 : 0;
        }
        scene->materials[2].rho = {0, 0, 0};
        scene->materials[2].emitted = {EMITTED, EMITTED, EMITTED};
        const Real s = size;
        region(scene.get(), "floor", {-2 * s, Real(-0.1) * s, -2 * s}, {2 * s, Real(0.1) * s, 2 * s});
        region(scene.get(), "one half", {-4 * s, Real(0.9) * s, -4 * s}, {0, Real(1.1) * s, 0});
        region(scene.get(), "the other", {-4 * s, Real(0.9) * s, 0}, {0, Real(1.1) * s, 4 * s});
        region(scene.get(), "lamp", {-s, Real(1.9) * s, -s}, {s, Real(2.1) * s, s});
        quad(scene.get(), {-2 * s, 0, -2 * s}, {0, 0, 4 * s}, {4 * s, 0, 0}, 0);
        quad(scene.get(), {-4 * s, s, -4 * s}, {4 * s, 0, 0}, {0, 0, 4 * s}, 1);
        quad(scene.get(), {-4 * s, s, 0}, {4 * s, 0, 0}, {0, 0, 4 * s}, 1);
        quad(scene.get(), {-HALF_LAMP * s, 2 * s, -HALF_LAMP * s}, {2 * HALF_LAMP * s, 0, 0}, {0, 0, 2 * HALF_LAMP * s}, 2);
        World world(scene);
        if (gloss) {
            RayPart& rays = world.made[0].rays;
            rays.kernel = [base = rays.kernel, lobe = rays.line_kernel](const Handle& h, const Toward& to) {
                KernelValue k = base(h, to);
                k.value = k.value + lobe(h, 0, to).value_or(KernelValue{}).value;
                return k;
            };
        }
        for (int j = 0; j < SIDE; ++j) {
            for (int i = 0; i < SIDE; ++i) {
                const Vec3 x{s * (Real(-1.5) + 3 * (i + Real(0.5)) / SIDE), 0, s * (Real(-1.5) + 3 * (j + Real(0.5)) / SIDE)};
                const Vec3 d = gloss ? normalize(Vec3{-x.x, -2 * s, -x.z}) : Vec3{0, -1, 0};
                world.add(0, x - (Real(0.05) * s / -d.y) * d, d);
            }
        }
        const SourceIndex index(*world.carrier);
        ReadOptions options;
        front::KnownLamps known(*world.carrier, &index, TILE, DRAWS, 0, 0, true, front::GroupTrials{tried ? options.part_draws : 0, tried, 0});
        known.learn(world.landings, SIDE, 1, SIDE * SIDE, nullptr);
        front::LampIndex lamps;
        lamps.index = &index;
        options.arrival = ArrivalMode::CONNECT;
        options.g_direct = 1;
        options.lamp_draws = DRAWS;
        const LightMaps maps(*world.carrier, {});
        const front::Lamps taken(*world.carrier, maps, options, &lamps);
        Claims claims;
        ReadStats closed, drawn;
        Real apart_closed = 0, apart_drawn = 0, least = 0;
        long in_part = 0;
        const std::vector<front::Landed>& events = world.landings[0].events;
        for (std::size_t k = 0; k < events.size(); ++k) {
            const front::Landed& at = events[k];
            if (at.group == nullptr) {
                ++claims.wrong;
                continue;
            }
            const front::LampGroup& g = *at.group;
            const Real spread = Real(3) / SIDE;
            // The columns of the tile.
            const int first = static_cast<int>(k % SIDE) / TILE * TILE;
            const Real lo = Real(-1.5) + spread * (first + Real(0.5)), hi = lo + spread * (TILE - 1);
            const bool whole = lo >= HALF_LAMP, hidden = hi <= -HALF_LAMP;
            claims.whole += g.whole.size() == 1 ? 1 : 0;
            claims.part += g.rest.size() == 1 ? 1 : 0;
            claims.hidden += g.whole.empty() && g.rest.empty() ? 1 : 0;
            claims.wrong += (g.whole.size() == 1) != whole || (g.whole.empty() && g.rest.empty()) != hidden ? 1 : 0;
            if (k % 7 != 0) {
                continue;
            }
            const Vec3 x = (1 / s) * at.point;
            const bool known_all = whole || hidden;
            in_part += known_all ? 0 : 1;
            if (!rough) {
                const Light l = light_of(taken, at, &g, known_all ? &closed : &drawn, known_all ? 1 : STREAMS);
                least = std::min(least, l.least);
                const Real truth = ALBEDO / PI * quadrature(x.x, x.z);
                // (The quadrature's own error is of the order of its cells' squares.)
                const Real cell = Real(1) / (static_cast<Real>(NODES) * NODES);
                if (known_all) {
                    apart_closed = std::max(apart_closed, std::fabs(l.mean - truth) / (cell * ALBEDO * EMITTED));
                } else {
                    apart_drawn = std::max(apart_drawn, std::fabs(l.mean - truth) / (l.error + cell));
                }
            } else {
                const Light l = light_of(taken, at, &g, known_all ? &closed : &drawn, STREAMS);
                least = std::min(least, l.least);
                const Light every = light_of(taken, at, nullptr, &drawn, STREAMS);
                const Real error = std::sqrt(l.error * l.error + every.error * every.error);
                apart_drawn = std::max(apart_drawn, std::fabs(l.mean - every.mean) / (error + numerics().check_legal_round));
            }
        }
        char text[200];
        std::snprintf(text, sizeof text, "%ld whole, %ld hidden, %ld in part, %ld not as the geometry has it", claims.whole,
                      claims.hidden, claims.part, claims.wrong);
        hold("what the events' groups are told", claims.wrong == 0 && claims.whole > 0 && claims.hidden > 0 && claims.part > 0,
             text);
        std::snprintf(text, sizeof text, "the least %.3g", double(least));
        hold("no light is negative", least >= 0, text);
        std::snprintf(text, sizeof text, "%ld lines", closed.connections);
        hold("whole or hidden: no line", closed.connections == 0, text);
        if (!rough) {
            const Real lines = static_cast<Real>(drawn.connections) / (static_cast<Real>(in_part) * STREAMS);
            std::snprintf(text, sizeof text, "%.2f an event", double(lines));
            if (tried) {
                hold("in part, the edge found by a trial: sixteen lines", lines > 15 && lines <= options.part_draws, text);
            } else {
                hold("in part: four lines, though the lamp is the only one", lines == 4, text);
            }
        }
        if (!rough) {
            std::snprintf(text, sizeof text, "at most %.3g of the square of a node's side", double(apart_closed));
            hold("and the light of the quadrature", apart_closed <= 1, text);
        }
        std::snprintf(text, sizeof text, "at most %.2f standard errors", double(apart_drawn));
        hold(rough ? "against connections alone, the lamp whole, hidden and in part" : "in part: the mean of the draws",
             apart_drawn <= STANDARD_ERRORS, text);
        return claims;
    }

    // The lamp has maps too.
    void beside_maps() {
        auto scene = std::make_shared<Scene>();
        scene->name = "floor, board and lamp";
        scene->materials.resize(3);
        scene->materials[0].rho = {ALBEDO, ALBEDO, ALBEDO};
        scene->materials[2].rho = {0, 0, 0};
        scene->materials[2].emitted = {EMITTED, EMITTED, EMITTED};
        region(scene.get(), "floor", {-2, -0.1, -2}, {2, 0.1, 2});
        region(scene.get(), "board", {-4, 0.9, -4}, {0, 1.1, 4});
        region(scene.get(), "lamp", {-1, 1.9, -1}, {1, 2.1, 1});
        quad(scene.get(), {-2, 0, -2}, {0, 0, 4}, {4, 0, 0}, 0);
        quad(scene.get(), {-4, 1, -4}, {4, 0, 0}, {0, 0, 8}, 1);
        quad(scene.get(), {-HALF_LAMP, 2, -HALF_LAMP}, {2 * HALF_LAMP, 0, 0}, {0, 0, 2 * HALF_LAMP}, 2);
        World world(scene);
        for (int j = 0; j < SIDE; ++j) {
            for (int i = 0; i < SIDE; ++i) {
                world.add(0, {Real(-1.5) + 3 * (i + Real(0.5)) / SIDE, 0.05, Real(-1.5) + 3 * (j + Real(0.5)) / SIDE}, {0, -1, 0});
            }
        }
        const SourceIndex index(*world.carrier);
        ReadOptions options;
        options.arrival = ArrivalMode::MAP;
        options.g_direct = 1;
        options.lamp_draws = DRAWS;
        front::KnownLamps known(*world.carrier, &index, TILE, DRAWS, 0, 0, true, front::GroupTrials{options.part_draws, true, 0});
        known.learn(world.landings, SIDE, 1, SIDE * SIDE, nullptr);
        std::vector<SourceCarrier> of(static_cast<std::size_t>(world.carrier->count()), SourceCarrier::FIELD);
        const auto made = read_light_maps(*world.carrier, PieceScale{0.01, 4}, LampCounts{}, of, {}, nullptr);
        std::vector<ReadLightMap> given;
        for (const LampSide::LightMap& m : made) {
            given.push_back({m.cell, &m.map});
        }
        const LightMaps maps(*world.carrier, given), none(*world.carrier, {});
        front::LampIndex lamps;
        lamps.index = &index;
        const front::Lamps with(*world.carrier, maps, options, &lamps), without(*world.carrier, none, options, &lamps);
        ReadStats grouped, alone, plain;
        Real apart = 0;
        long part = 0;
        const std::vector<front::Landed>& events = world.landings[0].events;
        for (std::size_t k = 0; k < events.size(); k += 7) {
            const front::Landed& at = events[k];
            apart = std::max(apart, std::fabs(light_of(with, at, at.group, &grouped, 4).mean - light_of(without, at, at.group, &plain, 4).mean));
            light_of(with, at, nullptr, &alone, 4);
            part += at.group->rest.empty() ? 0 : 1;
        }
        char text[200];
        std::snprintf(text, sizeof text, "%zu maps; %ld events in part", given.size(), part);
        hold("the case", !given.empty() && part > 0, text);
        std::snprintf(text, sizeof text, "%.3g apart, %ld look-ups", double(apart), long(grouped.arrival_map));
        hold("events in a group: the light of the connections, and no map", apart == 0 && grouped.arrival_map == 0, text);
        std::snprintf(text, sizeof text, "%ld look-ups, %ld lines", long(alone.arrival_map), alone.connections);
        hold("events in none: by the maps", alone.arrival_map > 0 && alone.connections == 0, text);
    }

    // More lamps than a list holds, over the same board: few draws by the groups against a connection to every lamp.
    void many_lamps() {
        constexpr int ROW = 10, FEW = 6;
        auto scene = std::make_shared<Scene>();
        scene->name = "floor, board and many lamps";
        scene->materials.resize(3);
        scene->materials[0].rho = {ALBEDO, ALBEDO, ALBEDO};
        scene->materials[2].rho = {0, 0, 0};
        scene->materials[2].emitted = {EMITTED, EMITTED, EMITTED};
        region(scene.get(), "floor", {-2, -0.1, -2}, {2, 0.1, 2});
        region(scene.get(), "board", {-4, 0.9, -4}, {0, 1.1, 4});
        quad(scene.get(), {-2, 0, -2}, {0, 0, 4}, {4, 0, 0}, 0);
        quad(scene.get(), {-4, 1, -4}, {4, 0, 0}, {0, 0, 8}, 1);
        for (int k = 0; k < ROW * ROW; ++k) {
            const Real x = Real(-1.6) + Real(0.32) * (k % ROW), z = Real(-1.6) + Real(0.32) * (k / ROW);
            region(scene.get(), "lamp", {x, 1.9, z}, {x + Real(0.3), 2.1, z + Real(0.3)});
            quad(scene.get(), {x + Real(0.05), 2, z + Real(0.05)}, {0.2, 0, 0}, {0, 0, 0.2}, 2);
        }
        World world(scene);
        for (int j = 0; j < SIDE; ++j) {
            for (int i = 0; i < SIDE; ++i) {
                world.add(0, {Real(-1.5) + 3 * (i + Real(0.5)) / SIDE, 0.05, Real(-1.5) + 3 * (j + Real(0.5)) / SIDE}, {0, -1, 0});
            }
        }
        const SourceIndex index(*world.carrier);
        front::LampIndex lamps;
        lamps.index = &index;
        // Some of them, as if the floor's faces had seen them.
        for (int c = 2; c < ROW * ROW; c += 3) {
            lamps.seen[0].push_back(c);
        }
        front::KnownLamps known(*world.carrier, &index, TILE, FEW, 0, 0);
        known.learn(world.landings, SIDE, 1, SIDE * SIDE, &lamps.seen);
        ReadOptions few, all;
        few.arrival = all.arrival = ArrivalMode::CONNECT;
        few.g_direct = all.g_direct = 1;
        few.lamp_draws = FEW;
        const LightMaps maps(*world.carrier, {});
        const front::Lamps drawn(*world.carrier, maps, few, &lamps), every(*world.carrier, maps, all, &lamps);
        ReadStats stats, other;
        long closed = 0, whole = 0, part = 0, events = 0;
        Real apart = 0, sum = 0, sum_every = 0, squares = 0, apart_alone = 0, sum_alone = 0, squares_alone = 0;
        for (std::size_t k = 0; k < world.landings[0].events.size(); k += 23) {
            const front::Landed& at = world.landings[0].events[k];
            for (const front::LampGroup::Rest& r : at.group->rest) {
                (r.cell < 0 ? closed : part) += 1;
            }
            whole += static_cast<long>(at.group->whole.size());
            const Light l = light_of(drawn, at, at.group, &stats, STREAMS), e = light_of(every, at, nullptr, &other, STREAMS);
            const Real error = std::sqrt(l.error * l.error + e.error * e.error);
            apart = std::max(apart, std::fabs(l.mean - e.mean) / (error + numerics().check_legal_round));
            const Light alone = light_of(drawn, at, nullptr, &other, STREAMS);
            const Real error_alone = std::sqrt(alone.error * alone.error + e.error * e.error);
            apart_alone = std::max(apart_alone, std::fabs(alone.mean - e.mean) / (error_alone + numerics().check_legal_round));
            sum_alone += alone.mean;
            squares_alone += error_alone * error_alone;
            sum += l.mean;
            sum_every += e.mean;
            squares += error * error;
            ++events;
        }
        char text[200];
        std::snprintf(text, sizeof text, "%ld whole, %ld in part, %ld branches left closed", whole, part, closed);
        hold("a list holds all kinds", whole > 0 && part > 0 && closed > 0, text);
        std::snprintf(text, sizeof text, "at most %.2f standard errors, all events together %.2f; %.2f draws an event",
                      double(apart), double(std::fabs(sum - sum_every) / std::sqrt(squares)),
                      double(stats.lamps_drawn) / double(events * STREAMS));
        hold("few draws against a connection to every lamp",
             apart <= STANDARD_ERRORS && std::fabs(sum - sum_every) <= STANDARD_ERRORS * std::sqrt(squares), text);
        std::snprintf(text, sizeof text, "at most %.2f standard errors, all events together %.2f", double(apart_alone),
                      double(std::fabs(sum_alone - sum_every) / std::sqrt(squares_alone)));
        hold("the same without a group, among candidates",
             apart_alone <= STANDARD_ERRORS && std::fabs(sum_alone - sum_every) <= STANDARD_ERRORS * std::sqrt(squares_alone), text);
    }

    // A wide lamp over the board's edge, the only one that the floor's faces saw and near to it, and small ones about it.
    void one_seen_and_near() {
        constexpr int ROW = 10, FEW = 6, WIDE = 2;
        constexpr Real HALF_WIDE = 0.8, NEAR = 0.02;
        auto scene = std::make_shared<Scene>();
        scene->name = "floor, board, a wide lamp and small ones";
        scene->materials.resize(4);
        scene->materials[0].rho = {ALBEDO, ALBEDO, ALBEDO};
        scene->materials[2].rho = scene->materials[3].rho = {0, 0, 0};
        scene->materials[2].emitted = {EMITTED, EMITTED, EMITTED};
        // (Dim, so that the light of the small ones is told.)
        scene->materials[3].emitted = {EMITTED / 100, EMITTED / 100, EMITTED / 100};
        region(scene.get(), "floor", {-2, -0.1, -2}, {2, 0.1, 2});
        region(scene.get(), "board", {-4, 0.9, -4}, {0, 1.1, 4});
        region(scene.get(), "wide lamp", {Real(-0.85), 1.9, Real(-0.85)}, {Real(0.85), 2.1, Real(0.85)});
        quad(scene.get(), {-2, 0, -2}, {0, 0, 4}, {4, 0, 0}, 0);
        quad(scene.get(), {-4, 1, -4}, {4, 0, 0}, {0, 0, 8}, 1);
        quad(scene.get(), {-HALF_WIDE, 2, -HALF_WIDE}, {2 * HALF_WIDE, 0, 0}, {0, 0, 2 * HALF_WIDE}, 3);
        for (int k = 0; k < ROW * ROW; ++k) {
            const Real x = Real(-1.6) + Real(0.32) * (k % ROW), z = Real(-1.6) + Real(0.32) * (k / ROW);
            if (std::max(std::fabs(x + Real(0.15)), std::fabs(z + Real(0.15))) > Real(1.01)) {
                region(scene.get(), "lamp", {x, 1.9, z}, {x + Real(0.3), 2.1, z + Real(0.3)});
                quad(scene.get(), {x + Real(0.05), 2, z + Real(0.05)}, {0.2, 0, 0}, {0, 0, 0.2}, 2);
            }
        }
        World world(scene);
        for (int j = 0; j < SIDE; ++j) {
            for (int i = 0; i < SIDE; ++i) {
                world.add(0, {Real(-1.5) + 3 * (i + Real(0.5)) / SIDE, 0.05, Real(-1.5) + 3 * (j + Real(0.5)) / SIDE}, {0, -1, 0});
            }
        }
        const SourceIndex index(*world.carrier);
        front::LampIndex lamps;
        lamps.index = &index;
        lamps.seen[0].push_back(WIDE);
        front::KnownLamps known(*world.carrier, &index, TILE, FEW, 0, 0);
        known.learn(world.landings, SIDE, 1, SIDE * SIDE, &lamps.seen);
        ReadOptions few, all;
        few.arrival = all.arrival = ArrivalMode::CONNECT;
        few.g_direct = all.g_direct = 1;
        few.lamp_draws = FEW;
        few.lamp_near = NEAR;
        const LightMaps maps(*world.carrier, {});
        const front::Lamps drawn(*world.carrier, maps, few, &lamps), every(*world.carrier, maps, all, &lamps);
        ReadStats stats, other;
        long events = 0, no_number = 0;
        Real apart = 0, sum = 0, sum_every = 0, squares = 0;
        for (std::size_t k = 0; k < world.landings[0].events.size(); k += 23) {
            const front::Landed& at = world.landings[0].events[k];
            const std::vector<front::LampGroup::Rest>& rest = at.group->rest;
            if (rest.size() < 2 || std::none_of(rest.begin(), rest.end(), [](const front::LampGroup::Rest& r) { return r.seen; })) {
                continue;
            }
            const Light l = light_of(drawn, at, at.group, &stats, STREAMS), e = light_of(every, at, nullptr, &other, STREAMS);
            const Real error = std::sqrt(l.error * l.error + e.error * e.error);
            no_number += std::isfinite(l.mean) ? 0 : 1;
            apart = std::max(apart, std::fabs(l.mean - e.mean) / (error + numerics().check_legal_round));
            sum += l.mean;
            sum_every += e.mean;
            squares += error * error;
            ++events;
        }
        char text[200];
        std::snprintf(text, sizeof text, "%ld events, %.2f near lamps an event", events,
                      double(stats.lamps_near) / double(std::max(events, 1L) * STREAMS));
        hold("the one seen lamp is near, others are drawn", events > 0 && stats.lamps_near == events * STREAMS && stats.lamps_drawn > 0, text);
        std::snprintf(text, sizeof text, "%.4f of the light; at most %.2f standard errors, all events together %.2f; %ld no number",
                      double(sum / sum_every), double(apart), double(std::fabs(sum - sum_every) / std::sqrt(squares)), no_number);
        hold("its draws against a connection to every lamp",
             no_number == 0 && apart <= STANDARD_ERRORS && std::fabs(sum - sum_every) <= STANDARD_ERRORS * std::sqrt(squares), text);
    }

    void furnace() {
        auto scene = std::make_shared<Scene>();
        scene->name = "furnace";
        scene->materials.resize(1);
        scene->materials[0].rho = {ALBEDO, ALBEDO, ALBEDO};
        scene->materials[0].emitted = {EMITTED, EMITTED, EMITTED};
        region(scene.get(), "room", {-1.2, -1.2, -1.2}, {1.2, 1.2, 1.2});
        for (int a = 0; a < 3; ++a) {
            const Vec3 axis[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
            const Vec3 n = axis[a], u = axis[(a + 1) % 3], v = axis[(a + 2) % 3];
            // Its normals look into the room.
            quad(scene.get(), -1.0 * n - u - v, 2.0 * u, 2.0 * v, 0);
            quad(scene.get(), n - u - v, 2.0 * v, 2.0 * u, 0);
        }
        World world(scene);
        for (int j = 0; j < SIDE; ++j) {
            for (int i = 0; i < SIDE; ++i) {
                const Real z = 1 - 2 * (j + Real(0.5)) / SIDE, r = std::sqrt(1 - z * z), phi = 2 * PI * (i + Real(0.5)) / SIDE;
                world.add(0, {0, 0, 0}, {r * std::cos(phi), z, r * std::sin(phi)});
            }
        }
        const SourceIndex index(*world.carrier);
        front::KnownLamps known(*world.carrier, &index, TILE, DRAWS, 0, 0);
        known.learn(world.landings, SIDE, 1, SIDE * SIDE, nullptr);
        front::LampIndex lamps;
        lamps.index = &index;
        ReadOptions options;
        options.arrival = ArrivalMode::CONNECT;
        options.g_direct = 1;
        options.lamp_draws = DRAWS;
        const LightMaps maps(*world.carrier, {});
        const front::Lamps taken(*world.carrier, maps, options, &lamps);
        ReadStats stats;
        Real apart = 0;
        for (const front::Landed& at : world.landings[0].events) {
            apart = std::max(apart, std::fabs(light_of(taken, at, at.group, &stats, 1).mean / (ALBEDO * EMITTED) - 1));
        }
        char text[200];
        std::snprintf(text, sizeof text, "at most %.3g of it off, %ld lines", double(apart), stats.connections);
        hold("in the closed room: albedo x radiance", apart <= std::sqrt(numerics().check_legal_round) && stats.connections == 0,
             text);
    }

}  // namespace

int main() {
    std::printf("a floor of Lambert's law\n");
    const Claims one = floor_and_board(0, 1);
    std::printf("the same, by a trial for the edge\n");
    const Claims tried = floor_and_board(0, 1, false, true);
    hold("the same claims", one.whole == tried.whole && one.hidden == tried.hidden && one.part == tried.part, "");
    std::printf("a rough floor\n");
    floor_and_board(1, 1);
    std::printf("a glossy floor\n");
    floor_and_board(0.2, 1);
    std::printf("a floor of metal that mirrors the lamp's middle\n");
    floor_and_board(0.3, 1, true);
    std::printf("a floor of Lambert's law, a thousand times as large\n");
    const Claims large = floor_and_board(0, 1000);
    hold("the same claims", one.whole == large.whole && one.hidden == large.hidden && one.part == large.part, "");
    std::printf("a lamp that has maps\n");
    beside_maps();
    std::printf("many lamps\n");
    many_lamps();
    std::printf("the one seen lamp near\n");
    one_seen_and_near();
    std::printf("a furnace\n");
    furnace();
    std::printf("%s\n", failures == 0 ? "all hold" : "NOT GOOD");
    return failures;
}
