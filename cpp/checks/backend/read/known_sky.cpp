// What groups of neighbouring events know of the sky and of a sun, and the light they take by it (docs/implementation/readers.md
// 7.1, "What neighbours know of the sky"). (a) The moments of the parts are their integrals, and the polygon of a square
// holds it. (b) A floor of Lambert's law under an open even sky takes albedo x radiance, to rounding and with no line. (c)
// Under a board that ends over its middle, and under a sky with a bright spot, level or tilted, Lambert's or rough: the
// mean is that of the sky's own law with every line, whatever a group was told; and no draw's light is negative, where a
// gloss peaks at the middle of a square too. (d) A sun over the board: a group is told
// that it is whole, hidden or neither, as the board's shadow has it, and the light goes with it. (e) A thousand times as
// large the claims are the same. (f) By a trial of a few lines
// the tiles on the edge of the board's shadow are told apart from the others in part. There an event has the sun's light
// by the part of its disc that the board leaves, a segment of a circle, and its scatter is a fraction of that of one draw,
// which is all or nothing. A thin edge at the border of a tile may be missed: that costs scatter and not the mean. The
// others in part, and all of a sun without a disc, send one line. (g) Through a roof of many
// planes, of which nothing is proven, the sky shows by one hole, far for the size of a tile: the lines of the tiles find it, the draws go there, with
// the same mean and as many lines, and their scatter is a fraction of what it is without.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/source_index.hpp"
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
    using Sun = front::SkyOfGroup::Sun;

    constexpr int ROOF = 40, SIDE = 64, TILE = 8, STREAMS = 600, DRAWS = 16, ROWS = 16, WIDTH = 64, HEIGHT = 32, POINTS = 200000;
    constexpr Real ALBEDO = 0.5, EVEN = 3, STANDARD_ERRORS = 5, GLOW = 20, HALF_ANGLE = 0.05;
    int failures = 0;

    void hold(const char* what, bool good, const char* numbers) {
        failures += good ? 0 : 1;
        std::printf("  %-66s %s%s\n", what, numbers, good ? "" : "  FAILED");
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

    struct Case {
        bool board = false, spot = false, sun = false, rough = false;
        // Over all of it a roof of ROOF x ROOF shingles, no two beside each other in one plane, so that nothing is proven to
        // be hidden; one is left out. How high it is, 0: there is none.
        Real roof = 0;
        Real rise = 0, size = 1;  // of the floor towards x
        Real angle = HALF_ANGLE;  // of the sun
        Real lean = 0;            // how far it stands from the zenith, towards -x, as a tangent
        Real roughness = 1;       // of a rough floor
        // Its lobe is part of the event's response, as where it is wide to the cell's squares, and it is seen along the
        // mirror image of the middle of a large square of the sky.
        bool gloss = false;
        Real metallic = 0;
    };

    // A floor, a board one above it over x < 0, and what shines.
    struct World {
        std::vector<UnifiedCell> made;
        std::unique_ptr<Carrier> carrier;
        std::vector<front::Landing> landings{1};

        explicit World(const Case& c) {
            auto scene = std::make_shared<Scene>();
            scene->name = "floor under a sky";
            scene->camera.width = scene->camera.height = 1;
            scene->materials.resize(2);
            scene->materials[0].rho = {ALBEDO, ALBEDO, ALBEDO};
            if (c.rough) {
                scene->materials[0].gltf = true;
                scene->materials[0].roughness = c.roughness;
                scene->materials[0].metallic = c.metallic;
            }
            const Real s = c.size, r = 2 * c.rise * s;
            region(scene.get(), "floor", {-2 * s, Real(-0.6) * s, -2 * s}, {2 * s, Real(0.6) * s, 2 * s});
            quad(scene.get(), {-2 * s, -r, -2 * s}, {0, 0, 4 * s}, {4 * s, 2 * r, 0}, 0);
            if (c.board) {
                region(scene.get(), "board", {-8 * s, Real(0.9) * s, -8 * s}, {0, Real(1.1) * s, 8 * s});
                quad(scene.get(), {-8 * s, s, -8 * s}, {8 * s, 0, 0}, {0, 0, 16 * s}, 1);
            }
            if (c.roof > 0) {
                // (Overlapping but towards the hole, and as wide for its height as the board.)
                const Real h = c.roof * s, side = 16 * h / ROOF, over = Real(0.3) * side;
                region(scene.get(), "roof", {-8 * h, Real(0.9) * h, -8 * h}, {8 * h, Real(1.1) * h, 8 * h});
                const auto free = [](int a, int b) { return a == ROOF / 2 && b == ROOF / 2; };
                for (int k = 0; k < ROOF * ROOF; ++k) {
                    const int i = k % ROOF, j = k / ROOF;
                    if (!free(i, j)) {
                        const Real x0 = i > 0 && !free(i - 1, j) ? over : Real(0), z0 = j > 0 && !free(i, j - 1) ? over : Real(0);
                        quad(scene.get(), {-8 * h + i * side - x0, h * (1 + Real(0.002) * ((i + 2 * j) % 5)), -8 * h + j * side - z0},
                             {side + x0, 0, 0}, {0, 0, side + z0}, 1);
                    }
                }
            }
            if (c.sun) {
                DirectionalLamp sun{};
                sun.direction = normalize(Vec3{c.lean, -1, 0});
                sun.irradiance = {EVEN, EVEN, EVEN};
                sun.half_angle = c.angle;
                scene->directionals.push_back(sun);
            } else if (!c.spot) {
                scene->environment = {EVEN, EVEN, EVEN};
            } else {
                scene->sky.width = WIDTH;
                scene->sky.height = HEIGHT;
                for (int j = 0; j < HEIGHT; ++j) {
                    for (int i = 0; i < WIDTH; ++i) {
                        const Real l = Real(1) + Real(0.5) * std::sin(Real(i)) + (j == 9 && i == 11 ? GLOW : Real(0));
                        scene->sky.rgb.insert(scene->sky.rgb.end(), {l, l, l});
                    }
                }
            }
            made = unified_scene(scene, 2, 2, {}, {}).cells;
            if (c.gloss) {
                RayPart& rays = made[0].rays;
                rays.kernel = [base = rays.kernel, lobe = rays.line_kernel](const Handle& h, const Toward& to) {
                    KernelValue k = base(h, to);
                    k.value = k.value + lobe(h, 0, to).value_or(KernelValue{}).value;
                    return k;
                };
            }
            std::vector<const UnifiedCell*> cells;
            for (const UnifiedCell& u : made) {
                cells.push_back(&u);
            }
            carrier = std::make_unique<Carrier>(cells);
            class Nothing final : public Receiver {
                void add(const Unknown&, Colour) override {}
            } nothing;
            for (int j = 0; j < SIDE; ++j) {
                for (int i = 0; i < SIDE; ++i) {
                    Line line;
                    line.start = Line::Start::INSIDE;
                    line.carries = Line::Carries::RADIANCE;
                    line.weight = {1, 1, 1};
                    line.direction = c.gloss ? Vec3{0.5, -std::sqrt(Real(0.5)), 0.5} : Vec3{0, -1, 0};
                    const Real back = Real(0.5) * s / -line.direction.y;
                    line.origin = made[0].placement.to_local(
                        Vec3{s * (Real(-1.5) + 3 * (i + Real(0.5)) / SIDE), 0, s * (Real(-1.5) + 3 * (j + Real(0.5)) / SIDE)} -
                        back * line.direction);
                    front::Landed at;
                    at.cell = 0;
                    at.answer = made[0].rays.answer(line, nothing);
                    at.point = made[0].placement.to_world(at.answer.point);
                    at.key = mix64(landings[0].events.size());
                    landings[0].first_event.push_back(static_cast<std::uint32_t>(landings[0].events.size()));
                    landings[0].events.push_back(at);
                }
            }
        }
    };

    struct Light {
        Real mean = 0, error = 0, least = 0;
    };
    Light light_of(const front::Lamps& lamps, const front::Landed& at, const front::LampGroup* group, ReadStats* stats) {
        Real sum = 0, squares = 0, least = 0;
        for (int k = 0; k < STREAMS; ++k) {
            bool random = false;
            const Real l = lamps.at_camera_event({at.cell, at.answer, at.point, 1, static_cast<std::uint64_t>(k), at.key, group},
                                                 nullptr, *stats, random).y;
            sum += l;
            squares += l * l;
            least = std::min(least, l);
        }
        const Real n = STREAMS, mean = sum / n;
        return {mean, std::sqrt(std::max(Real(0), squares / n - mean * mean) / n), least};
    }

    struct Claims {
        long whole = 0, open = 0, sun[3] = {0, 0, 0};
        bool operator==(const Claims& o) const {
            return whole == o.whole && open == o.open && std::equal(sun, sun + 3, o.sun);
        }
    };

    Claims hold_case(const char* name, const Case& c) {
        std::printf("%s\n", name);
        World world(c);
        ReadOptions options;
        front::KnownLamps known(*world.carrier, nullptr, TILE, DRAWS, ROWS, DRAWS, true, front::GroupTrials{1, false, options.sky_look});
        known.learn(world.landings, SIDE, 1, SIDE * SIDE, nullptr);
        options.arrival = ArrivalMode::CONNECT;
        options.g_direct = 1;
        options.sky_draws = DRAWS;
        options.part_draws = 1;
        const LightMaps maps(*world.carrier, {});
        const front::Lamps taken(*world.carrier, maps, options, nullptr);
        ReadStats told, law;
        Claims claims;
        Real apart = 0, sum = 0, sum_law = 0, squares = 0, exact = 0, least = 0;
        long wrong = 0;
        const std::vector<front::Landed>& events = world.landings[0].events;
        for (std::size_t k = 0; k < events.size(); ++k) {
            const front::Landed& at = events[k];
            const front::SkyOfGroup& sky = at.group->sky;
            claims.whole += static_cast<long>(sky.whole.size());
            claims.open += static_cast<long>(sky.open.size());
            ++claims.sun[static_cast<int>(sky.sun)];
            if (c.sun) {
                // The columns of the tile, and the half shadow of the board's edge about x = 0.
                const Real step = Real(3) / SIDE, lo = Real(-1.5) + step * (static_cast<int>(k % SIDE) / TILE * TILE + Real(0.5)),
                           hi = lo + step * (TILE - 1), wide = std::tan(c.angle);
                const Sun is = !c.board || lo > wide ? Sun::WHOLE : hi < -wide ? Sun::HIDDEN : Sun::PART;
                wrong += sky.sun != is ? 1 : 0;
            }
            if (k % 37 != 0) {
                continue;
            }
            const Light l = light_of(taken, at, at.group, &told);
            least = std::min(least, l.least);
            if (!c.board && !c.spot && !c.sun && !c.rough && c.rise == 0) {
                exact = std::max(exact, std::fabs(l.mean / (ALBEDO * EVEN) - 1));
                continue;
            }
            const Light every = light_of(taken, at, nullptr, &law);
            const Real error = std::sqrt(l.error * l.error + every.error * every.error);
            apart = std::max(apart, std::fabs(l.mean - every.mean) / (error + numerics().check_legal_round));
            sum += l.mean;
            sum_law += every.mean;
            squares += error * error;
        }
        char text[200];
        std::snprintf(text, sizeof text, "the least %.3g", double(least));
        hold("no light is negative", least >= 0, text);
        if (law.connections == 0) {
            std::snprintf(text, sizeof text, "at most %.3g of it off, %ld lines", double(exact), told.connections);
            hold("albedo x radiance", exact <= std::sqrt(numerics().check_legal_round) && told.connections == 0, text);
            return claims;
        }
        std::snprintf(text, sizeof text, "at most %.2f standard errors, all together %.2f; lines %.2f of the law's", double(apart),
                      double(std::fabs(sum - sum_law) / std::sqrt(squares)), double(told.connections) / double(law.connections));
        hold("the mean is that of the law with every line",
             apart <= STANDARD_ERRORS && std::fabs(sum - sum_law) <= STANDARD_ERRORS * std::sqrt(squares) &&
                 told.connections < law.connections,
             text);
        if (c.sun) {
            std::snprintf(text, sizeof text, "%ld whole, %ld hidden, %ld in part, %ld not as the shadow has it",
                          claims.sun[static_cast<int>(Sun::WHOLE)], claims.sun[static_cast<int>(Sun::HIDDEN)],
                          claims.sun[static_cast<int>(Sun::PART)], wrong);
            hold("what the groups are told of the sun", wrong == 0, text);
        }
        return claims;
    }

    // `thin`: the half shadow is so narrow that a tile may miss it.
    void half_shadow(Real angle, bool thin) {
        std::printf(angle == 0 ? "the same of a sun without a disc\n" : thin ? "a thin edge\n" : "the edge of a shadow in the sun\n");
        // (A sharp edge is moved from the border of two tiles into one.)
        const Real lean = angle > 0 ? Real(0) : Real(0.1);
        World world({.board = true, .sun = true, .angle = angle, .lean = lean});
        ReadOptions options;
        options.arrival = ArrivalMode::CONNECT;
        options.g_direct = 1;
        front::KnownLamps known(*world.carrier, nullptr, TILE, DRAWS, ROWS, DRAWS, true, front::GroupTrials{options.part_draws, false, 0});
        known.learn(world.landings, SIDE, 1, SIDE * SIDE, nullptr);
        const LightMaps maps(*world.carrier, {});
        const front::Lamps lamps(*world.carrier, maps, options, nullptr);
        const Real wide = std::tan(angle);
        Real apart = 0, scatter = 0, of_one = 0;
        long part = 0, soft = 0, missed = 0, lines = 0, expected = 0;
        const std::vector<front::Landed>& events = world.landings[0].events;
        for (std::size_t k = 0; k < events.size(); k += 5) {
            const front::Landed& at = events[k];
            const front::SkyOfGroup& sky = at.group->sky;
            const bool in_part = sky.sun == Sun::PART, edge = front::on_edge(sky.sun_trial);
            ReadStats stats;
            const Light l = light_of(lamps, at, at.group, &stats);
            lines += stats.connections;
            expected += (in_part ? STREAMS : 0) * (edge ? options.part_draws : 1);
            part += in_part ? 1 : 0;
            // The board hides the directions that lean over x < 0 by more than the point is away from its edge.
            const Real x = angle > 0 ? std::clamp(at.point.x / wide, Real(-1), Real(1)) : at.point.x > lean ? Real(1) : Real(-1);
            const Real seen = Real(0.5) + (x * std::sqrt(1 - x * x) + std::asin(x)) / PI, full = ALBEDO / PI * EVEN / std::sqrt(1 + lean * lean);
            // (The cosine toward the edge of the disc.)
            const Real slant = full * (1 - std::cos(angle));
            apart = std::max(apart, (std::fabs(l.mean - seen * full) - slant) / (l.error + numerics().check_legal_round));
            if (seen > 0 && seen < 1) {
                ++soft;
                missed += edge ? 0 : 1;
                scatter += l.error * l.error * STREAMS;
                of_one += seen * (1 - seen) * full * full;
            }
        }
        char text[200];
        std::snprintf(text, sizeof text, "at most %.2f standard errors; %ld events in part, %ld soft", double(apart), part, soft);
        hold("the light of the part of the disc that is seen", apart <= STANDARD_ERRORS && part > 0 && (soft > 0) == (angle > 0), text);
        if (angle > 0) {
            std::snprintf(text, sizeof text, "%ld of %ld", missed, soft);
            hold("soft events whose tile found no edge, nor one beside it", thin || missed == 0, text);
            std::snprintf(text, sizeof text, "%.3f of that of one draw", double(std::sqrt(scatter / of_one)));
            // (Drawn evenly, better than 16 draws at random.)
            hold("the scatter on the edge", thin ? scatter < of_one : scatter * options.part_draws < of_one, text);
        }
        std::snprintf(text, sizeof text, "%.2f an event in part", double(lines) / double(part * STREAMS));
        hold("the lines, sixteen on an edge and else one", lines == expected && (angle > 0 || lines == part * STREAMS), text);
    }

    // `at_most`: the scatter, of that without the tiles' lines.
    void through_a_hole(const char* name, const Case& c, Real at_most) {
        std::printf("%s\n", name);
        ReadOptions options;
        options.arrival = ArrivalMode::CONNECT;
        options.g_direct = 1;
        options.sky_draws = DRAWS;
        World looked(c), plain(c);
        front::KnownLamps with(*looked.carrier, nullptr, TILE, DRAWS, ROWS, DRAWS, true, front::GroupTrials{1, false, options.sky_look});
        with.learn(looked.landings, SIDE, 1, SIDE * SIDE, nullptr);
        front::KnownLamps without(*plain.carrier, nullptr, TILE, DRAWS, ROWS, DRAWS);
        without.learn(plain.landings, SIDE, 1, SIDE * SIDE, nullptr);
        const LightMaps maps(*looked.carrier, {}), plain_maps(*plain.carrier, {});
        const front::Lamps lamps(*looked.carrier, maps, options, nullptr), plain_lamps(*plain.carrier, plain_maps, options, nullptr);
        ReadStats stats, plain_stats;
        Real apart = 0, sum = 0, plain_sum = 0, squares = 0, scatter = 0, plain_scatter = 0;
        long found = 0, events = 0;
        for (std::size_t k = 0; k < looked.landings[0].events.size(); k += 37) {
            const front::Landed &at = looked.landings[0].events[k], &as = plain.landings[0].events[k];
            const Light l = light_of(lamps, at, at.group, &stats), p = light_of(plain_lamps, as, as.group, &plain_stats);
            const Real error = std::sqrt(l.error * l.error + p.error * p.error);
            apart = std::max(apart, std::fabs(l.mean - p.mean) / (error + numerics().check_legal_round));
            sum += l.mean;
            plain_sum += p.mean;
            squares += error * error;
            scatter += l.error * l.error;
            plain_scatter += p.error * p.error;
            found += at.group->sky.found.empty() ? 0 : 1;
            ++events;
        }
        char text[200];
        std::snprintf(text, sizeof text, "%ld of %ld", found, events);
        hold("events whose tiles found the hole", found == events, text);
        std::snprintf(text, sizeof text, "at most %.2f standard errors, all together %.2f", double(apart), double(std::fabs(sum - plain_sum) / std::sqrt(squares)));
        hold("the mean", apart <= STANDARD_ERRORS && std::fabs(sum - plain_sum) <= STANDARD_ERRORS * std::sqrt(squares), text);
        std::snprintf(text, sizeof text, "%.3f of that without, by %.3f of its lines", double(std::sqrt(scatter / plain_scatter)), double(stats.connections) / double(plain_stats.connections));
        hold("the scatter", scatter < at_most * at_most * plain_scatter && stats.connections <= plain_stats.connections, text);
    }

    void squares() {
        std::printf("the squares\n");
        const World world({.spot = true});
        const front::KnownSky sky(*world.carrier, ROWS);
        const BroadParts& parts = sky.parts();
        std::mt19937 draw(5);
        std::uniform_real_distribution<Real> number(0, 1);
        // Drawn evenly over the sphere: the moment of each part, and whether the polygons of all squares hold their parts.
        std::vector<Vec3> sum(parts.share.size());
        long outside = 0;
        const UnifiedCell& source = world.carrier->cell(sky.source());
        for (int i = 0; i < POINTS; ++i) {
            const Real y = 1 - 2 * number(draw), r = std::sqrt(1 - y * y), phi = 2 * PI * number(draw);
            const Vec3 d{r * std::cos(phi), y, r * std::sin(phi)};
            const int part = parts.of(source.placement.to_local_direction(d));
            sum[static_cast<std::size_t>(part)] =
                sum[static_cast<std::size_t>(part)] + (4 * PI / POINTS * source.source.sky(source.placement.to_local_direction(d)).y) * d;
            for (std::size_t k = 0; k < sky.squares(); ++k) {
                const front::KnownSky::Square& s = sky.square(static_cast<int>(k));
                const int row = part / parts.columns, column = part % parts.columns;
                if (row < s.rows[0] || row >= s.rows[1] || column < s.columns[0] || column >= s.columns[1]) {
                    continue;
                }
                for (std::size_t e = 0; e < s.edges.size(); ++e) {
                    const Vec3 n = cross(s.edges[e], s.edges[(e + 1) % s.edges.size()]);
                    const Real sign = dot(n, s.middle) > 0 ? Real(1) : Real(-1);
                    outside += sign * dot(n, d) < -numerics().shaft_touch ? 1 : 0;
                }
                outside += dot(d, s.middle) < std::sqrt(std::max(Real(0), 1 - s.reach * s.reach)) - numerics().shaft_touch && s.reach <= 1 ? 1 : 0;
            }
        }
        Real apart = 0;
        for (std::size_t k = 0; k < sum.size(); ++k) {
            const Vec3 m = parts.moment[k][1];
            // The scatter of a sum of so many points of that size.
            const Real error = std::sqrt(4 * PI / POINTS * length(m)) * std::sqrt(length(m) / parts.solid_angle[k]) + 4 * PI / POINTS;
            apart = std::max(apart, length(source.placement.to_local_direction(sum[k]) - m) / error);
        }
        char text[200];
        std::snprintf(text, sizeof text, "%zu squares, %ld directions outside", sky.squares(), outside);
        hold("a square lies inside its polygon and within its reach", outside == 0, text);
        std::snprintf(text, sizeof text, "at most %.2f standard errors", double(apart));
        hold("the moments of the parts", apart <= STANDARD_ERRORS, text);
    }

}  // namespace

int main() {
    squares();
    hold_case("an open even sky", {});
    hold_case("an even sky, a tilted floor", {.rise = 0.25});
    const Claims one = hold_case("a sky with a bright spot over a board", {.board = true, .spot = true});
    hold_case("the same, a tilted floor", {.board = true, .spot = true, .rise = 0.25});
    hold_case("the same, a tilted rough floor", {.board = true, .spot = true, .rough = true, .rise = 0.25});
    hold_case("an even sky, a floor with a gloss", {.rough = true, .roughness = 0.35, .gloss = true});
    hold_case("a sky with a bright spot, a floor with a gloss", {.spot = true, .rough = true, .roughness = 0.35, .gloss = true});
    hold_case("the same, under a board", {.board = true, .spot = true, .rough = true, .roughness = 0.35, .gloss = true});
    hold_case("a sky with a bright spot, a metal", {.spot = true, .rough = true, .roughness = 0.35, .gloss = true, .metallic = 1});
    hold_case("a sun", {.sun = true});
    const Claims sun = hold_case("a sun over a board", {.board = true, .sun = true});
    hold_case("a sun without a disc over a board", {.board = true, .sun = true, .angle = 0});
    const Claims large = hold_case("the bright spot, a thousand times as large", {.board = true, .spot = true, .size = 1000});
    hold("the same claims", one == large, "");
    const Claims large_sun = hold_case("the sun, a thousand times as large", {.board = true, .sun = true, .size = 1000});
    hold("the same claims", sun == large_sun, "");
    // (A third of the draws of a rough floor go along its own law, and a tilted one sees more of the sky past the roof.)
    through_a_hole("an even sky through a hole in a roof", {.roof = 8}, 0.5);
    through_a_hole("the same, a tilted rough floor", {.rough = true, .roof = 8, .rise = 0.25}, 1);
    half_shadow(4 * HALF_ANGLE, false);
    half_shadow(HALF_ANGLE, true);
    half_shadow(0, false);
    std::printf("%s\n", failures == 0 ? "all hold" : "NOT GOOD");
    return failures;
}
