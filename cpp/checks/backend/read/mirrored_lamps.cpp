// A lamp in a flat mirror is one more lamp of an event (docs/implementation/readers.md 7.1), and no light is counted twice for it
// (docs/read_halves.md 3b). A floor under a lamp, between two mirrors that face each other, and a board that hides a part
// of the lamp from one of them. (a) An event's light, straight and by one mirror, is that of a quadrature over the lamp
// unfolded in each, in the mean of the draws: with one lamp, and with the lamp in so many parts that few are drawn; with
// everything a thousand times as large and the mirrors two-sided. Groups behind a mirror are told of no image in it. (b)
// With the continued lines the light of an event is the same whether its group is told of the images or the lines have to
// find all of it, by one mirror and by both, and with images fewer lines come to a lamp. (c) What turns a line how often.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "bolt/backend/read/front/lamps/known_lamps.hpp"
#include "bolt/backend/read/front/way.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int SIDE = 24, TILE = 4, STREAMS = 600, NODES = 160, LINES = 2, LINE_STREAMS = 4000, STEP = 41, EVENTS = 6,
                  STEPS = 64;
    constexpr Real ALBEDO = 0.5, EMITTED = 3, REFLECTED = 0.8, STANDARD_ERRORS = 5;
    // The mirrors stand across the x axis, `at`, and look to the floor's middle; their outline.
    constexpr Real RIGHT = 1.5, LEFT = -1.9, FOOT = 0.6, HEAD = 1.3, WIDE = 0.6;
    // The lamp, at height 2 about the axis, and the board below it.
    constexpr Real HALF_LAMP = 0.5, ABOVE = 2, BOARD = 1.5, BOARD_LO = 0.2, BOARD_HI = 1;
    int failures = 0;

    void hold(const char* what, bool good, const char* numbers) {
        failures += good ? 0 : 1;
        std::printf("  %-78s %s%s\n", what, numbers, good ? "" : "  FAILED");
    }

    void quad(Scene* s, Vec3 at, Vec3 u, Vec3 v, int material, bool two_sided = false) {
        for (const auto& corners :
             {std::array<Vec3, 3>{at, at + u, at + u + v}, std::array<Vec3, 3>{at, at + u + v, at + v}}) {
            Triangle t;
            t.p = corners;
            t.material = material;
            t.two_sided = two_sided;
            s->triangles.push_back(t);
        }
    }
    void region(Scene* s, const char* name, Vec3 lo, Vec3 hi) {
        s->regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)});
    }

    // `parts`: a side of the lamp is cut into so many, each a lamp of its own.
    std::shared_ptr<Scene> scene_of(int parts, Real s, bool two_sided) {
        auto scene = std::make_shared<Scene>();
        Scene* const to = scene.get();
        scene->name = "floor, lamp and two mirrors";
        scene->camera.width = scene->camera.height = 1;
        scene->materials.resize(4);
        scene->materials[0].rho = {ALBEDO, ALBEDO, ALBEDO};
        scene->materials[1].rho = {REFLECTED, REFLECTED, REFLECTED};
        scene->materials[1].mirror = true;
        scene->materials[2].rho = {0, 0, 0};
        scene->materials[2].emitted = {EMITTED, EMITTED, EMITTED};
        scene->materials[3].rho = {0, 0, 0};
        region(to, "floor", {-3 * s, Real(-0.1) * s, -3 * s}, {3 * s, Real(0.1) * s, 3 * s});
        quad(to, {-3 * s, 0, -3 * s}, {0, 0, 6 * s}, {6 * s, 0, 0}, 0);
        const Real high = HEAD - FOOT, thin = 0.05;
        region(to, "right", {(RIGHT - thin) * s, FOOT * s, -WIDE * s}, {(RIGHT + thin) * s, HEAD * s, WIDE * s});
        quad(to, {RIGHT * s, FOOT * s, -WIDE * s}, {0, 0, 2 * WIDE * s}, {0, high * s, 0}, 1, two_sided);
        region(to, "left", {(LEFT - thin) * s, FOOT * s, -WIDE * s}, {(LEFT + thin) * s, HEAD * s, WIDE * s});
        quad(to, {LEFT * s, FOOT * s, -WIDE * s}, {0, high * s, 0}, {0, 0, 2 * WIDE * s}, 1, two_sided);
        region(to, "board", {BOARD_LO * s, (BOARD - thin) * s, 0}, {BOARD_HI * s, (BOARD + thin) * s, 2 * s});
        quad(to, {BOARD_LO * s, BOARD * s, 0}, {0, 0, 2 * s}, {(BOARD_HI - BOARD_LO) * s, 0, 0}, 3, true);
        const Real wide = 2 * HALF_LAMP / parts;
        for (int k = 0; k < parts * parts; ++k) {
            const Real x = -HALF_LAMP + wide * (k % parts), z = -HALF_LAMP + wide * (k / parts);
            region(to, "lamp", {x * s, (ABOVE - thin) * s, z * s}, {(x + wide) * s, (ABOVE + thin) * s, (z + wide) * s});
            quad(to, {x * s, ABOVE * s, z * s}, {wide * s, 0, 0}, {0, 0, wide * s}, 2);
        }
        return scene;
    }

    struct World {
        std::vector<UnifiedCell> made;
        std::unique_ptr<Carrier> carrier;
        explicit World(const std::shared_ptr<Scene>& scene) {
            made = unified_scene(scene, 2, 2, {}, {}).cells;
            std::vector<const UnifiedCell*> cells;
            for (const UnifiedCell& c : made) {
                cells.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(cells);
        }
    };

    ReadOptions options_of(int draws) {
        ReadOptions o;
        o.strategy = ReadStrategy::RAY;
        o.push = 1;
        o.gather = GatherMode::SPLIT;
        o.arrival = ArrivalMode::CONNECT;
        o.g = LINES;
        o.g_direct = 1;
        o.lamp_draws = draws;
        o.max_events = EVENTS;
        o.max_steps = STEPS;
        return o;
    }

    // The place of pixel `k` on the floor, from behind the one mirror to behind the other.
    Vec3 place(int k) {
        return {Real(-2.8) + Real(5.6) * (k % SIDE + Real(0.5)) / SIDE, 0, Real(-1.5) + 3 * (k / SIDE + Real(0.5)) / SIDE};
    }

    // The light from x of the part of the lamp it sees, straight (`mirror` 0) or in the mirror at that x.
    Real quadrature(Vec3 x, Real mirror) {
        const bool straight = mirror == 0;
        if (!straight && (mirror > 0 ? x.x >= mirror : x.x <= mirror)) {
            return 0;
        }
        Real sum = 0;
        for (int k = 0; k < NODES * NODES; ++k) {
            const Vec3 lamp{-HALF_LAMP + 2 * HALF_LAMP * (k % NODES + Real(0.5)) / NODES, ABOVE,
                            -HALF_LAMP + 2 * HALF_LAMP * (k / NODES + Real(0.5)) / NODES};
            const Vec3 to = (straight ? lamp : Vec3{2 * mirror - lamp.x, lamp.y, lamp.z}) - x;
            Vec3 at = x + (BOARD / ABOVE) * to;
            const auto outline = [&](Real plane) {
                const Real t = (plane - x.x) / to.x;
                const Vec3 p = x + t * to;
                return t > 0 && t < 1 && p.y > FOOT && p.y < HEAD && std::fabs(p.z) < WIDE;
            };
            if (straight) {
                // (The mirrors stand in the way of those behind them.)
                if (outline(RIGHT) || outline(LEFT)) {
                    continue;
                }
            } else {
                if (!outline(mirror)) {
                    continue;
                }
                at.x = 2 * mirror - at.x;
            }
            if (at.x > BOARD_LO && at.x < BOARD_HI && at.z > 0) {
                continue;
            }
            const Real r2 = dot(to, to);
            sum += ABOVE * ABOVE / (r2 * r2);
        }
        return (straight ? 1 : REFLECTED) * ALBEDO / PI * EMITTED * 4 * HALF_LAMP * HALF_LAMP * sum /
               (static_cast<Real>(NODES) * NODES);
    }

    FirstMeeting from_above(const Vec3& x, Real s) {
        FirstMeeting m;
        m.origin = s * x + Vec3{0, Real(0.05) * s, 0};
        m.direction = {0, -1, 0};
        m.cell = m.inside = 0;
        return m;
    }

    struct Mean {
        Real sum = 0, squares = 0;
        long n = 0;
        void add(Real v) {
            sum += v;
            squares += v * v;
            ++n;
        }
        Real mean() const { return sum / n; }
        Real error() const { return std::sqrt(std::max(Real(0), squares / n - mean() * mean()) / n); }
    };

    long against_quadrature(int parts, int draws, Real s, bool two_sided) {
        const World world(scene_of(parts, s, two_sided));
        const SourceIndex index(*world.carrier);
        front::LampIndex lamps;
        lamps.index = &index;
        const LightMaps maps(*world.carrier, {});
        const ReadOptions options = options_of(draws);
        front::WorldInputs in;
        in.maps = &maps;
        in.lamps = &lamps;
        const front::World asks(*world.carrier, in, options);
        const front::Lamps taken(*world.carrier, maps, options, &lamps);
        std::vector<front::Landing> landings(1);
        ReadStats stats;
        for (int k = 0; k < SIDE * SIDE; ++k) {
            asks.land(from_above(place(k), s), static_cast<std::uint64_t>(k), 0, landings[0], stats);
        }
        front::KnownLamps known(*world.carrier, &index, TILE, draws, 0, 0);
        known.learn(landings, SIDE, 1, SIDE * SIDE, nullptr);
        long images = 0, behind = 0, by_mirror = 0;
        Real apart = 0, all = 0, all_truth = 0, all_error = 0;
        for (std::size_t k = 0; k < landings[0].events.size(); ++k) {
            const front::Landed& at = landings[0].events[k];
            const Vec3 x = place(static_cast<int>(k));
            images += static_cast<long>(at.group->images.size());
            // The groups are of the events of a tile: these stand behind the mirror with all of theirs.
            const int first = static_cast<int>(k) % SIDE / TILE * TILE;
            const Real least = place(first).x, most = place(first + TILE - 1).x;
            for (const front::LampImage& image : at.group->images) {
                // (The cells: the floor, the right mirror, the left one.)
                const int mirror = known.mirrored()->mirror_cell(image);
                behind += least > RIGHT && mirror == 1 ? 1 : 0;
                behind += most < LEFT && mirror == 2 ? 1 : 0;
            }
            if (k % 5 != 0) {
                continue;
            }
            const Real mirrored = quadrature(x, RIGHT) + quadrature(x, LEFT), truth = quadrature(x, 0) + mirrored;
            by_mirror += mirrored > 0 ? 1 : 0;
            Mean light;
            for (int r = 0; r < STREAMS; ++r) {
                bool random = false;
                light.add(taken.at_camera_event({at.cell, at.answer, at.point, 1, static_cast<std::uint64_t>(r), at.key, at.group},
                                                nullptr, stats, random).y);
            }
            // (The quadrature's own error is of the order of a cell of it.)
            const Real cell = ALBEDO / PI * EMITTED / NODES / ABOVE;
            apart = std::max(apart, std::fabs(light.mean() - truth) / (light.error() + cell));
            all += light.mean();
            all_truth += truth;
            all_error += light.error() * light.error();
        }
        char text[200];
        std::snprintf(text, sizeof text, "%ld pairs of an event and an image, %ld of groups behind the mirror", images, behind);
        hold("what the groups are told", images > 0 && images < 2L * SIDE * SIDE * parts * parts && behind == 0, text);
        std::snprintf(text, sizeof text, "at most %.2f errors; all together %.5f, %.2f errors off; %ld events see one",
                      double(apart), double(all / all_truth), double(std::fabs(all - all_truth) / std::sqrt(all_error)), by_mirror);
        hold("the light of the quadrature", apart <= STANDARD_ERRORS && std::fabs(all / all_truth - 1) < Real(0.005) && by_mirror > 0, text);
        return images;
    }

    // All light that the record of one line holds.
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

    void against_lines() {
        const World world(scene_of(1, 1, false));
        const SourceIndex index(*world.carrier);
        front::LampIndex lamps;
        lamps.index = &index;
        const LightMaps maps(*world.carrier, {});
        const ReadOptions options = options_of(16);
        front::WorldInputs in;
        in.maps = &maps;
        in.lamps = &lamps;
        const front::World asks(*world.carrier, in, options);
        ReadStats stats;
        std::vector<front::Landing> landings(1);
        for (int k = 0; k < SIDE * SIDE; ++k) {
            asks.land(from_above(place(k), 1), static_cast<std::uint64_t>(k), 0, landings[0], stats);
        }
        front::KnownLamps known(*world.carrier, &index, TILE, 16, 0, 0);
        known.learn(landings, SIDE, 1, SIDE * SIDE, nullptr);
        Real apart = 0, with = 0, without = 0, square = 0, noise_with = 0, noise_without = 0;
        front::Landing landing;
        front::Record record;
        for (int k = 0; k < SIDE * SIDE; k += STEP) {
            Mean images, lines, between;
            for (int r = 0; r < LINE_STREAMS; ++r) {
                landing.clear();
                asks.land(from_above(place(k), 1), static_cast<std::uint64_t>(k), r, landing, stats);
                known.recognise(k, landing);
                record.clear();
                asks.serve(landing, 0, record, stats);
                const Real a = light_of(record);
                // Without a group the lines count all they meet.
                landing.events[0].group = nullptr;
                record.clear();
                asks.serve(landing, 0, record, stats);
                const Real b = light_of(record);
                images.add(a);
                lines.add(b);
                between.add(a - b);
            }
            // (An image so small that no line may have come to it: the error of a count of hits, each of which gives this.)
            const Real hit = ALBEDO * REFLECTED * EMITTED / (LINES * LINES),
                       unseen = std::fabs(between.mean()) * hit / LINE_STREAMS;
            const Real error = std::sqrt(between.error() * between.error() + unseen);
            apart = std::max(apart, error > 0 ? std::fabs(between.mean()) / error : Real(0));
            with += images.mean();
            without += lines.mean();
            square += between.error() * between.error();
            noise_with += images.error() * images.error();
            noise_without += lines.error() * lines.error();
        }
        char text[200];
        std::snprintf(text, sizeof text, "at most %.2f errors; all together %.5f, %.2f errors off", double(apart),
                      double(with / without), double(std::fabs(with - without) / std::sqrt(square)));
        hold("with images as with lines alone", apart <= STANDARD_ERRORS && std::fabs(with - without) <= STANDARD_ERRORS * std::sqrt(square), text);
        std::snprintf(text, sizeof text, "%.3f of the lines' alone", double(std::sqrt(noise_with / noise_without)));
        hold("and the noise is less", noise_with < noise_without, text);
    }

    void ways() {
        using front::after;
        using front::Turn;
        using front::Way;
        const Way one = after(Way::STRAIGHT, Turn::FLAT_MIRROR);
        hold("one flat mirror, two, one behind glass, one before a lobe",
             one == Way::ONE_FLAT_MIRROR && after(one, Turn::FLAT_MIRROR) == Way::SHARP &&
                 after(after(Way::STRAIGHT, Turn::SHARP), Turn::FLAT_MIRROR) == Way::SHARP && after(one, Turn::LOBE) == Way::BROAD &&
                 after(Way::BROAD, Turn::FLAT_MIRROR) == Way::BROAD,
             "");
    }

}  // namespace

int main() {
    std::printf("one lamp, and the light by one mirror against a quadrature\n");
    const long one = against_quadrature(1, 16, 1, false);
    std::printf("the same a thousand times as large, the mirrors two-sided\n");
    hold("the same images", against_quadrature(1, 16, 1000, true) == one, "");
    std::printf("the lamp in 36 parts, 8 draws\n");
    against_quadrature(6, 8, 1, false);
    std::printf("with the continued lines\n");
    against_lines();
    std::printf("the ways of a line\n");
    ways();
    std::printf("%s\n", failures == 0 ? "all hold" : "NOT GOOD");
    return failures;
}
