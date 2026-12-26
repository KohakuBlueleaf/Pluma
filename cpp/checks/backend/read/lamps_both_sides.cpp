// The lamps an event takes by place (docs/implementation/readers.md 7.1) where its broad law answers from both sides: a pane of
// frosted glass met from within, a lamp outside it. (a) The mean of the draws is that of a connection to every lamp,
// for a lamp taken for itself and for one that is drawn, and it is not 0; and where an event may spend a connection on
// every lamp, it does, and the light is the same to the bit. (b) Where the cell says that an event answers
// from its front alone (Answer::front_side_only), its lobe is 0 behind it, and frosted glass does not say so.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/read/front/lamps/lamps.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int PANE = 0, DRAWS = 4, EVENTS = 200000, DIRECTIONS = 64;
    constexpr Real STANDARD_ERRORS = 4, HALF = 0.5, THICK = 0.1, LAMP = 0.2, EMITTED = 5, FAR = 3;

    class Nothing final : public Receiver {
        void add(const Unknown&, Colour) override {}
    };

    // A closed box, and its region `gap` above it.
    void box(Scene* s, const char* name, Vec3 lo, Vec3 hi, int material, Real gap = 0) {
        const Vec3 top{hi.x, hi.y + gap, hi.z};
        s->regions.push_back(
            {name, Real(0.5) * (lo + top), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (top - lo)});
        const auto corner = [&](int k) {
            return Vec3{k & 1 ? hi.x : lo.x, k & 2 ? hi.y : lo.y, k & 4 ? hi.z : lo.z};
        };
        // Outward quads of the box.
        const int faces[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
        for (const auto& f : faces) {
            for (const std::array<int, 3>& t : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
                Triangle triangle;
                triangle.material = material;
                triangle.mesh = static_cast<int>(s->regions.size());
                for (std::size_t c = 0; c < 3; ++c) {
                    triangle.p[c] = corner(f[t[c]]);
                }
                s->triangles.push_back(triangle);
            }
        }
    }

    // A pane of `pane` and a small lamp `away` above it.
    std::vector<UnifiedCell> cells_of(const Material& pane, Real away, Real gap = 0) {
        auto scene = std::make_shared<Scene>();
        scene->name = "pane";
        scene->camera.width = scene->camera.height = 1;
        scene->materials.resize(2);
        scene->materials[0] = pane;
        scene->materials[1].rho = {0, 0, 0};
        scene->materials[1].emitted = {EMITTED, EMITTED, EMITTED};
        box(scene.get(), "pane", {-HALF, 0, -HALF}, {HALF, THICK, HALF}, 0, gap);
        box(scene.get(), "lamp", {-LAMP, THICK + away, -LAMP}, {LAMP, THICK + away + LAMP, LAMP}, 1);
        // More lamps than draws, about the pane and farther from it.
        for (int k = 0; k < DRAWS; ++k) {
            const Real x = k & 1 ? FAR : -FAR, z = k & 2 ? FAR : -FAR;
            box(scene.get(), "far lamp", {x - LAMP, 1, z - LAMP}, {x + LAMP, 1 + LAMP, z + LAMP}, 1);
        }
        return unified_scene(scene, 2, 2, {}, {}).cells;
    }

    Material frosted() {
        Material m;
        m.rho = {0.9, 0.9, 0.9};
        m.gltf = true;
        m.transmission = 1;
        m.roughness = 0.6;
        m.ior = 1.5;
        return m;
    }

    // The event of a line that starts at `from` in the pane's cell and goes along `d`.
    Answer event_of(const UnifiedCell& cell, Vec3 from, Vec3 d) {
        Line line;
        line.start = Line::Start::INSIDE;
        line.carries = Line::Carries::RADIANCE;
        line.weight = {1, 1, 1};
        line.origin = cell.placement.to_local(from);
        line.direction = cell.placement.to_local_direction(d);
        Nothing nothing;
        return cell.rays.answer(line, nothing);
    }

    struct Mean {
        Real mean, error;
    };

    int by_place(const char* name, Real away, bool near) {
        std::vector<UnifiedCell> made = cells_of(frosted(), away);
        // A cell whose broad law the frosted lobe is, as it is where the lobe is wider than a direction square.
        RayPart& rays = made[PANE].rays;
        rays.kernel = [lobe = rays.line_kernel](const Handle& h, const Toward& to) {
            return lobe(h, 0, to).value_or(KernelValue{});
        };
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& cell : made) {
            cells.push_back(&cell);
        }
        const Carrier carrier(cells);
        const Vec3 up = normalize(Vec3{0.3, 1, 0});
        const Answer event = event_of(made[PANE], {0, THICK / 2, 0}, up);
        if (event.kind != Answer::Kind::EVENT) {
            std::printf("%s: the line met no surface\n", name);
            return 1;
        }
        const LightMaps maps(carrier, {});
        const SourceIndex index(carrier);
        front::LampIndex lamps;
        lamps.index = &index;
        bool named = true;  // lamps are drawn where there are more than may be taken, and only there
        const auto mean_of = [&](int draws) {
            ReadOptions options;
            options.arrival = ArrivalMode::CONNECT;
            options.g_direct = 1;
            options.lamp_draws = draws;
            const front::Lamps taken(carrier, maps, options, &lamps);
            ReadStats stats;
            Real sum = 0, squares = 0;
            for (int k = 0; k < EVENTS; ++k) {
                bool random = false;
                const Colour light = taken.at_camera_event({PANE, event, made[PANE].placement.to_world(event.point), 1,
                                                            static_cast<std::uint64_t>(k), 7},
                                                           nullptr, stats, random);
                sum += light.x;
                squares += light.x * light.x;
            }
            named = named && (stats.lamps_drawn > 0) == (draws == DRAWS);
            if (draws == DRAWS && (stats.lamps_near > 0) != near) {
                std::printf("%s: the lamp is not taken the way the case names\n", name);
            }
            const Real mean = sum / EVENTS;
            return Mean{mean, std::sqrt(std::max(Real(0), squares / EVENTS - mean * mean) / EVENTS)};
        };
        const Mean every = mean_of(0), place = mean_of(DRAWS), enough = mean_of(DRAWS + 1);
        const Real error = std::sqrt(every.error * every.error + place.error * place.error);
        const bool good = every.mean > STANDARD_ERRORS * every.error &&
                          std::fabs(place.mean - every.mean) <= STANDARD_ERRORS * error &&
                          named && enough.mean == every.mean && enough.error == every.error;
        std::printf("%-22s every lamp %.6f +- %.6f, by place %.6f +- %.6f: %s\n", name,
                    static_cast<double>(every.mean), static_cast<double>(every.error), static_cast<double>(place.mean),
                    static_cast<double>(place.error), good ? "good" : "NOT GOOD");
        return good ? 0 : 1;
    }

    // Whether the event of a line that comes down on the pane from outside says what its laws do on a lattice of
    // directions behind the surface.
    int says(const char* name, const Material& material, bool expected) {
        const std::vector<UnifiedCell> made = cells_of(material, 1, THICK);
        const Answer event = event_of(made[PANE], {0, Real(1.5) * THICK, 0}, normalize(Vec3{0.3, -1, 0}));
        const Vec3 m = event.visibility.geometric_normal;
        const Vec3 t1 = normalize(std::fabs(m.x) < Real(0.5) ? cross(m, Vec3{1, 0, 0}) : cross(m, Vec3{0, 1, 0}));
        const Vec3 t2 = cross(m, t1);
        Real behind = 0;
        for (int i = 0; i < DIRECTIONS; ++i) {
            for (int j = 0; j < DIRECTIONS; ++j) {
                const Real z = (i + Real(0.5)) / DIRECTIONS, phi = 2 * PI * (j + Real(0.5)) / DIRECTIONS;
                const Real r = std::sqrt(1 - z * z);
                const Vec3 w = (r * std::cos(phi)) * t1 + (r * std::sin(phi)) * t2 - z * m;
                behind = std::max(behind, made[PANE].rays.kernel(event.handle, Toward{false, w}).value.x);
                if (const auto lobe = made[PANE].rays.line_kernel(event.handle, 0, Toward{false, w})) {
                    behind = std::max(behind, lobe->value.x);
                }
            }
        }
        const bool good = event.kind == Answer::Kind::EVENT && event.front_side_only == expected &&
                          (behind > 0) == !expected;
        std::printf("%-22s from its front alone: %s, the most it answers behind %.6f: %s\n", name,
                    event.front_side_only ? "yes" : "no", static_cast<double>(behind), good ? "good" : "NOT GOOD");
        return good ? 0 : 1;
    }

}  // namespace

int main() {
    using namespace bolt;
    Material lambert, metal;
    lambert.rho = {0.5, 0.5, 0.5};
    metal.rho = {0.9, 0.9, 0.9};
    metal.gltf = true;
    metal.metallic = 1;
    metal.roughness = 0.6;
    int bad = by_place("a lamp drawn", 2, false) + by_place("a near lamp", Real(0.02), true);
    bad += says("frosted glass", frosted(), false);
    bad += says("diffuse", lambert, true);
    bad += says("rough metal", metal, true);
    return bad;
}
