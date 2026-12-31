// A lamp that states no light on entries, a plate that half covers (docs/gaze.md 7): its own lines start on its surface
// and bring a floor the light of the plate, less what another surface of the same cell hides; also where the plate lies
// in a face of its region and a line leaves it at once. And a white sheet beside the plate in the same cell: what it scatters
// comes to the floor too, though nothing asked the floor to look, and once.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/sources.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, K = 2, RUNS = 32, FLOOR = 0, LAMP = 1, PLUS_Y = 3;
    constexpr Real STANDARD_ERRORS = 4, EMITTED = 5, COVER = 0.5, PLATE = 0.4, HEIGHT = 1, SIDE = 4;

    void region(Scene* s, const char* name, Vec3 lo, Vec3 hi) {
        s->regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)});
    }

    // The level rectangle [lo, hi] of x and z at the height y, as two triangles.
    void sheet(Scene* s, Vec2 lo, Vec2 hi, Real y, int material) {
        const Vec3 p[4] = {{lo.x, y, lo.y}, {lo.x, y, hi.y}, {hi.x, y, hi.y}, {hi.x, y, lo.y}};
        for (const auto& k : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
            Triangle t;
            t.material = material;
            t.two_sided = true;
            for (std::size_t c = 0; c < 3; ++c) {
                t.p[c] = p[k[c]];
                t.normal[c] = {0, 1, 0};
                t.tangent[c] = {1, 0, 0};
                t.tangent_w[c] = 1;
            }
            s->triangles.push_back(t);
        }
    }

    // The share of what the point p of the plate sends down that meets the rectangle [lo, hi] at the depth d under it.
    Real share_down(Vec2 p, Real d, Vec2 lo, Vec2 hi) {
        const auto corner = [&](Real a, Real b) {
            const Real x = std::sqrt(a * a + d * d), y = std::sqrt(b * b + d * d);
            return (a / x * std::atan(b / x) + b / y * std::atan(a / y)) / (2 * PI);
        };
        return corner(hi.x - p.x, hi.y - p.y) - corner(lo.x - p.x, hi.y - p.y) - corner(hi.x - p.x, lo.y - p.y) +
               corner(lo.x - p.x, lo.y - p.y);
    }

    enum Stuff { GROUND, GLOWING, BLACK, WHITE_SHEET, STUFFS };
    constexpr Real SHEET_RHO = 0.8;
    std::shared_ptr<Scene> with_materials(const char* name) {
        auto scene = std::make_shared<Scene>();
        scene->name = name;
        scene->camera.width = scene->camera.height = 1;
        scene->materials.resize(STUFFS);
        scene->materials[GROUND].rho = {0.5, 0.5, 0.5};
        Material& plate = scene->materials[GLOWING];
        plate.rho = {0, 0, 0};
        plate.emitted = {EMITTED, EMITTED, EMITTED};
        plate.opacity = {AlphaMode::BLEND, Real(0.5), COVER, -1};
        scene->materials[WHITE_SHEET].rho = {SHEET_RHO, SHEET_RHO, SHEET_RHO};
        return scene;
    }

    // Everything the upper face of the floor gets is wanted, and the floor is not asked to look.
    gaze::Region wants_the_floor(World& world) {
        gaze::Region wanted;
        wanted.cells = {FLOOR};
        wanted.joined[FLOOR] = 0;
        const Asset& floor = world.asset(FLOOR);
        CellDemand& w = wanted.demand[FLOOR];
        w.in.assign(floor.entries.in_ref.size(), {});
        for (const int i : floor.face_in[PLUS_Y]) {
            w.in[static_cast<std::size_t>(i)] = {1, 1, 1};
        }
        w.out.assign(floor.entries.out_ref.size(), {1, 1, 1});
        w.through = w.out;
        w.sets = floor.emitted_private;
        for (std::vector<Colour>& set : w.sets) {
            std::fill(set.begin(), set.end(), Colour{1, 1, 1});
        }
        return wanted;
    }
    GazeCounts counts() {
        GazeCounts g;
        g.line_price = 0.1;
        g.source_price = 0.1;
        g.look_side = 4;
        g.look_points = 2;
        g.lamp_share = 2;
        g.line_steps = 64;
        g.max_tries = 1;
        g.branch_target = 1e-3;
        return g;
    }

    struct Case {
        const char* name;
        bool shade, in_face, leaves;
    };

    // `shade`: a black sheet under a part of the plate, in the lamp's region. `in_face`: the plate lies in the lower face
    // of its region. `leaves`: its lines are given as lines that leave a surface, with that face.
    int light_on_floor(const Case& c) {
        constexpr Real DROP = 0.2;
        const Vec2 shade_lo{0.05, -0.1}, shade_hi{0.3, 0.3};
        auto scene = with_materials(c.name);
        const Real h = SIDE / 2, r = PLATE, half = PLATE / 2;
        region(scene.get(), "floor", {-h, -0.5, -h}, {h, 0, h});
        region(scene.get(), "lamp", {-r, c.in_face ? HEIGHT : HEIGHT - r, -r}, {r, HEIGHT + r, r});
        sheet(scene.get(), {-h, -h}, {h, h}, 0, GROUND);
        sheet(scene.get(), {-half, -half}, {half, half}, HEIGHT, GLOWING);
        if (c.shade) {
            sheet(scene.get(), shade_lo, shade_hi, HEIGHT - DROP, BLACK);
        }
        UnifiedScene unified = unified_scene(scene, N, K, {}, {});
        if (c.leaves) {
            unified.cells[LAMP].source.emit = [emit = unified.cells[LAMP].source.emit](int k, int of, Vec2 u, Vec2 v) {
                Line line = emit(k, of, u, v);
                line.start = Line::Start::LEAVE;
                return line;
            };
        }
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& cell : unified.cells) {
            cells.push_back(&cell);
        }
        const Carrier carrier(cells);
        AssetStore store;
        World world(carrier, {2, 2, 16, 1}, 1, store);

        const gaze::Region wanted = wants_the_floor(world);
        GazeCounts g = counts();
        Real sum = 0, squares = 0;
        long lines = 0;
        for (int k = 1; k <= RUNS; ++k) {
            g.stream = static_cast<std::uint64_t>(k);
            const Sources s = find_sources(world, wanted, g);
            lines = s.lines;
            Real all = 0;
            for (const auto& [cell, at] : s.laid) {
                // `in`: what a connection or a look would bring beside them.
                for (const std::vector<Colour>* const arriving : {&at.in, &at.met}) {
                    for (std::size_t i = 0; cell == FLOOR && i < arriving->size(); ++i) {
                        all += (*arriving)[i].x;
                    }
                }
            }
            sum += all;
            squares += all * all;
        }
        const Real mean = sum / RUNS, error = std::sqrt(std::max<Real>(0, squares / RUNS - mean * mean) / (RUNS - 1));
        constexpr int M = 60;
        Real expected = 0;
        for (int k = 0; k < M * M; ++k) {
            const Vec2 p{PLATE * ((k % M + Real(0.5)) / M - Real(0.5)), PLATE * ((k / M + Real(0.5)) / M - Real(0.5))};
            Real share = share_down(p, HEIGHT, {-h, -h}, {h, h});
            if (c.shade) {
                // What the sheet stops of it: the floor as seen through the sheet's plane.
                const auto onto = [&](Real edge, Real of) { return of + (edge - of) * DROP / HEIGHT; };
                share -= share_down(p, DROP, {std::max(shade_lo.x, onto(-h, p.x)), std::max(shade_lo.y, onto(-h, p.y))},
                                    {std::min(shade_hi.x, onto(h, p.x)), std::min(shade_hi.y, onto(h, p.y))});
            }
            expected += PI * EMITTED * COVER * PLATE * PLATE / (M * M) * share;
        }
        const Real allowed = STANDARD_ERRORS * error + numerics().check_rows_class_mean * expected;
        const bool good = std::abs(mean - expected) <= allowed && lines > 0 && world.asset(LAMP).emits_by_lines;
        std::printf("%-58s by %ld lines %.6f  expected %.6f  allowed %.1e%s\n", c.name, lines, double(mean), double(expected),
                    double(allowed), good ? "" : "  FAILED");
        return good ? 0 : 1;
    }

    // A white sheet upright beside the plate, x = AWAY: it scatters what it gets of the plate, on the plate's side.
    int glow_on_floor() {
        constexpr Real AWAY = 0.35, WIDE = 0.35, h = SIDE / 2, r = PLATE, half = PLATE / 2;
        auto scene = with_materials("a plate beside a white sheet");
        region(scene.get(), "floor", {-h, -0.5, -h}, {h, 0, h});
        region(scene.get(), "lamp", {-r, HEIGHT - r, -r}, {r, HEIGHT + r, r});
        sheet(scene.get(), {-h, -h}, {h, h}, 0, GROUND);
        sheet(scene.get(), {-half, -half}, {half, half}, HEIGHT, GLOWING);
        const Vec3 p[4] = {{AWAY, HEIGHT - WIDE, -WIDE}, {AWAY, HEIGHT - WIDE, WIDE}, {AWAY, HEIGHT + WIDE, WIDE}, {AWAY, HEIGHT + WIDE, -WIDE}};
        for (const auto& k : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
            Triangle t;
            t.material = WHITE_SHEET;
            t.two_sided = true;
            t.p = {p[k[0]], p[k[1]], p[k[2]]};
            scene->triangles.push_back(t);
        }
        const UnifiedScene unified = unified_scene(scene, 2 * N, 2 * K, {}, {});
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& cell : unified.cells) {
            cells.push_back(&cell);
        }
        const Carrier carrier(cells);
        AssetStore store;
        World world(carrier, {2, 2, 16, 1}, 1, store);
        const gaze::Region wanted = wants_the_floor(world);
        GazeCounts g = counts();
        g.history = true;
        g.source_price = 0.01;
        // No look and no line comes to the plate's region here, and it is not near: it is given as met.
        Sources known;
        known.met = {LAMP};
        long others = 0;
        Real sum = 0, squares = 0;
        for (int k = 1; k <= RUNS; ++k) {
            g.stream = static_cast<std::uint64_t>(k);
            const long unmet = static_cast<long>(entry_sources(world, wanted, g, nullptr).met.size());
            Sources s = entry_sources(world, wanted, g, &known);
            add_lines(world, wanted, g, &s);
            others += unmet;
            Real all = 0;
            const auto at = s.apart[SCATTERED].find(FLOOR);
            for (std::size_t i = 0; at != s.apart[SCATTERED].end() && i < at->second.in.size(); ++i) {
                all += at->second.in[i].x;
            }
            sum += all;
            squares += all * all;
        }
        const Real mean = sum / RUNS, error = std::sqrt(std::max<Real>(0, squares / RUNS - mean * mean) / (RUNS - 1));
        // From the middles of M x M parts of the sheet: what it gets of the plate's two sides, and of its answer what
        // meets the floor, less what the plate stops on the way.
        constexpr int M = 16, D = 48;
        const auto middle = [](int k, int of, Real side) { return side * ((k + Real(0.5)) / of - Real(0.5)); };
        Real expected = 0;
        for (int i = 0; i < M * M; ++i) {
            const Vec3 q{AWAY, HEIGHT + middle(i / M, M, 2 * WIDE), middle(i % M, M, 2 * WIDE)};
            Real gets = 0, sends = 0;
            for (int j = 0; j < M * M; ++j) {
                const Vec3 d = Vec3{middle(j / M, M, PLATE), HEIGHT, middle(j % M, M, PLATE)} - q;
                const Real r2 = dot(d, d);
                gets += COVER * EMITTED * -d.x * std::abs(d.y) / (r2 * r2) * PLATE * PLATE / (M * M);
            }
            for (int j = 0; j < D * D; ++j) {
                // Even in the cosine to the sheet's normal, -x.
                const Real u = (j / D + Real(0.5)) / D, turn = 2 * PI * (j % D + Real(0.5)) / D, s = std::sqrt(u);
                const Vec3 d{-std::sqrt(1 - u), s * std::cos(turn), s * std::sin(turn)};
                const Vec3 floor = q + (-q.y / d.y) * d, plane = q + ((HEIGHT - q.y) / d.y) * d;
                const bool meets = d.y < 0 && std::abs(floor.x) < h && std::abs(floor.z) < h;
                const bool stopped = q.y > HEIGHT && std::abs(plane.x) < half && std::abs(plane.z) < half;
                sends += meets ? (stopped ? 1 - COVER : 1) / (D * D) : 0;
            }
            expected += SHEET_RHO * gets * sends * 4 * WIDE * WIDE / (M * M);
        }
        // (An entry of the lamp's cell is a mean over a bin and a direction square.)
        constexpr Real ENTRY = 0.1;
        const Real allowed = STANDARD_ERRORS * error + ENTRY * expected;
        const bool good = std::abs(mean - expected) <= allowed && others == 0 && world.asset(LAMP).emits_by_lines;
        std::printf("%-58s glow %.6f  expected %.6f  allowed %.1e%s\n", "a white sheet upright beside the plate", double(mean),
                    double(expected), double(allowed), good ? "" : "  FAILED");
        return good ? 0 : 1;
    }
}  // namespace

int main() {
    int failures = 0;
    for (const Case& c : {Case{"a plate inside its region", false, false, false},
                          {"the same over a sheet of its own cell that hides a part", true, false, false},
                          {"a plate in the lower face of its region", false, true, false},
                          {"the same, its lines given as leaving a surface", false, true, true}}) {
        failures += light_on_floor(c);
    }
    failures += glow_on_floor();
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
