// The light kept apart by what a read finds again of it (docs/gaze.md 11). On hand-made cells a floor under a region that
// lets all light pass, beside a mirror, lit by a lamp or by a sun: each class of light against closed forms,
// whichever way an entry takes what comes through; that the classes add up; and that the light itself is the same to the
// bit. Then lamps with a shade, a mirror, a glass or a half-covering sheet in their own cell; and single
// lines of a source without extent through chains of sharp events.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "../../../src/backend/gaze/sources/lines/light_line.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/gaze/look.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/empty/empty_space.hpp"
#include "bolt/frontend/handmade/diffuse_slab.hpp"
#include "bolt/frontend/handmade/lamp.hpp"
#include "bolt/frontend/handmade/mirror_slab.hpp"
#include "bolt/frontend/handmade/scattering_box.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, K = 4, RUNS = 96, FEW = 24, LAMP = 2;
    constexpr const char* CLASSES[] = {"direct", "turned", "scattered", "unfound"};
    constexpr int PLUS_X = 1, MINUS_X = 0, MINUS_Y = 2, PLUS_Y = 3;
    constexpr Real STANDARD_ERRORS = 4, RHO = 0.5, SHINE = 0.8, RADIANCE = 2, HEIGHT = 2;
    enum Cell { FLOOR, CLEAR, MIRROR, OTHER };

    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-66s %.6f  expected %.6f  allowed %.1e%s\n", what.c_str(), double(got), double(expected), double(allowed),
                    good ? "" : "  FAILED");
        std::fflush(stdout);
    }

    UnifiedCell at(HandmadeCell h, Vec3 lo, Vec3 hi) {
        h.cell.placement.origin = 0.5 * (lo + hi);
        return std::move(h.cell);
    }

    // The floor [0, 6] x [-3, 3], the clear region over it up to .5, the mirror in the plane x = 0 up to 2.5; then `more`.
    struct Scene {
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;
        gaze::Region region;

        explicit Scene(const std::vector<UnifiedCell>& more, bool mirror = true, Real rho = RHO) {
            const FieldBuildCounts passage{4, 4, 16, 1};
            const auto add = [&](const auto& make, Vec3 lo, Vec3 hi) { cells.push_back(at(make(0.5 * (hi - lo)), lo, hi)); };
            add([&](Vec3 half) { return diffuse_slab(half, N, K, PLUS_Y, {rho, rho, rho}, SlabParts::BOTH, passage); }, {0, -0.2, -3},
                {6, 0, 3});
            add([&](Vec3 half) { return scattering_box(half, N, K, 0, {0, 0, 0}); }, {0, 0, -3}, {6, 0.5, 3});
            if (mirror) {
                add([&](Vec3 half) { return mirror_slab(half, N, K, PLUS_X, {SHINE, SHINE, SHINE}); }, {-0.2, 0, -3}, {0, 2.5, 3});
            }
            cells.insert(cells.end(), more.begin(), more.end());
            std::vector<const UnifiedCell*> pointers;
            for (const UnifiedCell& c : cells) {
                pointers.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(pointers);
            world = std::make_unique<World>(*carrier, passage, 1, store);
            for (int c = 0; c < carrier->count(); ++c) {
                if (!cells[static_cast<std::size_t>(c)].geometry.has_region()) {
                    continue;
                }
                const Asset& a = world->asset(c);
                region.cells.push_back(c);
                region.joined[c] = 0;
                CellDemand& w = region.demand[c];
                w.in.assign(a.entries.in_ref.size(), {1, 1, 1});
                w.out.assign(a.entries.out_ref.size(), {1, 1, 1});
                w.through = w.out;
                w.sets = a.emitted_private;
                for (std::vector<Colour>& set : w.sets) {
                    std::fill(set.begin(), set.end(), Colour{1, 1, 1});
                }
            }
        }

        // The relations of a face: by lines, or in the field where that is open.
        void ask(Face face, bool lines, const GazeCounts& g) {
            const Asset& a = world->asset(face.cell);
            std::vector<Port> in;
            std::vector<Real> demand;
            for (const int i : a.face_in[static_cast<std::size_t>(face.face)]) {
                in.push_back({face.cell, i});
                demand.push_back(lines ? 30 * g.line_price : g.line_price / 2);
            }
            region.asked.insert(face);
            for (Relation& r : look_out(*world, face, in, demand, g, nullptr)) {
                region.relations[r.in] = std::move(r);
            }
        }
    };

    enum Way { LINES, FIELD, NOT_ASKED };

    GazeCounts counts(int stream, bool history) {
        GazeCounts g;
        g.line_price = 0.1;
        g.source_price = 0.01;
        g.look_side = 4;
        g.look_points = 2;
        g.lamp_share = 0.25;
        g.line_steps = 64;
        g.max_tries = 256;
        g.branch_target = 1e-3;
        g.max_waves = 1000;
        g.stream = static_cast<std::uint64_t>(stream);
        g.history = history;
        return g;
    }

    // The frame with the faces asked: the floor (or `face`) one way; in the field, what the clear region itself sees too.
    gaze::Frame frame_of(Scene* s, Face face, Way way, const GazeCounts& g) {
        s->region.asked.clear();
        s->region.relations.clear();
        if (way != NOT_ASKED) {
            s->ask(face, way == LINES, g);
        }
        for (int f = 0; way == FIELD && f < 6; ++f) {
            s->ask({CLEAR, f}, true, g);
        }
        gaze::Frame frame;
        frame.region = s->region;
        frame.sources = find_sources(*s->world, s->region, g);
        frame.light = drive(*s->world, s->region, frame.sources, g);
        return frame;
    }

    struct Mean {
        Real sum = 0, squares = 0;
        int count = 0;
        void add(Real v) {
            ++count;
            sum += v;
            squares += v * v;
        }
        Real mean() const { return sum / count; }
        Real error() const { return std::sqrt(std::max<Real>(0, squares / count - mean() * mean()) / (count - 1)); }
    };

    // The largest gap between the classes together and all that arrives at an entry, over what arrives: of the waves, and of
    // the lines of sources without extent that crossed it.
    Real gap_of(const gaze::Frame& frame, const std::map<int, Arrived>& arrived) {
        Real gap = 0;
        const auto compare = [&gap](const auto& parts, const std::vector<Colour>& whole) {
            for (std::size_t i = 0; i < whole.size(); ++i) {
                Real sum = 0;
                for (const std::vector<Colour>& part : parts) {
                    sum += part.empty() ? 0 : part[i].x;
                }
                gap = std::max(gap, whole[i].x > 0 ? std::abs(sum - whole[i].x) / whole[i].x : sum);
            }
        };
        for (const auto& [c, at] : arrived) {
            const auto light = frame.light.cells.find(c);
            const auto laid = frame.sources.laid.find(c);
            compare(at.in, light != frame.light.cells.end() ? light->second.in : std::vector<Colour>{});
            compare(at.crossed, laid != frame.sources.laid.end() ? laid->second.met : std::vector<Colour>{});
        }
        return gap;
    }

    // Each class on a face.
    std::array<Real, HISTORIES> on_face(const Asset& asset, const Arrived& at, int face) {
        std::array<Real, HISTORIES> sum{};
        static const std::vector<Colour> none;
        for (std::size_t h = 0; h < HISTORIES; ++h) {
            for (const std::vector<Colour>* const part : {h < SOLVED ? &at.in[h] : &none, &at.crossed[h]}) {
                for (const int i : asset.face_in[static_cast<std::size_t>(face)]) {
                    sum[h] += part->empty() ? 0 : (*part)[static_cast<std::size_t>(i)].x;
                }
            }
        }
        return sum;
    }

    bool same(const std::vector<Colour>& a, const std::vector<Colour>& b) {
        return std::equal(a.begin(), a.end(), b.begin(), b.end(),
                          [](Colour x, Colour y) { return x.x == y.x && x.y == y.y && x.z == y.z; });
    }

    // Each class on a face over many streams.
    void face_by_history(const std::string& name, Scene* s, Face face, Way way, const std::array<Real, HISTORIES>& expected,
                         Real entry_error) {
        static const char* const WAYS[] = {", asked by lines", ", asked in the field", ", not asked"};
        std::array<Mean, HISTORIES> mean;
        Real gap = 0;
        for (int k = 1; k <= RUNS; ++k) {
            const gaze::Frame frame = frame_of(s, face, way, counts(k, true));
            const std::map<int, Arrived> all = arrived(*s->world, frame);
            gap = std::max(gap, gap_of(frame, all));
            const std::array<Real, HISTORIES> sum = on_face(s->world->asset(face.cell), all.at(face.cell), face.face);
            for (std::size_t h = 0; h < HISTORIES; ++h) {
                mean[h].add(sum[h]);
            }
            if (k == 1) {
                const gaze::Frame plain = frame_of(s, face, way, counts(k, false));
                bool bits = plain.light.cells.size() == frame.light.cells.size();
                for (const auto& [c, light] : plain.light.cells) {
                    const CellLight& other = frame.light.cells.at(c);
                    bits = bits && same(light.in, other.in) && same(light.out, other.out) && same(light.through, other.through);
                }
                hold(name + WAYS[way] + ": light that differs without the record", bits ? 0 : 1, 0, 0);
            }
        }
        const Real whole = expected[DIRECT] + expected[TURNED] + expected[SCATTERED] + expected[UNFOUND];
        for (std::size_t h = 0; h < HISTORIES; ++h) {
            hold("  " + std::string(CLASSES[h]), mean[h].mean(), expected[h],
                 STANDARD_ERRORS * mean[h].error() + entry_error * expected[h] + numerics().check_two_level * whole);
        }
        hold("  the largest gap between the classes and all", gap, 0, numerics().check_two_level);
    }

    // The share of what the point (x, h, z) sends down that meets the floor.
    Real share_down(Real x, Real h, Real z) {
        const auto corner = [h](Real a, Real b) {
            const Real p = std::sqrt(a * a + h * h), q = std::sqrt(b * b + h * h);
            return (a / p * std::atan(b / p) + b / q * std::atan(a / q)) / (2 * PI);
        };
        return corner(6 - x, 3 - z) + corner(x, 3 - z) + corner(6 - x, 3 + z) + corner(x, 3 + z);
    }

    void a_lamp() {
        const Vec3 lo{1.3, HEIGHT, -0.2}, hi{1.7, HEIGHT + Real(0.2), 0.2};
        Scene s({at(bolt::lamp(0.5 * (hi - lo), N, K, MINUS_Y, {0, 0}, {1, 1}, {RADIANCE, RADIANCE, RADIANCE}), lo, hi)});
        constexpr int M = 60;
        std::array<Real, HISTORIES> expected{};
        for (int k = 0; k < M * M; ++k) {
            const Real x = lo.x + Real(0.4) * (k % M + Real(0.5)) / M, z = lo.z + Real(0.4) * (k / M + Real(0.5)) / M;
            const Real part = PI * RADIANCE * Real(0.16) / (M * M);
            // The mirror shows the lamp at -x, and covers every way from there to the floor.
            expected[DIRECT] += part * share_down(x, HEIGHT, z);
            expected[TURNED] += SHINE * part * share_down(-x, HEIGHT, z);
        }
        face_by_history("a floor by a mirror under a lamp", &s, {FLOOR, PLUS_Y}, LINES, expected, 0);
        // An entry of the region does not know where in it the light goes: it can err by what misses the floor.
        const Real missing = 1 - expected[DIRECT] / (PI * RADIANCE * Real(0.16));
        face_by_history("the same", &s, {FLOOR, PLUS_Y}, FIELD, expected, missing);
        // No line of its own finds what is turned.
        face_by_history("the same", &s, {FLOOR, PLUS_Y}, NOT_ASKED, {expected[DIRECT], 0, 0}, 0);
    }

    // What a floor 6 wide and `deep` from the wall on, of radiosity 1, sends to the wall, 2 high.
    Real to_wall(Real deep) {
        const Real w = deep / 6, h = Real(2) / 6, a = w * w, b = h * h, c = a + b, r = std::sqrt(c);
        const Real log = std::log((1 + a) * (1 + b) / (1 + c)) + a * std::log(a * (1 + c) / ((1 + a) * c)) +
                         b * std::log(b * (1 + c) / ((1 + b) * c));
        return 6 * deep * (w * std::atan(1 / w) + h * std::atan(1 / h) - r * std::atan(1 / r) + log / 4) / (PI * w);
    }

    // A sun towards the mirror and down; and what the floor scatters to a black wall at its other end.
    void a_sun() {
        const Vec3 down{-0.6, -0.8, 0};
        const FieldBuildCounts passage{4, 4, 16, 1};
        const Vec3 lo{6, 0, -3}, hi{6.2, 2, 3};
        const UnifiedCell wall = at(diffuse_slab(0.5 * (hi - lo), N, K, MINUS_X, {0, 0, 0}, SlabParts::BOTH, passage), lo, hi);
        const UnifiedCell sun = EmptySpace({0, 0, 0}, 30).add(DirectionalSource{down, {3, 3, 3}, 0}).unified();
        Scene s({wall, sun});
        // The wall throws a shadow 2 * .6 / .8 long at its end of the floor; the mirror sends down what meets it.
        const Real floor_direct = 3 * Real(0.8) * 6 * (6 - 2 * Real(0.6) / Real(0.8)), turned = SHINE * 3 * Real(0.6) * Real(2.5) * 6;
        face_by_history("the floor under a sun", &s, {FLOOR, PLUS_Y}, NOT_ASKED, {floor_direct, 0, 0, turned}, 0);
        // (No line and no connection finds a sun without a width in a mirror.)
        // The floor lit from 1.5 of the wall on, and by the mirror up to 1.875 of it; and all that once more in the mirror.
        const auto over = [](Real from, Real to) { return to_wall(to) - to_wall(from); };
        const Real straight = 3 * Real(0.8), mirrored = SHINE * straight;
        const Real scattered = RHO * (straight * (over(1.5, 6) + SHINE * over(6, 10.5)) +
                                      mirrored * (over(4.125, 6) + SHINE * over(6, 7.875)));
        // The lines read the sun's light by in-entry: the edge of what the mirror sends lies inside one.
        face_by_history("a black wall that sees the floor", &s, {OTHER, MINUS_X}, LINES, {0, 0, scattered}, 0.01);
    }

    // The level rectangle about (x, z), `wide` by `deep`, at the height y.
    void level(bolt::Scene* scene, Real x, Real z, Real wide, Real deep, Real y, int material, int mesh = -1, bool up = true) {
        const Real a = wide / 2, b = deep / 2;
        const Vec3 p[4] = {{x - a, y, z - b}, {x - a, y, z + b}, {x + a, y, z + b}, {x + a, y, z - b}};
        for (const auto& k : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
            Triangle t;
            t.material = material;
            t.two_sided = mesh < 0;
            t.mesh = mesh;
            t.p = up ? std::array<Vec3, 3>{p[k[0]], p[k[1]], p[k[2]]} : std::array<Vec3, 3>{p[k[0]], p[k[2]], p[k[1]]};
            scene->triangles.push_back(t);
        }
    }

    // A closed block of glass: [lo, hi].
    void block(bolt::Scene* scene, Vec3 lo, Vec3 hi, int material, int mesh) {
        const auto side = [&](Vec3 at, Vec3 a, Vec3 b) {
            const Vec3 p[4] = {at, at + a, at + a + b, at + b};
            for (const auto& k : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
                Triangle t;
                t.material = material;
                t.mesh = mesh;
                t.p = {p[k[0]], p[k[1]], p[k[2]]};
                scene->triangles.push_back(t);
            }
        };
        const Vec3 x{hi.x - lo.x, 0, 0}, y{0, hi.y - lo.y, 0}, z{0, 0, hi.z - lo.z};
        side(lo, y, x);
        side(lo, x, z);
        side(lo, z, y);
        side(lo + z, x, y);
        side(lo + y, z, x);
        side(lo + x, y, z);
    }

    enum Stuff { WHITE, EMITTER, SHINY, ROUGH, GLASS, VEIL, STUFFS };
    std::shared_ptr<bolt::Scene> with_materials(const char* name) {
        auto scene = std::make_shared<bolt::Scene>();
        scene->name = name;
        scene->camera.width = scene->camera.height = 1;
        scene->materials.resize(STUFFS);
        scene->materials[WHITE].rho = {RHO, RHO, RHO};
        scene->materials[EMITTER].emitted = {5, 5, 5};
        scene->materials[SHINY].mirror = true;
        scene->materials[SHINY].rho = {0.9, 0.9, 0.9};
        Material& rough = scene->materials[ROUGH];
        rough.gltf = true;
        rough.rho = {0.9, 0.9, 0.9};
        rough.metallic = 1;
        rough.roughness = 0.2;
        Material& glass = scene->materials[GLASS];
        glass.gltf = true;
        glass.rho = {0.99, 0.99, 0.99};
        glass.roughness = 0;
        glass.transmission = 1;
        glass.ior = 1.5;
        scene->materials[VEIL].opacity = {AlphaMode::BLEND, 0.5, 0.5, -1};
        return scene;
    }
    void region_of(bolt::Scene* scene, const char* name, Vec3 lo, Vec3 hi) {
        scene->regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)});
    }

    // What of the lamp of `a_lamp_with` meets the floor straight and after a turn, by even directions from its points: the
    // mirror, the shade and the lamp itself stop or turn a way, the glass is passed by its Fresnel terms, summed over what
    // goes to and fro in it (its shift of the way is left out, and the .99 of its colour).
    enum Optics { MIRROR_OVER, GLASS_UNDER, MIRROR_AND_SHADE, SHEET_UNDER };
    std::array<Real, 2> on_floor_by(Optics optics) {
        constexpr int M = 12, D = 96;
        constexpr Real LAMP_AT = 2.2, MIRROR_AT = 2.5, PLATE_HALF = 0.15, RADIOSITY = PI * 5;
        std::array<Real, 2> sum{};
        const auto inside = [](Vec2 p, Vec2 lo, Vec2 hi) { return p.x > lo.x && p.x < hi.x && p.y > lo.y && p.y < hi.y; };
        for (int k = 0; k < M * M; ++k) for (int d = 0; d < D * D; ++d) {
            const auto middle = [](int n, int of) { return (n + Real(0.5)) / of; };
            const Vec2 p{3 + PLATE_HALF * (2 * middle(k % M, M) - 1), PLATE_HALF * (2 * middle(k / M, M) - 1)};
            // Even in the squared sine of the angle to the plate's normal: `per` is the way along for a way down of 1.
            const Real u = middle(d % D, D), turn = 2 * PI * middle(d / D, D), along = std::sqrt(u / (1 - u));
            const Vec2 per{along * std::cos(turn), along * std::sin(turn)};
            const Real part = RADIOSITY * 4 * PLATE_HALF * PLATE_HALF / (Real(M * M) * D * D);
            const auto meets = [&](Real down, Vec2 lo, Vec2 hi) { return inside(p + down * per, lo, hi); };
            const Vec2 floor_lo{0, -3}, floor_hi{6, 3}, shade_lo{2.55, -0.5}, shade_hi{2.85, 0.5};
            const bool shade = optics == MIRROR_AND_SHADE;
            if (meets(LAMP_AT, floor_lo, floor_hi) && !(shade && meets(LAMP_AT - Real(1.9), shade_lo, shade_hi))) {
                if (optics == GLASS_UNDER && meets(LAMP_AT - Real(1.8), {2.45, -0.55}, {3.55, 0.55})) {
                    const Real in = std::sqrt(1 - u), out = std::sqrt(1 - u / Real(2.25));
                    const Real a = (in - Real(1.5) * out) / (in + Real(1.5) * out), b = (Real(1.5) * in - out) / (Real(1.5) * in + out);
                    const auto through = [](Real back) { return (1 - back) / (1 + back); };
                    sum[TURNED] += part * (through(a * a) + through(b * b)) / 2;
                } else if (optics == SHEET_UNDER && meets(LAMP_AT - Real(1.8), {2.45, -0.55}, {3.55, 0.55})) {
                    sum[DIRECT] += part / 2;
                } else {
                    sum[DIRECT] += part;
                }
            }
            const Real up = MIRROR_AT - LAMP_AT;
            if ((optics == MIRROR_OVER || shade) && meets(up, {2.5, -0.5}, {3.5, 0.5}) &&
                !meets(2 * up, {3 - PLATE_HALF, -PLATE_HALF}, {3 + PLATE_HALF, PLATE_HALF}) &&
                !(shade && meets(up + MIRROR_AT - Real(1.9), shade_lo, shade_hi)) && meets(up + MIRROR_AT, floor_lo, floor_hi)) {
                sum[TURNED] += Real(0.9) * part;
            }
        }
        return sum;
    }

    // A lamp with other things in its own cell, on a black floor that looks by lines or is not asked: what a mirror over
    // the lamp or a cover glass under it turns is turned, what a white shade under a part of it sends on is scattered,
    // with a mirror there too, and what comes through a sheet that half covers it is direct. Its own lines bring all but
    // the glow, which a look or a connection finds: the two ways of the floor have the same of it.
    void a_lamp_with(const char* name, Optics optics, const std::array<bool, HISTORIES>& holds) {
        auto scene = with_materials(name);
        region_of(scene.get(), "lamp", {2.4, 1.5, -0.6}, {3.6, 2.7, 0.6});
        level(scene.get(), 3, 0, 0.3, 0.3, 2.2, EMITTER);
        if (optics == GLASS_UNDER) {
            block(scene.get(), {2.45, 1.7, -0.55}, {3.55, 1.8, 0.55}, GLASS, 0);
        } else if (optics == SHEET_UNDER) {
            level(scene.get(), 3, 0, 1.1, 1.1, 1.8, VEIL);
        } else {
            level(scene.get(), 3, 0, 1, 1, 2.5, SHINY);
        }
        if (optics == MIRROR_AND_SHADE) {
            level(scene.get(), 2.7, 0, 0.3, 1, 1.9, WHITE);
        }
        const UnifiedScene unified = unified_scene(scene, N, K, {}, {});
        // (On a floor that scatters, the lines would find its light too, by the mirror.)
        Scene s({unified.cells[0]}, false, 0);
        hold(std::string(name) + ": the lamp goes by its own lines", s.world->asset(LAMP).emits_by_lines ? 1 : 0, 1, 0);
        std::array<std::array<Mean, HISTORIES>, 2> mean;
        Real gap = 0;
        for (const Way way : {LINES, NOT_ASKED}) {
            for (int k = 1; k <= FEW; ++k) {
                const gaze::Frame frame = frame_of(&s, {FLOOR, PLUS_Y}, way, counts(k, true));
                const std::map<int, Arrived> all = arrived(*s.world, frame);
                gap = std::max(gap, gap_of(frame, all));
                const std::array<Real, HISTORIES> sum = on_face(s.world->asset(FLOOR), all.at(FLOOR), PLUS_Y);
                for (std::size_t h = 0; h < HISTORIES; ++h) {
                    mean[way == LINES ? 0 : 1][h].add(sum[h]);
                }
            }
        }
        hold("  the largest gap between the classes and all", gap, 0, numerics().check_two_level);
        // An entry of the lamp's cell is a mean of what a look resolves.
        constexpr Real ENTRY = 0.01, SOME = 0.01;
        // What the even directions miss at an edge, and the colour of the glass.
        constexpr Real RAYS = 0.003, COLOUR = 0.02;
        const std::array<Real, 2> by_rays = on_floor_by(optics);
        const Real all = mean[1][DIRECT].mean() + mean[1][TURNED].mean() + mean[1][SCATTERED].mean();
        for (std::size_t h = 0; h < HISTORIES; ++h) {
            const Mean &a = mean[0][h], &b = mean[1][h];
            const std::string what = "  " + std::string(CLASSES[h]);
            if (!holds[h]) {
                hold(what + ", either way", a.mean() + b.mean(), 0, 0);
            } else if (h == SCATTERED) {
                hold(what + ", asked by lines and not asked", a.mean(), b.mean(), STANDARD_ERRORS * (a.error() + b.error()) + ENTRY * all);
                hold("    there is some", b.mean() > SOME * all ? 1 : 0, 1, 0);
            } else {
                hold(what, b.mean(), by_rays[h], STANDARD_ERRORS * b.error() + (h == TURNED && optics == GLASS_UNDER ? COLOUR : RAYS) * all);
            }
        }
    }

    void lamps_with_optics() {
        a_lamp_with("a lamp under a mirror of its own cell", MIRROR_OVER, {true, true, false});
        a_lamp_with("a lamp behind a glass of its own cell", GLASS_UNDER, {true, true, false});
        a_lamp_with("a lamp with a mirror and a shade", MIRROR_AND_SHADE, {true, true, true});
        a_lamp_with("a lamp behind a sheet that half covers", SHEET_UNDER, {true, false, false});
    }

    // One line of a source without extent that meets the first thing at the origin and then, unless it is alone, the
    // second over it: in which class what arrives on the white sheets above and below is.
    void chain(const char* name, int first, int second, Vec3 direction, History expected, bool extent = false) {
        auto scene = with_materials(name);
        region_of(scene.get(), "below", {-20, -2.2, -20}, {20, -1.9, 20});
        level(scene.get(), 0, 0, 40, 40, -2, WHITE);
        region_of(scene.get(), "above", {-20, 3.9, -20}, {20, 4.2, 20});
        level(scene.get(), 0, 0, 40, 40, 4, WHITE);
        region_of(scene.get(), "first", {-0.6, -0.3, -0.6}, {0.6, 0.3, 0.6});
        if (first == GLASS) {
            block(scene.get(), {-0.5, -0.1, -0.5}, {0.5, 0.1, 0.5}, GLASS, 0);
        } else {
            level(scene.get(), 0, 0, 1, 1, 0, first);
        }
        if (second >= 0) {
            region_of(scene.get(), "second", {0.5, 1.7, -1}, {2.5, 2.3, 1});
            level(scene.get(), 1.5, 0, 1.8, 1.8, 2, second);
        }
        const UnifiedScene unified = unified_scene(scene, N, K, {}, {});
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : unified.cells) {
            cells.push_back(&c);
        }
        const Carrier carrier(cells);
        AssetStore store;
        World world(carrier, {2, 2, 32, 1}, 1, store);
        std::map<int, std::unique_ptr<EntryLocator>> locators;
        std::map<int, MetCell> met;
        for (int c = 0; c < static_cast<int>(scene->regions.size()); ++c) {
            const Asset& asset = world.asset(c);
            locators[c] = std::make_unique<EntryLocator>(world.cell(c).geometry, asset.entries);
            met[c] = {&asset.rays, locators[c].get()};
        }
        std::array<Real, HISTORIES> arrives{};
        for (int k = 0; k < 200; ++k) {
            LightStart start;
            start.direction = normalize(direction);
            start.point = Vec3{0.01, 0, 0.02} - Real(0.6) * start.direction;
            start.weight = {1, 1, 1};
            start.extent = extent;
            start.key = static_cast<std::uint64_t>(k) + 1;
            const LightLine line = follow_light(
                carrier, [&](int c) { return met.count(c) ? &met.at(c) : nullptr; }, start, 256, 1e-3);
            for (const Laid& laid : line.laid) {
                if (laid.as == Laid::As::INCIDENT && laid.cell <= 1) {
                    arrives[laid.history] += laid.flux.x / 200;
                }
            }
        }
        const Real all = arrives[DIRECT] + arrives[TURNED] + arrives[SCATTERED] + arrives[UNFOUND];
        hold(std::string(name) + ": in its class, of all that arrives", all > 0 ? arrives[expected] / all : 0, 1, 0);
        std::printf("  arrives: direct %.4f turned %.4f scattered %.4f unfound %.4f\n", double(arrives[DIRECT]), double(arrives[TURNED]),
                    double(arrives[SCATTERED]), double(arrives[UNFOUND]));
    }

    void chains() {
        const Vec3 slant{0.6, -0.8, 0};
        chain("a mirror", SHINY, -1, slant, UNFOUND);
        chain("a rough metal", ROUGH, -1, slant, TURNED);
        chain("a sun with a width, a mirror", SHINY, -1, slant, TURNED, true);
        chain("a mirror, then a rough metal", SHINY, ROUGH, slant, UNFOUND);
        chain("a rough metal, then a mirror", ROUGH, SHINY, slant, TURNED);
        chain("a pane along its normal", GLASS, -1, {0, -1, 0}, UNFOUND);
        chain("a pane .001 off its normal", GLASS, -1, {0.001, -1, 0}, UNFOUND);
        chain("a sheet that half covers", VEIL, -1, slant, DIRECT);
    }

    // A lamp over a sheet of its own cell: what leaves the cell straight, and the glow of the sheet.
    void a_glow() {
        constexpr Real EMITTED = 5, PLATE = 0.4, SHEET = 0.8, GAP = 0.3;
        const auto lamp_over = [&](Real rho) {
            auto scene = std::make_shared<bolt::Scene>();
            scene->name = "a lamp over a sheet";
            scene->camera.width = scene->camera.height = 1;
            scene->materials.resize(2);
            scene->materials[0].emitted = {EMITTED, EMITTED, EMITTED};
            scene->materials[1].rho = {rho, rho, rho};
            scene->regions.push_back({"lamp", {0, 0.5, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {0.5, 0.5, 0.5}});
            const auto sheet = [&](Real side, Real y, int material) {
                const Real h = side / 2;
                const Vec3 p[4] = {{-h, y, -h}, {-h, y, h}, {h, y, h}, {h, y, -h}};
                for (const auto& k : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
                    Triangle t;
                    t.material = material;
                    t.two_sided = true;
                    t.p = {p[k[0]], p[k[1]], p[k[2]]};
                    scene->triangles.push_back(t);
                }
            };
            sheet(PLATE, 0.2 + GAP, 0);
            sheet(SHEET, 0.2, 1);
            return scene;
        };
        std::array<Real, 2> direct{}, scattered{};
        for (const std::size_t k : {0, 1}) {
            const UnifiedScene unified = unified_scene(lamp_over(k == 0 ? Real(0) : RHO), N, K, {}, {});
            std::vector<const UnifiedCell*> cells;
            for (const UnifiedCell& c : unified.cells) {
                cells.push_back(&c);
            }
            const Carrier carrier(cells);
            AssetStore store;
            World world(carrier, {4, 4, 16, 1}, 1, store);
            const Asset& a = world.asset(0);
            Real gap = 0;
            for (std::size_t j = 0; j < a.emitted_out.size(); ++j) {
                const Real d = a.emitted_apart[DIRECT][j].x, c = a.emitted_apart[SCATTERED][j].x, all = a.emitted_out[j].x;
                direct[k] += d;
                scattered[k] += c;
                gap = std::max(gap, all > 0 ? std::abs(d + c - all) / all : d + c);
            }
            hold(k == 0 ? "a lamp over a black sheet of its own cell: gap of the two parts" : "over one that reflects half: the same", gap,
                 0, numerics().check_two_level);
        }
        // From the plate's middle square by square: what meets the sheet, and what of its answer meets the plate.
        constexpr int M = 24;
        Real meets = 0, back = 0;
        for (int i = 0; i < M * M; ++i) for (int j = 0; j < M * M; ++j) {
            const auto at = [](int k, Real side) { return Vec2{side * ((k % M + Real(0.5)) / M - Real(0.5)), side * ((k / M + Real(0.5)) / M - Real(0.5))}; };
            const Vec2 p = at(i, PLATE), q = at(j, SHEET), d = p - q;
            const Real r2 = dot(d, d) + GAP * GAP;
            meets += EMITTED * GAP * GAP / (r2 * r2) * PLATE * PLATE * SHEET * SHEET / (Real(M) * M * M * M);
        }
        // (The answer is taken as even over the sheet, as the cell's patches do in part: the check allows for it.)
        back = meets / (PI * EMITTED * PLATE * PLATE) * (PLATE * PLATE) / (SHEET * SHEET);
        const Real power = 2 * PI * EMITTED * PLATE * PLATE;
        // The cell's own operator is a quadrature: with 4 to 16 bins and 4 or 8 squares it is up to 2.5 % of the power off
        // here, to either side. That is no part of what is held, which is how the light is parted.
        const Real operator_error = 0.03 * power;
        hold("  over the black one: what leaves straight", direct[0], power - meets, operator_error);
        hold("  and no glow", scattered[0], 0, 0);
        hold("  over the other: straight, the same", direct[1], direct[0], numerics().check_two_level * power);
        hold("  and the glow", scattered[1], RHO * meets * (1 - back), RHO * meets * back + operator_error);
    }
}  // namespace

int main() {
    // A line for each case as it ends, with the seconds it took.
    const auto timed = [](const char* name, void (*cases)()) {
        const auto start = std::chrono::steady_clock::now();
        cases();
        std::printf("[%s: %.1f s]\n", name, double(std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count()));
        std::fflush(stdout);
    };
    timed("a glow", a_glow);
    timed("lamps with optics", lamps_with_optics);
    timed("chains", chains);
    timed("a lamp", a_lamp);
    timed("a sun", a_sun);
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
