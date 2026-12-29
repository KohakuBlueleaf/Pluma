// What an operator is made from, changed one thing at a time: each must give the cell another asset, and what is no
// part of the operator (a move, a cell that does not touch it) the same one.
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <thread>

#include "../../../src/backend/gaze/world/asset/world_entries.hpp"
#include "../../../src/backend/gaze/world/space/world_space.hpp"
#include "../../../src/backend/gaze/world/world_store.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

using namespace bolt;
using namespace bolt::gaze;

namespace {

    // The scene and the counts one asset is described by.
    struct Given {
        Scene scene;
        int n = 2, K = 2;
        KindChoice kind;
        FieldBuildCounts builder;
    };
    using Change = std::function<void(Given&)>;

    AssetKey key_of(const Given& g) {
        const UnifiedScene u = unified_scene(std::make_shared<const Scene>(g.scene), g.n, g.K, {}, g.kind);
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : u.cells) {
            cells.push_back(&c);
        }
        const Carrier carrier(cells);
        const SpaceIndex space(carrier);
        std::map<std::pair<int, int>, FaceContacts> made;
        const auto contacts = [&](CellFace f) -> const FaceContacts& {
            const auto [at, fresh] = made.try_emplace({f.cell, f.face});
            if (fresh) {
                at->second = contacts_of(carrier, space, f);
            }
            return at->second;
        };
        return asset_key(u.cells[0], cut_by(carrier, 0, cells_that_cut(carrier, 0, contacts), 1).entries, g.builder);
    }

    int region(Scene& s, const char* name, Vec3 lo, Vec3 hi) {
        s.regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                             Real(0.5) * (hi - lo)});
        return static_cast<int>(s.regions.size()) - 1;
    }

    // The parallelogram at `at` of the sides a and b, as two triangles.
    void sheet(Scene& s, Vec3 at, Vec3 a, Vec3 b, int material, int mesh = -1) {
        const Vec3 n = normalize(cross(a, b));
        const std::array<Vec3, 4> p{at, at + a, at + a + b, at + b};
        const std::array<Vec2, 4> uv{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}, Vec2{0, 1}};
        for (const std::array<std::size_t, 3>& k : {std::array<std::size_t, 3>{0, 1, 2}, {0, 2, 3}}) {
            Triangle t;
            t.material = material;
            t.two_sided = mesh < 0;
            t.mesh = mesh;
            for (std::size_t c = 0; c < 3; ++c) {
                t.p[c] = p[k[c]];
                t.uv[c] = uv[k[c]];
                t.normal[c] = mesh < 0 ? n : Vec3{};
                t.tangent[c] = mesh < 0 ? normalize(a) : Vec3{};
                t.tangent_w[c] = mesh < 0 ? 1 : 0;
            }
            s.triangles.push_back(t);
        }
    }
    void block(Scene& s, Vec3 lo, Vec3 hi, int material, int mesh) {
        const Vec3 x{hi.x - lo.x, 0, 0}, y{0, hi.y - lo.y, 0}, z{0, 0, hi.z - lo.z};
        sheet(s, lo, y, x, material, mesh);
        sheet(s, lo, x, z, material, mesh);
        sheet(s, lo, z, y, material, mesh);
        sheet(s, lo + z, x, y, material, mesh);
        sheet(s, lo + y, z, x, material, mesh);
        sheet(s, lo + x, y, z, material, mesh);
    }

    enum Kind { GLOSSY, LEAF, PANE, LAMP, MIRROR, GLASS };

    // A cell with a surface of every kind, a cell beside it that touches nothing, and five textures.
    Given everything() {
        Given g;
        Scene& s = g.scene;
        s.name = "one of each";
        s.camera.width = s.camera.height = 1;
        for (int k = 0; k < 5; ++k) {
            Texture t;
            t.image.width = t.image.height = 4;
            t.image.channels = 4;
            for (int i = 0; i < 64; ++i) {
                t.image.bytes.push_back(static_cast<std::uint8_t>(100 + (i * 37 + k * 11) % 120));
            }
            s.textures.push_back(t);
        }
        s.materials.resize(6);
        for (Material& m : s.materials) {
            m.rho = {Real(0.5), Real(0.4), Real(0.3)};
        }
        Material& glossy = s.materials[GLOSSY];
        glossy.gltf = true;
        glossy.metallic = Real(0.3);
        glossy.roughness = Real(0.6);
        glossy.base_texture = 0;
        glossy.coat = {Real(0.5), Real(0.2), 1, 2};
        glossy.normal = {3, Real(0.8)};
        s.materials[LEAF].gltf = s.materials[PANE].gltf = true;
        s.materials[LEAF].opacity = {AlphaMode::MASK, Real(0.5), Real(0.9), 4};
        s.materials[PANE].opacity = {AlphaMode::BLEND, Real(0.5), Real(0.7), -1};
        s.materials[LAMP].emitted = {2, 2, 1};
        s.materials[MIRROR].mirror = true;
        Material& glass = s.materials[GLASS];
        glass.gltf = true;
        glass.roughness = 0;
        glass.transmission = 1;
        glass.ior = Real(1.5);
        glass.attenuation = {Real(0.2), Real(0.1), Real(0.3)};
        region(s, "kept", {0, 0, 0}, {1, 1, 1});
        region(s, "apart", {3, 0, 0}, {4, 1, 1});
        const Vec3 x{Real(0.3), 0, 0}, z{0, 0, Real(0.3)};
        const auto at = [](Real a, Real b, Real c) { return Vec3{a, b, c}; };
        sheet(s, at(Real(0.1), Real(0.2), Real(0.1)), z, x, GLOSSY);
        sheet(s, at(Real(0.6), Real(0.3), Real(0.1)), z, x, LEAF);
        sheet(s, at(Real(0.1), Real(0.4), Real(0.6)), z, x, PANE);
        sheet(s, at(Real(0.6), Real(0.9), Real(0.6)), x, z, LAMP);
        sheet(s, at(Real(0.1), Real(0.7), Real(0.1)), z, x, MIRROR);
        block(s, at(Real(0.6), Real(0.5), Real(0.6)), at(Real(0.8), Real(0.7), Real(0.8)), GLASS, 0);
        sheet(s, at(Real(3.1), Real(0.5), Real(0.1)), z, x, GLOSSY);
        return g;
    }

    Given with_haze() {
        Given g = everything();
        Medium m;
        m.region = 0;
        m.extinction = Real(0.7);
        m.albedo = {Real(0.5), Real(0.6), Real(0.7)};
        m.g = Real(0.2);
        g.scene.media.push_back(m);
        return g;
    }

    // A cell wholly inside a glass block, whose surfaces are the six cells' around it.
    Given inside_glass() {
        Given g = everything();
        Scene& s = g.scene;
        block(s, {-1, -1, -1}, {2, 2, 2}, GLASS, 1);
        const Real a = Real(-1.5), b = Real(2.5);
        region(s, "left", {a, a, a}, {0, b, b});
        region(s, "right", {1, a, a}, {b, b, b});
        region(s, "below", {0, a, a}, {1, 0, b});
        region(s, "above", {0, 1, a}, {1, b, b});
        region(s, "behind", {0, 0, a}, {1, 1, 0});
        region(s, "before", {0, 0, 1}, {1, 1, b});
        s.materials.push_back(s.materials[GLASS]);
        for (Triangle& t : s.triangles) {
            t.material = t.mesh == 1 ? GLASS + 1 : t.material;
        }
        return g;
    }

    // The first triangle of the cell apart.
    constexpr std::size_t APART = 22;

    int failures = 0, tried = 0;

    void expect(const char* what, const Given& base, const Change& change, bool same) {
        Given g = base;
        change(g);
        ++tried;
        const bool found = key_of(g).same(key_of(base));
        if (found != same) {
            ++failures;
            std::printf("%-52s finds %s asset, and must find %s  FAILED\n", what, found ? "the same" : "another",
                        same ? "the same" : "another");
        }
    }

    void move(Given& g, Vec3 by) {
        for (Triangle& t : g.scene.triangles) {
            for (Vec3& p : t.p) {
                p = p + by;
            }
        }
        for (Region& r : g.scene.regions) {
            r.centre = r.centre + by;
        }
    }

    void materials(const Given& g) {
        const auto of = [&](const char* what, int k, const std::function<void(Material&)>& change) {
            expect(what, g, [&](Given& c) { change(c.scene.materials[static_cast<std::size_t>(k)]); }, false);
        };
        of("albedo", LAMP, [](Material& m) { m.rho.y += Real(0.01); });
        of("emission", LAMP, [](Material& m) { m.emitted.z += Real(0.01); });
        of("mirror or not", MIRROR, [](Material& m) { m.mirror = false; });
        of("the mirror's reflectance", MIRROR, [](Material& m) { m.rho.x += Real(0.01); });
        of("Lambert or the glossy law", MIRROR, [](Material& m) { m.mirror = false, m.gltf = true; });
        of("metallic", GLOSSY, [](Material& m) { m.metallic += Real(0.01); });
        of("roughness", GLOSSY, [](Material& m) { m.roughness += Real(0.01); });
        of("base texture, another", GLOSSY, [](Material& m) { m.base_texture = 1; });
        of("base texture, none", GLOSSY, [](Material& m) { m.base_texture = -1; });
        of("transmission", GLASS, [](Material& m) { m.transmission = 0; });
        of("index of refraction", GLASS, [](Material& m) { m.ior = Real(1.6); });
        of("attenuation", GLASS, [](Material& m) { m.attenuation.z += Real(0.01); });
        of("alpha mode", LEAF, [](Material& m) { m.opacity.mode = AlphaMode::BLEND; });
        of("alpha cutoff", LEAF, [](Material& m) { m.opacity.cutoff = Real(0.6); });
        of("alpha factor", PANE, [](Material& m) { m.opacity.factor = Real(0.8); });
        of("alpha texture", LEAF, [](Material& m) { m.opacity.texture = 3; });
        of("coat factor", GLOSSY, [](Material& m) { m.coat.factor = Real(0.6); });
        of("coat roughness", GLOSSY, [](Material& m) { m.coat.roughness = Real(0.3); });
        of("coat texture", GLOSSY, [](Material& m) { m.coat.factor_texture = 0; });
        of("coat roughness texture", GLOSSY, [](Material& m) { m.coat.roughness_texture = 0; });
        of("normal map", GLOSSY, [](Material& m) { m.normal.texture = 0; });
        of("normal map scale", GLOSSY, [](Material& m) { m.normal.scale = Real(0.9); });
        for (std::size_t k = 0; k < g.scene.textures.size(); ++k) {
            const std::string name = "texture " + std::to_string(k);
            const auto texture = [&](const char* what, const std::function<void(Texture&)>& change) {
                expect((name + ": " + what).c_str(), g, [&](Given& c) { change(c.scene.textures[k]); }, false);
            };
            texture("one texel", [](Texture& t) { t.image.bytes[41] ^= 1; });
            texture("wrap along u", [](Texture& t) { t.wrap_u = Wrap::CLAMP; });
            texture("wrap along v", [](Texture& t) { t.wrap_v = Wrap::MIRROR; });
            texture("filter", [](Texture& t) { t.nearest = true; });
        }
    }

    void surfaces(const Given& g) {
        const auto of = [&](const char* what, const std::function<void(Triangle&)>& change) {
            expect(what, g, [&](Given& c) { change(c.scene.triangles[0]); }, false);
        };
        of("a corner", [](Triangle& t) { t.p[1].y += Real(0.01); });
        of("a corner's texture coordinates", [](Triangle& t) { t.uv[1].x = Real(0.9); });
        of("a corner's normal", [](Triangle& t) { t.normal[1] = normalize(t.normal[1] + Vec3{Real(0.1), 0, 0}); });
        of("a corner's tangent", [](Triangle& t) { t.tangent[1] = normalize(t.tangent[1] + Vec3{Real(0.1), 0, 0}); });
        of("a tangent's hand", [](Triangle& t) { t.tangent_w[1] = -1; });
        of("one side or two", [](Triangle& t) { t.two_sided = false; });
        of("its material", [](Triangle& t) { t.material = MIRROR; });
    }

    void cell(const Given& g) {
        expect("the region's size", g, [](Given& c) { c.scene.regions[0].half.x += Real(0.01); }, false);
        expect("the grid n", g, [](Given& c) { c.n = 3; }, false);
        expect("the direction squares K", g, [](Given& c) { c.K = 3; }, false);
        expect("a cell that touches it", g,
               [](Given& c) { region(c.scene, "beside", {Real(0.3), 1, 0}, {Real(0.7), 2, 1}); }, false);
        const auto builder = [&](const char* what, const std::function<void(FieldBuildCounts&)>& change) {
            expect(what, g, [&](Given& c) { change(c.builder); }, false);
        };
        builder("builder: positions", [](FieldBuildCounts& b) { b.l_p += 1; });
        builder("builder: directions", [](FieldBuildCounts& b) { b.l_d += 1; });
        builder("builder: events", [](FieldBuildCounts& b) { b.max_events += 1; });
        builder("builder: stream", [](FieldBuildCounts& b) { b.stream += 1; });
        builder("builder: shares", [](FieldBuildCounts& b) { b.share = ShareSetting::ALL_RAYS; });
        builder("builder: hand-on", [](FieldBuildCounts& b) { b.hand_on = HandOn::BOUND; });
        expect("the kind of cell", g, [](Given& c) { c.kind.formula = false; }, false);
        const auto formula = [&](const char* what, const std::function<void(FormulaCounts&)>& change) {
            expect(what, g, [&](Given& c) { change(c.kind.lattice); }, false);
        };
        formula("formula: positions", [](FormulaCounts& f) { f.l_p += 1; });
        formula("formula: directions", [](FormulaCounts& f) { f.l_d += 1; });
        formula("formula: numbers of the law", [](FormulaCounts& f) { f.l_u += 1; });
        formula("formula: points of an emitter", [](FormulaCounts& f) { f.emitter_points += 1; });
        formula("formula: order", [](FormulaCounts& f) { f.order = 1; });
        formula("formula: tent", [](FormulaCounts& f) { f.direction_tent = false; });
        formula("formula: deposit", [](FormulaCounts& f) { f.deposit = FormulaCounts::Deposit::HIT; });
        formula("formula: sweeps of the balance", [](FormulaCounts& f) { f.balance_sweeps += 1; });
        formula("formula: certificate", [](FormulaCounts& f) { f.certify = false; });
    }

    void haze(const Given& g) {
        const auto of = [&](const char* what, const std::function<void(Medium&)>& change) {
            expect(what, g, [&](Given& c) { change(c.scene.media[0]); }, false);
        };
        of("haze: extinction", [](Medium& m) { m.extinction += Real(0.01); });
        of("haze: albedo", [](Medium& m) { m.albedo.y += Real(0.01); });
        of("haze: its lobe", [](Medium& m) { m.g += Real(0.01); });
        of("haze: emission", [](Medium& m) { m.emitted.x = Real(0.01); });
        expect("haze or none", g, [](Given& c) { c.scene.media.clear(); }, false);
    }

    void around(const Given& g) {
        const auto of = [&](const char* what, const std::function<void(Material&)>& change) {
            expect(what, g, [&](Given& c) { change(c.scene.materials[GLASS + 1]); }, false);
        };
        of("the glass around it: attenuation", [](Material& m) { m.attenuation.x += Real(0.01); });
        of("the glass around it: index", [](Material& m) { m.ior += Real(0.01); });
        expect("the glass around it or none", g, [](Given& c) { c.scene.triangles.resize(c.scene.triangles.size() - 12); },
               false);
    }

    // A unit cell at `at` with a red sheet at the height `red` and a blue one at `blue`; `against`: the red one is
    // seen from above only and the blue one from below only.
    Given two_sheets(Vec3 at, Real red, Real blue, bool against) {
        Given g;
        Scene& s = g.scene;
        s.name = "two sheets";
        s.camera.width = s.camera.height = 1;
        s.materials.resize(2);
        s.materials[0].rho = {Real(0.8), Real(0.05), Real(0.05)};
        s.materials[1].rho = {Real(0.05), Real(0.05), Real(0.8)};
        const Real h = Real(0.5);
        region(s, "cell", at - Vec3{h, h, h}, at + Vec3{h, h, h});
        const Vec3 x{Real(0.6), 0, 0}, z{0, 0, Real(0.6)};
        sheet(s, at + Vec3{Real(-0.3), red, Real(-0.3)}, z, x, 0);
        sheet(s, at + Vec3{Real(-0.3), blue, Real(-0.3)}, against ? x : z, against ? z : x, 1);
        for (Triangle& t : s.triangles) {
            t.two_sided = !against;
        }
        return g;
    }

    void expect_pair(const char* what, const Given& a, const Given& b, bool same) {
        expect(what, a, [&](Given& c) { c = b; }, same);
    }

    // What lies within the allowance and what does not.
    void near_misses(const Given& g) {
        const Real by = numerics().moved_length * key_of(g).reach;
        const auto corner = [&](const char* what, Real off, bool same) {
            expect(what, g, [&](Given& c) { c.scene.triangles[0].p[1].y += off; }, same);
        };
        corner("a corner, by half of what a move rounds", by / 2, true);
        corner("a corner, by twice of what a move rounds", 2 * by, false);
        const auto side = [&](const char* what, Real off, bool same) {
            expect(what, g, [&](Given& c) { c.scene.regions[0].half.x += off; }, same);
        };
        side("the region's half side, by a fourth of it", by / 4, true);
        side("the region's half side, by twice of it", 2 * by, false);
        const Vec3 here{}, there{3, 0, 0};
        for (const Real gap : {Real(1e-3), Real(3e-4), Real(1e-4)}) {
            expect_pair("a red sheet close over a blue one, and under it", two_sheets(here, gap, 0, false),
                        two_sheets(there, 0, gap, false), false);
            expect_pair("  and the same way round", two_sheets(here, gap, 0, false), two_sheets(there, gap, 0, false),
                        true);
        }
        const Real close = numerics().moved_length / 2;
        expect_pair("two faces against each other, in the other order", two_sheets(here, close, 0, true),
                    two_sheets(here, -close, 0, true), false);
    }

    // A row of cells, each sheet `step` wider than the one before: what asset each is given, and whether its own
    // numbers are those of the cell that made it.
    Given row_of(int count, Real step) {
        Given g;
        Scene& s = g.scene;
        s.name = "row";
        s.camera.width = s.camera.height = 1;
        s.materials.resize(1);
        s.materials[0].rho = {Real(0.8), Real(0.1), Real(0.1)};
        for (int k = 0; k < count; ++k) {
            const Vec3 at{static_cast<Real>(2 * k), 0, 0};
            const Real h = Real(0.5);
            region(s, "cell", at - Vec3{h, h, h}, at + Vec3{h, h, h});
            sheet(s, at + Vec3{Real(-0.4), 0, Real(-0.4)}, {0, 0, Real(0.8)},
                  {Real(0.2) + static_cast<Real>(k) * step, 0, 0}, 0);
        }
        g.builder.max_events = 8;
        return g;
    }
    void a_row(const char* what, int count, Real step) {
        const Given g = row_of(count, step);
        const UnifiedScene u = unified_scene(std::make_shared<const Scene>(g.scene), g.n, g.K, {}, g.kind);
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : u.cells) {
            cells.push_back(&c);
        }
        const Carrier carrier(cells);
        AssetStore store;
        World world(carrier, g.builder, 1, store);
        Real most = 0;
        for (int k = 0; k < count; ++k) {
            const std::vector<Real>&own = cells[static_cast<std::size_t>(k)]->declaration.lengths,
                              &made = world.asset(k).bound.declaration.lengths;
            for (std::size_t i = 0; i < own.size(); ++i) {
                most = std::max(most, std::fabs(own[i] - made[i]));
            }
        }
        const Real allowed = numerics().moved_length * static_cast<Real>(2 * count);
        ++tried;
        const bool good = most <= allowed;
        failures += good ? 0 : 1;
        std::printf("%s: %d cells, %ld assets, a cell's number and its asset's differ by %.2e at most, allowed %.2e%s\n",
                    what, count, world.counts().assets, static_cast<double>(most), static_cast<double>(allowed),
                    good ? "" : "  FAILED");
    }

    // Of alike cells asked for in one loop the lowest number makes the asset, in whatever order they are asked for and
    // on however many threads. In a row where each is alike with its neighbours and not with those farther on, which
    // ones share an asset would change with the order as well.
    void one_maker() {
        constexpr int COUNT = 60;
        const Given g = row_of(COUNT, 40 * numerics().moved_length);
        const UnifiedScene u = unified_scene(std::make_shared<const Scene>(g.scene), g.n, g.K, {}, g.kind);
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : u.cells) {
            cells.push_back(&c);
        }
        const Carrier carrier(cells);
        // Of every cell the numbers its asset was made from; `asks(k)`: the cells task k asks for, one after the other.
        const auto made_from = [&](int tasks, const std::function<std::vector<int>(int)>& asks) {
            AssetStore store;
            World world(carrier, g.builder, 1, store);
            world.in_parallel(static_cast<std::size_t>(tasks), [&](std::size_t k) {
                for (const int c : asks(static_cast<int>(k))) {
                    world.asset(c);
                }
            });
            std::vector<std::vector<Real>> out;
            for (int c = 0; c < COUNT; ++c) {
                out.push_back(world.asset(c).bound.declaration.lengths);
            }
            return out;
        };
        const auto rising = made_from(COUNT, [](int k) { return std::vector<int>{k}; });
        const auto hold = [&](const char* what, const std::vector<std::vector<Real>>& other) {
            ++tried;
            if (other != rising) {
                ++failures;
                std::printf("alike cells, %s: assets of other makers  FAILED\n", what);
            }
        };
        hold("asked from the last to the first", made_from(COUNT, [](int k) { return std::vector<int>{COUNT - 1 - k}; }));
        hold("asked in jumps", made_from(COUNT, [](int k) { return std::vector<int>{(k * 37) % COUNT}; }));
        hold("asked again and again", made_from(5 * COUNT, [](int k) { return std::vector<int>{(k * 7) % COUNT}; }));
        ++tried;
        if (rising[0] != cells[0]->declaration.lengths) {
            ++failures;
            std::printf("alike cells: the lowest number did not make the asset  FAILED\n");
        }
    }

    // A box on a floor, a second box on it that shares a line with the first, and one that shares none.
    Given on_a_floor() {
        Given g;
        g.n = 4;
        g.builder.max_events = 8;
        Scene& s = g.scene;
        s.name = "on a floor";
        s.camera.width = s.camera.height = 1;
        s.materials.resize(1);
        s.materials[0].rho = {Real(0.5), Real(0.5), Real(0.5)};
        region(s, "box", {1, 0, 1}, {2, 1, 2});
        region(s, "floor", {0, -1, 0}, {8, 0, 8});
        region(s, "in a row", {1, 0, 5}, {Real(1.5), 1, 6});
        region(s, "far", {Real(5.3), 0, Real(5.3)}, {Real(6.1), 1, Real(6.1)});
        for (const Region& r : s.regions) {
            sheet(s, r.centre - Vec3{Real(0.2), 0, Real(0.2)}, {0, 0, Real(0.4)}, {Real(0.4), 0, 0}, 0);
        }
        return g;
    }

    // The pieces of every cell of a world on this store.
    std::vector<Real> pieces_of(const Given& g, AssetStore& store) {
        const UnifiedScene u = unified_scene(std::make_shared<const Scene>(g.scene), g.n, g.K, {}, g.kind);
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : u.cells) {
            cells.push_back(&c);
        }
        const Carrier carrier(cells);
        World world(carrier, g.builder, 1, store);
        std::vector<Real> out;
        for (int c = 0; c < static_cast<int>(g.scene.regions.size()); ++c) {
            for (const int t : world.touching(c)) {
                out.push_back(static_cast<Real>(t));
            }
            const CellEntries& e = world.asset(c).entries;
            for (std::size_t p = 0; p < e.pieces.size(); ++p) {
                const World::PieceAcross other = world.piece_across(c, static_cast<int>(p));
                out.insert(out.end(), {static_cast<Real>(e.pieces[p].face), static_cast<Real>(other.cell),
                                       static_cast<Real>(other.piece), e.pieces[p].area});
                for (const Polygon& polygon : e.pieces[p].polygons) {
                    for (const Vec2 v : polygon) {
                        out.insert(out.end(), {v.x, v.y});
                    }
                }
            }
        }
        return out;
    }

    // A cut that is kept is found again only by the same world: after a change the pieces are those of a world that
    // starts from nothing. (The change differs by far more than two cells of one asset may.)
    void kept_cuts() {
        const auto after = [](const char* what, const Change& change) {
            const Given before = on_a_floor();
            Given now = before;
            change(now);
            AssetStore kept, fresh;
            pieces_of(before, kept);
            // (An asset that is found again gives its pieces within what a move rounds: only the cuts stay.)
            kept.state().kept.clear();
            ++tried;
            if (pieces_of(now, kept) != pieces_of(now, fresh)) {
                ++failures;
                std::printf("a cut kept from before was used after: %s  FAILED\n", what);
            }
        };
        const auto moved = [](std::size_t which, Vec3 by) {
            return [which, by](Given& g) {
                g.scene.regions[which].centre = g.scene.regions[which].centre + by;
                for (std::size_t t = 2 * which; t < 2 * which + 2; ++t) {
                    for (Vec3& p : g.scene.triangles[t].p) {
                        p = p + by;
                    }
                }
            };
        };
        after("nothing", [](Given&) {});
        after("the box moved", moved(0, {Real(0.3), 0, 0}));
        after("a box in a row with it moved", moved(2, {Real(0.2), 0, 0}));
        after("a box far from it moved", moved(3, {Real(-0.4), 0, Real(-0.2)}));
        after("a box lifted off the floor", moved(2, {0, Real(0.5), 0}));
        after("a box moved onto it", moved(3, {Real(-4.3), 1, Real(-4.3)}));
        after("a box made larger", [](Given& g) { g.scene.regions[2].half.x += Real(0.1); });
        after("a box more", [](Given& g) {
            region(g.scene, "new", {Real(1.25), 1, Real(1.25)}, {Real(1.75), 2, Real(1.75)});
            sheet(g.scene, {Real(1.4), Real(1.5), Real(1.4)}, {0, 0, Real(0.2)}, {Real(0.2), 0, 0}, 0);
        });
        after("two boxes that change their numbers", [](Given& g) {
            std::swap(g.scene.regions[2], g.scene.regions[3]);
        });
        after("two boxes that change their numbers and keep their order", [](Given& g) {
            region(g.scene, "above", {3, 5, 3}, {4, 6, 4});
            sheet(g.scene, {Real(3.3), Real(5.5), Real(3.3)}, {0, 0, Real(0.4)}, {Real(0.4), 0, 0}, 0);
            std::rotate(g.scene.regions.begin() + 2, g.scene.regions.end() - 1, g.scene.regions.end());
        });
    }

    // A box that moves every frame leaves a cut of its own, the floor's and that of the box in a row with it behind
    // each time. A store that lets go holds those of the frames it was told to keep, and what it let go of is made
    // again to the same bits.
    void let_go() {
        constexpr int FRAMES = 12, KEEP = 3;
        const auto at = [](int k) {
            Given g = on_a_floor();
            const Vec3 by{Real(0.02) * static_cast<Real>(k), 0, 0};
            g.scene.regions[0].centre = g.scene.regions[0].centre + by;
            for (std::size_t t = 0; t < 2; ++t) {
                for (Vec3& p : g.scene.triangles[t].p) {
                    p = p + by;
                }
            }
            return g;
        };
        AssetStore keeps, lets_go;
        std::vector<Real> first;
        for (int k = 0; k < FRAMES; ++k) {
            pieces_of(at(k), keeps);
            const std::vector<Real> pieces = pieces_of(at(k), lets_go);
            first = k == 0 ? pieces : first;
            lets_go.let_go(KEEP);
        }
        const auto size = [](AssetStore& store) {
            std::size_t assets = 0;
            for (const auto& [words, alike] : store.state().kept) {
                assets += alike.size();
            }
            return std::pair<std::size_t, std::size_t>{store.state().cuts.size(), assets};
        };
        const auto [all_cuts, all_assets] = size(keeps);
        const auto [cuts, assets] = size(lets_go);
        std::printf("%d frames of a moving box: a store that keeps all holds %zu cuts and %zu assets, one that keeps "
                    "%d frames %zu and %zu\n",
                    FRAMES, all_cuts, all_assets, KEEP, cuts, assets);
        tried += 2;
        const std::size_t cells = on_a_floor().scene.regions.size();
        if (cuts > KEEP * cells || assets > KEEP * cells || !(all_cuts > cuts)) {
            ++failures;
            std::printf("a store that lets go holds more than the frames it keeps  FAILED\n");
        }
        if (pieces_of(at(0), lets_go) != first) {
            ++failures;
            std::printf("what was let go is not made again to the same bits  FAILED\n");
        }
    }

    void unchanged(const Given& g) {
        expect("nothing", g, [](Given&) {}, true);
        expect("moved", g, [](Given& c) { move(c, {Real(0.37), Real(-1.13), Real(2.71)}); }, true);
        expect("moved far off", g, [](Given& c) { move(c, {Real(200.37), Real(-1.13), Real(-90.71)}); }, true);
        expect("the cell apart: its surface", g, [](Given& c) { c.scene.triangles[APART].p[1].y += Real(0.1); }, true);
        expect("the camera", g, [](Given& c) { c.scene.camera.eye.x += 1; }, true);
        expect("a lamp far off", g, [](Given& c) { c.scene.points.push_back({}); }, true);
        expect("a material nothing here has", g, [](Given& c) { c.scene.materials.push_back({}); }, true);
    }

    // Two teams at once, each on a view of one world, that ask for alike cells: what either finds is the same however far
    // the other is, and when they meet a cell keeps the asset it had.
    void two_views() {
        constexpr int COUNT = 60, BEFORE = 6;
        const Given g = row_of(COUNT, 40 * numerics().moved_length);
        const UnifiedScene u = unified_scene(std::make_shared<const Scene>(g.scene), g.n, g.K, {}, g.kind);
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : u.cells) {
            cells.push_back(&c);
        }
        const Carrier carrier(cells);
        enum Order { WORLD_FIRST, VIEW_FIRST, AT_ONCE };
        struct Found {
            std::vector<std::vector<Real>> world, view, both;
            bool operator==(const Found&) const = default;
        };
        const auto hold = [&](const char* what, bool good) {
            ++tried;
            if (!good) {
                ++failures;
                std::printf("two views, %s  FAILED\n", what);
            }
        };
        const auto run = [&](Order order) {
            AssetStore store;
            World world(carrier, g.builder, 1, store);
            for (int c = 0; c < BEFORE; ++c) {
                world.asset(c);
            }
            const std::unique_ptr<World> view = world.beside();
            hold("what was there before is one asset for both", &view->asset(BEFORE - 1) == &world.asset(BEFORE - 1));
            // The world from the last down to the middle, the view all but every third.
            const auto in_world = [&] {
                world.in_parallel(COUNT / 2, [&](std::size_t k) { world.asset(COUNT - 1 - static_cast<int>(k)); });
            };
            const auto in_view = [&] {
                view->in_parallel(COUNT, [&](std::size_t k) {
                    if (k % 3 != 0) {
                        view->asset(static_cast<int>(k));
                    }
                });
            };
            if (order == AT_ONCE) {
                std::thread other(in_view);
                in_world();
                other.join();
            } else {
                order == WORLD_FIRST ? in_world() : in_view();
                order == WORLD_FIRST ? in_view() : in_world();
            }
            Found found;
            std::vector<const Asset*> had(COUNT), brought(COUNT);
            for (int c = 0; c < COUNT; ++c) {
                const auto k = static_cast<std::size_t>(c);
                if (c < BEFORE || c >= COUNT / 2) {
                    had[k] = &world.asset(c);
                    found.world.push_back(had[k]->bound.declaration.lengths);
                }
                if (c % 3 != 0) {
                    brought[k] = &view->asset(c);
                    found.view.push_back(brought[k]->bound.declaration.lengths);
                }
            }
            world.take(*view);
            bool kept = true;
            for (int c = 0; c < COUNT; ++c) {
                const auto k = static_cast<std::size_t>(c);
                const Asset* now = &world.asset(c);
                kept = kept && now == (had[k] ? had[k] : brought[k] ? brought[k] : now);
                found.both.push_back(now->bound.declaration.lengths);
            }
            hold("a cell keeps the asset it had, the world's before the view's", kept);
            return found;
        };
        const Found one = run(WORLD_FIRST);
        hold("the view first", run(VIEW_FIRST) == one);
        for (int k = 0; k < 20; ++k) {
            hold("both at once", run(AT_ONCE) == one);
        }
    }

}  // namespace

int main() {
    const Given one = everything(), hazy = with_haze(), buried = inside_glass();
    materials(one);
    surfaces(one);
    cell(one);
    haze(hazy);
    around(buried);
    near_misses(one);
    kept_cuts();
    let_go();
    a_row("each sheet 3e-4 wider than the last", 200, Real(3e-4));
    a_row("each sheet wider by less than what a move rounds", 60, 40 * numerics().moved_length);
    one_maker();
    two_views();
    for (const Given* g : {&one, &hazy, &buried}) {
        unchanged(*g);
    }
    std::printf("%d changes tried, %d failed\n", tried, failures);
    return failures == 0 ? 0 : 1;
}
