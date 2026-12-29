// Check: a square lamp by way of an ideal mirroring ball on a square wall (docs/read_halves.md 3c). The ball has radius 1
// and stands at the origin, lamp and wall have side 1, face down and stand at (-1, 0, 3) and (1, 0, 3), the lamp's
// radiance is 1. The irradiance that comes by one mirroring is .003744279 in the wall's middle and .003678878 in its
// mean, by a quadrature along the edge of the lamp's image that takes nothing from this code. Held against it: the beams
// of the lamp's points, asked for at places of the wall, and all the light that lands there; that little of it has no
// width of its own; and that one point's beams lie over every place once, with no gap and no overlap. By
// one flat mirror and by two the light in the middle of a board or a floor is that of the lamp unfolded in them, however
// the scene is turned and wherever it stands, for a lamp of one side and of two; where the events have the lamp's image
// in one flat mirror themselves (read/front/way.hpp), none is laid. And the ball and the plate of rough metal, whose lobe
// sends the light on: the irradiance at places of the wall and of the board against the metal's law summed over the ball
// or the plate and the lamp. The same plate under a source without extent in the lamp's place, a point, a spot and a sun: its light by
// the lobe against the same law, with what the source gives a connection; and where the lobe is a line or none by where one looks
// from, against that part of it which a line from the board connects; the same for the lamp with its area, before the plate and
// aside of it, where lamp and board do not agree which part of the lobe is a line. And two such plates over a floor under a point: its
// light by the one lobe and then the other, all that lands on the floor and at places of it, against the law over both plates. The cells are bound to their entries: only then do
// they part a lobe by its width. Arguments: none.
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <utility>
#include <vector>

#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/backend/carry/turned/turned_beams.hpp"
#include "bolt/backend/carry/turned/turned_light.hpp"
#include "bolt/backend/lamp/turning_sheets.hpp"
#include "bolt/core/frame.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/material/gltf.hpp"
#include "bolt/scene/scenes.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real MIDDLE = 0.003744279, MEAN = 0.003678878, MIRRORS = 0.99;
    constexpr int EVENTS = 8, STEPS = 32, STREAM = 11, ACROSS = 96, ROUND = 192, PLACES = 64, LEVELS = 3;
    // How many ways the scene of a flat mirror is turned and moved.
    constexpr std::uint64_t PLACED = 24;
    enum Materials { LAMP, WALL, BALL };
    // The cells of the carrier.
    int lamp_cell = -1, wall_cell = -1, ball_cell = -1;
    int failures = 0;

    void hold(const char* what, Real value, Real expected, Real allowed) {
        const bool good = std::abs(value - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("  %-62s %.6g, expected %.6g (allowed %.2g)%s\n", what, double(value), double(expected),
                    double(allowed), good ? "" : "  FAILED");
    }

    void triangle(Scene* s, std::array<Vec3, 3> p, int material, std::array<Vec3, 3> n = {}, int mesh = -1) {
        Triangle t;
        t.p = p;
        t.normal = n;
        t.material = material;
        t.mesh = mesh;
        s->triangles.push_back(t);
    }

    Scene scene_of() {
        Scene s;
        s.name = "a lamp, a mirroring ball and a wall";
        s.materials.resize(3);
        s.materials[LAMP].emitted = {1, 1, 1};
        s.materials[WALL].rho = {Real(0.5), Real(0.5), Real(0.5)};
        s.materials[BALL].rho = {MIRRORS, MIRRORS, MIRRORS};
        s.materials[BALL].mirror = true;
        const auto box = [&](const char* name, Vec3 lo, Vec3 hi) {
            s.regions.push_back({name, 0.5 * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, 0.5 * (hi - lo)});
        };
        const Real half = 0.5, thick = Real(0.02);
        for (const int k : {LAMP, WALL}) {
            const Real x = k == LAMP ? -1 : 1;
            const Vec3 a{x - half, -half, 3}, b{x - half, half, 3}, c{x + half, half, 3}, d{x + half, -half, 3};
            triangle(&s, {a, b, c}, k);
            triangle(&s, {a, c, d}, k);
            box(k == LAMP ? "lamp" : "wall", {x - half - thick, -half - thick, 3 - thick},
                {x + half + thick, half + thick, 3 + thick});
        }
        const auto at = [](int i, int j) {
            const Real t = PI * i / ACROSS, f = 2 * PI * (j % ROUND) / ROUND;
            const Real side = i == 0 || i == ACROSS ? Real(0) : std::sin(t);
            return Vec3{side * std::cos(f), side * std::sin(f), std::cos(t)};
        };
        for (int i = 0; i < ACROSS; ++i) {
            for (int j = 0; j < ROUND; ++j) {
                const Vec3 a = at(i, j), b = at(i + 1, j), c = at(i + 1, j + 1), d = at(i, j + 1);
                if (i + 1 < ACROSS) {
                    triangle(&s, {a, b, c}, BALL, {a, b, c}, 0);
                }
                if (i > 0) {
                    triangle(&s, {a, c, d}, BALL, {a, c, d}, 0);
                }
            }
        }
        const Real r = 1 + thick;
        box("ball", {-r, -r, -r}, {r, r, r});
        s.camera = look_at({0, -5, 0}, {0, 0, 2}, 40, 8, 8);
        return s;
    }

    // The cells hold no entries and no unknowns: nothing is solved.
    AssembledScene unsolved(const Carrier& carrier) {
        AssembledScene out;
        out.cell_entries.resize(static_cast<std::size_t>(carrier.count()));
        out.numbering.private_first.resize(static_cast<std::size_t>(carrier.count()));
        return out;
    }

    void divide(std::vector<UnfoundSheet>* sheets) {
        for (UnfoundSheet& sheet : *sheets) {
            sheet.levels = LEVELS;
        }
    }

    void lamp(const Carrier& carrier, int points, int side) {
        std::vector<UnfoundSheet> sheets;
        for (std::size_t piece = 0; piece < carrier.cell(lamp_cell).source.emitter_groups.size(); ++piece) {
            add_lamp_sheets(carrier, lamp_cell, piece, ball_cell, points, side, STREAM, &sheets);
        }
        divide(&sheets);
        TurnedWork work;
        TurnedLight light = turned_light(carrier, unsolved(carrier), sheets, {0, EVENTS, STEPS}, &work);
        const Real landed = light.in_rest.y + light.in_beams.y, rest = light.in_rest.y / landed;
        Real whole = 0;
        const TurnedBeams beams(carrier.count(), std::move(light.beams));
        const auto on_wall = [&](Real x, Real y) {
            std::vector<TurnedBeams::Light> over;
            beams.at(wall_cell, {x, y, 3}, {0, 0, -1}, true, &over);
            Real sum = 0;
            for (const TurnedBeams::Light& l : over) {
                sum += l.irradiance.y * -l.toward.z;
            }
            return sum / MIRRORS;
        };
        for (int k = 0; k < PLACES * PLACES; ++k) {
            whole += on_wall(Real(0.5) + (k % PLACES + Real(0.5)) / PLACES, (k / PLACES + Real(0.5)) / PLACES - Real(0.5));
        }
        std::printf(" %d x %d points a triangle of the lamp, %d tiles along the ball: %lld lines, %lld beams, %lld alone\n",
                    points, points, side, work.lines, work.beams, work.singles);
        hold("irradiance in the middle", on_wall(1, 0), MIDDLE, Real(0.02) * MIDDLE);
        hold("the light that lands on the wall", landed / MIRRORS, MEAN, Real(0.02) * MEAN);
        hold("the share of it of a line alone, at the wall's edge", rest, 0, Real(0.05));
        // (At the edge some of it is laid beside the wall.)
        hold("all of it by the irradiance at places of the wall", whole / (PLACES * PLACES), landed / MIRRORS, Real(0.02) * MEAN);
    }

    // Of one point of the lamp.
    void cover(const Carrier& carrier) {
        std::vector<UnfoundSheet> sheets;
        add_lamp_sheets(carrier, lamp_cell, 0, ball_cell, 1, 60, STREAM, &sheets);
        for (UnfoundSheet& sheet : sheets) {
            sheet.part = {};
        }
        divide(&sheets);
        TurnedLight light = turned_light(carrier, unsolved(carrier), sheets, {0, EVENTS, STEPS});
        const TurnedBeams beams(carrier.count(), std::move(light.beams));
        int gaps = 0, twice = 0;
        // (Within the wall: at its edge a tile lands on it in part.)
        for (int k = 0; k < PLACES * PLACES; ++k) {
            const Real within = Real(0.8);
            std::vector<TurnedBeams::Light> over;
            beams.at(wall_cell,
                     {1 + within * ((k % PLACES + Real(0.5)) / PLACES - Real(0.5)),
                      within * ((k / PLACES + Real(0.5)) / PLACES - Real(0.5)), 3},
                     {0, 0, -1}, true, &over);
            gaps += over.empty() ? 1 : 0;
            twice += over.size() > 1 ? 1 : 0;
        }
        std::printf(" one point of the lamp, %d places of the wall\n", PLACES * PLACES);
        hold("places under no beam", gaps, 0, 0);
        // (A place on the wall between two beams, to rounding.)
        hold("places under more than one", twice, 0, PLACES / 16);
    }
    // The lamp over a flat mirror, over which hangs a second mirror or a matt board, over a floor.
    Scene scene_of_flats(bool second) {
        Scene s;
        s.name = "a lamp and flat mirrors";
        s.materials.resize(3);
        s.materials[LAMP].emitted = {1, 1, 1};
        s.materials[WALL].rho = {Real(0.5), Real(0.5), Real(0.5)};
        s.materials[BALL].rho = {MIRRORS, MIRRORS, MIRRORS};
        s.materials[BALL].mirror = true;
        const Real half = 0.5, thick = Real(0.02);
        const auto square = [&](const char* name, Real x, Real z, bool down, int material) {
            const Vec3 a{x - half, -half, z}, b{x - half, half, z}, c{x + half, half, z}, d{x + half, -half, z};
            triangle(&s, down ? std::array<Vec3, 3>{a, b, c} : std::array<Vec3, 3>{a, c, b}, material);
            triangle(&s, down ? std::array<Vec3, 3>{a, c, d} : std::array<Vec3, 3>{a, d, c}, material);
            s.regions.push_back({name, {x, 0, z}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                                 {half + thick, half + thick, thick}});
        };
        square("lamp", Real(-1.1), 3, true, LAMP);
        square("lower mirror", 0, 0, false, BALL);
        square("upper board", Real(1.1), 3, true, second ? BALL : WALL);
        square("floor", Real(2.2), 0, false, WALL);
        s.camera = look_at({0, -5, 0}, {0, 0, 2}, 40, 8, 8);
        return s;
    }

    // The unified cells of a scene.
    struct World {
        UnifiedScene unified;
        std::unique_ptr<const Carrier> carrier;
        explicit World(Scene s) : unified(unified_scene(std::make_shared<const Scene>(std::move(s)), 8, 4, {}, by_formula())) {
            std::vector<const UnifiedCell*> cells;
            for (const UnifiedCell& cell : unified.cells) {
                cells.push_back(&cell);
            }
            carrier = std::make_unique<const Carrier>(cells);
            const AssembledScene bound = assemble(unified.cells, 8, 8, 1);
            for (std::size_t c = 0; c < unified.cells.size(); ++c) {
                if (unified.cells[c].callbacks.express) {
                    unified.cells[c].callbacks.express(bound.cell_entries[c]);
                }
            }
        }
        static KindChoice by_formula() {
            KindChoice kind;
            kind.formula = true;
            return kind;
        }
        // The lamp's sheets over all that may turn its light, as finely divided as may be.
        void lamp_sheets(int lamp, std::vector<UnfoundSheet>* sheets) const {
            for (std::size_t piece = 0; piece < carrier->cell(lamp).source.emitter_groups.size(); ++piece) {
                for (const int turning : turning_cells(*carrier)) {
                    add_lamp_sheets(*carrier, lamp, piece, turning, 4, 20, STREAM, sheets);
                }
            }
            divide(sheets);
        }
    };

    // Turned about two axes and moved: as such a scene stands, its points and its lines are rounded in every coordinate.
    struct Placed {
        Real a = 0, b = 0;
        Vec3 by{};
        Vec3 turned(Vec3 v) const {
            const Vec3 w{std::cos(a) * v.x - std::sin(a) * v.y, std::sin(a) * v.x + std::cos(a) * v.y, v.z};
            return {w.x, std::cos(b) * w.y - std::sin(b) * w.z, std::sin(b) * w.y + std::cos(b) * w.z};
        }
        Vec3 at(Vec3 p) const { return turned(p) + by; }
    };

    // `images`: a lamp in one flat mirror is the events' own (ReadOptions::mirror_images).
    // The irradiance in the middle of what the light comes to by one mirror or two, of a mirror's reflectance 1, and what
    // it is by the lamp unfolded.
    std::pair<Real, Real> by_flats(bool second, bool two_sided, const Placed& placed) {
        Scene s = scene_of_flats(second);
        for (Triangle& t : s.triangles) {
            for (Vec3& p : t.p) {
                p = placed.at(p);
            }
            t.two_sided = two_sided && t.material == LAMP;
        }
        for (Region& region : s.regions) {
            region.centre = placed.at(region.centre);
            for (Vec3& axis : region.axis) {
                axis = placed.turned(axis);
            }
        }
        World world(s);
        const int lamp_at = world.carrier->inside(placed.at({Real(-1.1), 0, 3}));
        // The floor under two mirrors, or the board over one.
        const Vec3 middle = second ? Vec3{Real(2.2), 0, 0} : Vec3{Real(1.1), 0, 3}, up{0, 0, second ? Real(1) : Real(-1)};
        std::vector<UnfoundSheet> sheets;
        world.lamp_sheets(lamp_at, &sheets);
        TurnedLight light = turned_light(*world.carrier, unsolved(*world.carrier), sheets, {0, EVENTS, STEPS, false});
        // Unfolded, the lamp is 9 over the floor and 3.3 beside its middle, and 6 below the board and 2.2 beside.
        const Real apart = second ? 9 : 6, beside = second ? Real(3.3) : Real(2.2);
        constexpr int PARTS = 64;
        Real expected = 0;
        for (int k = 0; k < PARTS * PARTS; ++k) {
            const Real x = beside + (k % PARTS + Real(0.5)) / PARTS - Real(0.5), y = (k / PARTS + Real(0.5)) / PARTS - Real(0.5);
            const Real square = x * x + y * y + apart * apart;
            expected += apart * apart / (square * square) / (PARTS * PARTS);
        }
        const TurnedBeams beams(world.carrier->count(), std::move(light.beams));
        std::vector<TurnedBeams::Light> over;
        beams.at(world.carrier->inside(placed.at(middle)), placed.at(middle), placed.turned(up), true, &over);
        Real sum = 0;
        for (const TurnedBeams::Light& l : over) {
            sum += l.irradiance.y * dot(l.toward, placed.turned(up)) / (second ? MIRRORS * MIRRORS : MIRRORS);
        }
        return {sum, expected};
    }

    // A lamp in one flat mirror left to the events (ReadOptions::mirror_images): none of it is laid.
    void image() {
        World world(scene_of_flats(false));
        std::vector<UnfoundSheet> sheets;
        world.lamp_sheets(world.carrier->inside({Real(-1.1), 0, 3}), &sheets);
        const TurnedLight light =
            turned_light(*world.carrier, unsolved(*world.carrier), sheets, {0, EVENTS, STEPS, true});
        hold("one flat mirror, the lamp's image the events' own: laid", light.in_beams.y + light.in_rest.y, 0, 0);
    }

    void flats() {
        std::printf(" a lamp, flat mirrors and a matt board or floor: the irradiance in its middle\n");
        for (const bool second : {false, true}) {
            const auto [sum, expected] = by_flats(second, false, {});
            hold(second ? "two flat mirrors" : "one flat mirror", sum, expected, Real(0.01) * expected);
        }
        // Where a line starts on the wrong side of the lamp's own surface by rounding, it is not to meet it.
        for (const bool two_sided : {false, true}) {
            Real worst = 0;
            for (std::uint64_t k = 0; k < PLACED; ++k) {
                const auto drawn = [&](std::uint64_t j) { return keyed_uniform(STREAM, k, j, 1) - Real(0.5); };
                const auto [sum, expected] =
                    by_flats(false, two_sided, {2 * PI * drawn(0), 2 * PI * drawn(1), {30 * drawn(2), 30 * drawn(3), 30 * drawn(4)}});
                worst = std::max(worst, std::abs(sum / expected - 1));
            }
            hold(two_sided ? "turned and moved, a lamp of two sides: the worst" : "turned and moved: the worst", worst, 0, Real(0.01));
        }
    }
    // The lamp, a flat plate of rough metal in the lower mirror's place and a matt board: at places of the board the light
    // of one lobe, and what it is by the metal's law over the plate and the lamp.
    void plate(Real roughness, int points) {
        Scene s = scene_of_flats(false);
        Material& metal = s.materials[BALL];
        metal.mirror = false;
        metal.gltf = true;
        metal.metallic = 1;
        metal.roughness = roughness;
        const World world(s);
        const int lamp_at = world.carrier->inside({Real(-1.1), 0, 3}), plate_at = world.carrier->inside({0, 0, 0}),
                  board_at = world.carrier->inside({Real(1.1), 0, 3});
        std::vector<UnfoundSheet> sheets;
        for (std::size_t piece = 0; piece < world.carrier->cell(lamp_at).source.emitter_groups.size(); ++piece) {
            add_lamp_sheets(*world.carrier, lamp_at, piece, plate_at, points, 8, STREAM, &sheets);
        }
        divide(&sheets);
        take_lobes(&sheets, 0, STREAM);
        TurnedLight light = turned_light(*world.carrier, unsolved(*world.carrier), sheets, {0, EVENTS, STEPS, false});
        const TurnedBeams beams(world.carrier->count(), std::move(light.beams));
        std::printf(" the plate, roughness %.2f: %zu sheets\n", double(roughness), sheets.size());
        constexpr int OVER = 48, LAMP_PARTS = 24, ALONG = 6;
        const Frame up{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        Real sum = 0, all = 0, apart = 0;
        for (int place = 0; place < ALONG * ALONG; ++place) {
            const Vec3 x{Real(1.1) + Real(0.9) * ((place % ALONG + Real(0.5)) / ALONG - Real(0.5)),
                         Real(0.9) * ((place / ALONG + Real(0.5)) / ALONG - Real(0.5)), 3};
            Real expected = 0;
#pragma omp parallel for reduction(+ : expected)
            for (int k = 0; k < OVER * OVER; ++k) {
                const Vec3 y{(k % OVER + Real(0.5)) / OVER - Real(0.5), (k / OVER + Real(0.5)) / OVER - Real(0.5), 0};
                const Vec3 to = x - y;
                const Real far = dot(to, to);
                for (int l = 0; l < LAMP_PARTS * LAMP_PARTS; ++l) {
                    const Vec3 from = Vec3{(l % LAMP_PARTS + Real(0.5)) / LAMP_PARTS - Real(0.5) - Real(1.1),
                                           (l / LAMP_PARTS + Real(0.5)) / LAMP_PARTS - Real(0.5), 3} - y;
                    const Real near = dot(from, from);
                    const Colour f = rough_response(metal, up, normalize(to), normalize(from)).f;
                    // (Lamp, plate and board are parallel: each cosine comes twice.)
                    expected += f.y * (from.z * from.z / near) / near * (to.z * to.z / far) / far;
                }
            }
            expected /= Real(OVER * OVER) * (LAMP_PARTS * LAMP_PARTS);
            std::vector<TurnedBeams::Light> over;
            beams.at(board_at, x, {0, 0, -1}, true, &over);
            Real got = 0;
            for (const TurnedBeams::Light& l : over) {
                got += l.irradiance.y * -l.toward.z;
            }
            sum += got;
            all += expected;
            apart += std::abs(got - expected);
        }
        hold("the board's mean irradiance", sum / (ALONG * ALONG), all / (ALONG * ALONG), Real(0.02) * all / (ALONG * ALONG));
        hold("how far from it a place is, by their mean", apart / all, 0, Real(0.1));
    }
    // The plate under a source without extent, and the matt board: the light of one lobe on the board, and what it is by the
    // metal's law over the plate and what the source says it sends to a place of it (Source::toward).
    // `connected`: only what the plate's cell gives a line from there as lines (RayPart::line_kernel).
    void bare(const char* name, const Scene& lights, Real roughness, int copies, bool connected) {
        Scene s = scene_of_flats(false);
        std::erase_if(s.triangles, [](const Triangle& t) { return t.material == LAMP; });
        std::erase_if(s.regions, [](const Region& region) { return region.name == "lamp"; });
        s.points = lights.points;
        s.spots = lights.spots;
        s.directionals = lights.directionals;
        Material& metal = s.materials[BALL];
        metal.mirror = false;
        metal.gltf = true;
        metal.metallic = 1;
        metal.roughness = roughness;
        const World world(s);
        const Carrier& carrier = *world.carrier;
        const int plate_at = carrier.inside({0, 0, 0}), board_at = carrier.inside({Real(1.1), 0, 3});
        std::vector<UnfoundSheet> sheets;
        int source = -1;
        for (int c = 0; c < carrier.count(); ++c) {
            for (const std::size_t pencil : pencils_without_extent(carrier.cell(c))) {
                source = c;
                add_bare_sheets(carrier, c, pencil, plate_at, copies, 8, STREAM, &sheets);
            }
        }
        divide(&sheets);
        take_lobes(&sheets, 0, STREAM);
        TurnedLight light = turned_light(carrier, unsolved(carrier), sheets, {0, EVENTS, STEPS, false});
        const TurnedBeams beams(carrier.count(), std::move(light.beams));
        std::printf(" the plate under %s, roughness %.2f%s: %zu sheets\n", name, double(roughness),
                    connected ? ", what the lines of the board connect" : "", sheets.size());
        constexpr int OVER = 256, ALONG = 6;
        const UnifiedCell& from_cell = carrier.cell(source);
        const Frame up{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        // By unit irradiance across the light from `from`: the radiance from y to x.
        const UnifiedCell& plate = carrier.cell(plate_at);
        const auto seen = [&](Vec3 x, Vec3 y, Vec3 from) {
            const Vec3 to = normalize(x - y);
            if (!connected) {
                return rough_response(metal, up, to, from).f.y * from.z;
            }
            CarrierHit hit;
            if (!carrier.first_region(Real(0.5) * (x + y), Real(-1) * to, -1, 1, &hit) || hit.cell != plate_at) {
                return Real(0);
            }
            Line line;
            line.face = hit.face;
            line.st = hit.st;
            line.direction = plate.placement.to_local_direction(Real(-1) * to);
            struct Nothing : Receiver {
                void add(const Unknown&, Colour) override {}
            } nothing;
            const Answer a = plate.rays.answer(line, nothing);
            Real sum = 0;
            for (int slot = 0; a.kind == Answer::Kind::EVENT && slot < a.lines; ++slot) {
                const auto of = plate.rays.line_kernel(a.handle, slot, Toward{false, plate.placement.to_local_direction(from)});
                sum += of ? of->value.y : Real(0);
            }
            return sum;
        };
        Real sum = 0, all = 0, apart = 0;
        for (int place = 0; place < ALONG * ALONG; ++place) {
            const Vec3 x{Real(1.1) + Real(0.9) * ((place % ALONG + Real(0.5)) / ALONG - Real(0.5)),
                         Real(0.9) * ((place / ALONG + Real(0.5)) / ALONG - Real(0.5)), 3};
            Real expected = 0;
#pragma omp parallel for reduction(+ : expected)
            for (int k = 0; k < OVER * OVER; ++k) {
                const Vec3 y{(k % OVER + Real(0.5)) / OVER - Real(0.5), (k / OVER + Real(0.5)) / OVER - Real(0.5), 0};
                const SourceToward t = from_cell.source.toward(from_cell.placement.to_local(y), {Real(0.5), Real(0.5)});
                if (!(t.density > 0)) {
                    continue;
                }
                const Vec3 from = normalize(from_cell.placement.to_world(t.point) - y), to = x - y;
                const Real far = dot(to, to);
                expected += seen(x, y, from) * (t.radiance.y / t.density) * (to.z * to.z / far) / far;
            }
            expected /= Real(OVER * OVER);
            std::vector<TurnedBeams::Light> over;
            beams.at(board_at, x, {0, 0, -1}, true, &over);
            Real got = 0;
            for (const TurnedBeams::Light& l : over) {
                got += l.irradiance.y * -l.toward.z;
            }
            sum += got;
            all += expected;
            apart += std::abs(got - expected);
        }
        hold("the board's mean irradiance", sum / (ALONG * ALONG), all / (ALONG * ALONG), Real(0.02) * all / (ALONG * ALONG));
        hold("how far from it a place is, by their mean", apart / all, 0, Real(0.1));
    }
    // The plate under the lamp, moved `aside`: the light laid on the board against what the lines of the board connect
    // through the lobe, both over the whole lobe's light by the law.
    void lamp_aside(Real roughness, Real aside) {
        Scene s = scene_of_flats(false);
        for (Triangle& t : s.triangles) {
            for (Vec3& p : t.p) {
                p.x -= t.material == LAMP ? aside : Real(0);
            }
        }
        for (Region& region : s.regions) {
            region.centre.x -= region.name == "lamp" ? aside : Real(0);
        }
        Material& metal = s.materials[BALL];
        metal.mirror = false;
        metal.gltf = true;
        metal.metallic = 1;
        metal.roughness = roughness;
        const World world(s);
        const Carrier& carrier = *world.carrier;
        const Vec3 middle{Real(-1.1) - aside, 0, 3};
        const int lamp_at = carrier.inside(middle), plate_at = carrier.inside({0, 0, 0}),
                  board_at = carrier.inside({Real(1.1), 0, 3});
        std::vector<UnfoundSheet> sheets;
        for (std::size_t piece = 0; piece < carrier.cell(lamp_at).source.emitter_groups.size(); ++piece) {
            add_lamp_sheets(carrier, lamp_at, piece, plate_at, 24, 8, STREAM, &sheets);
        }
        divide(&sheets);
        take_lobes(&sheets, 0, STREAM);
        TurnedLight light = turned_light(carrier, unsolved(carrier), sheets, {0, EVENTS, STEPS, false});
        const TurnedBeams beams(carrier.count(), std::move(light.beams));
        constexpr int OVER = 32, LAMP_PARTS = 6, ALONG = 4;
        const Frame up{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        const UnifiedCell& plate = carrier.cell(plate_at);
        struct Nothing : Receiver {
            void add(const Unknown&, Colour) override {}
        };
        Real laid = 0, whole = 0, lines = 0;
        for (int place = 0; place < ALONG * ALONG; ++place) {
            const Vec3 x{Real(1.1) + Real(0.9) * ((place % ALONG + Real(0.5)) / ALONG - Real(0.5)),
                         Real(0.9) * ((place / ALONG + Real(0.5)) / ALONG - Real(0.5)), 3};
            Real by_law = 0, by_lines = 0;
#pragma omp parallel for reduction(+ : by_law, by_lines)
            for (int k = 0; k < OVER * OVER; ++k) {
                const Vec3 y{(k % OVER + Real(0.5)) / OVER - Real(0.5), (k / OVER + Real(0.5)) / OVER - Real(0.5), 0};
                const Vec3 to = normalize(x - y);
                const Real leaves = to.z * to.z / dot(x - y, x - y);
                CarrierHit hit;
                Answer a;
                Nothing nothing;
                if (carrier.first_region(Real(0.5) * (x + y), Real(-1) * to, -1, 1, &hit) && hit.cell == plate_at) {
                    Line line;
                    line.face = hit.face;
                    line.st = hit.st;
                    line.direction = plate.placement.to_local_direction(Real(-1) * to);
                    a = plate.rays.answer(line, nothing);
                }
                for (int l = 0; l < LAMP_PARTS * LAMP_PARTS; ++l) {
                    const Vec3 from = middle +
                                      Vec3{(l % LAMP_PARTS + Real(0.5)) / LAMP_PARTS - Real(0.5),
                                           (l / LAMP_PARTS + Real(0.5)) / LAMP_PARTS - Real(0.5), 0} - y;
                    const Vec3 d = normalize(from);
                    // (Lamp, plate and board are parallel.)
                    const Real irradiance = d.z / dot(from, from);
                    by_law += rough_response(metal, up, to, d).f.y * d.z * irradiance * leaves;
                    for (int slot = 0; a.kind == Answer::Kind::EVENT && slot < a.lines; ++slot) {
                        const auto of = plate.rays.line_kernel(a.handle, slot, Toward{false, plate.placement.to_local_direction(d)});
                        by_lines += of ? of->value.y * irradiance * leaves : Real(0);
                    }
                }
            }
            std::vector<TurnedBeams::Light> over;
            beams.at(board_at, x, {0, 0, -1}, true, &over);
            for (const TurnedBeams::Light& l : over) {
                laid += l.irradiance.y * -l.toward.z;
            }
            whole += by_law / (Real(OVER * OVER) * (LAMP_PARTS * LAMP_PARTS));
            lines += by_lines / (Real(OVER * OVER) * (LAMP_PARTS * LAMP_PARTS));
        }
        std::printf(" the plate, roughness %.2f, the lamp %.0f aside: %zu sheets\n", double(roughness), double(aside), sheets.size());
        hold("laid, over the whole lobe's light, as the board's lines have it", laid / whole, lines / whole, Real(0.03));
    }
    // A point, the two plates of rough metal and the floor: the light of the two lobes, one after the other, at places of the
    // floor, and what it is by the metal's law over both plates. And of what the beams bring there none may answer to a narrow
    // lobe: that the light goes on by one is known of each.
    // `connected`: only what each plate gives a line from the next event as lines (RayPart::line_kernel).
    void chain(Real roughness, int copies, bool connected) {
        Scene s = scene_of_flats(true);
        std::erase_if(s.triangles, [](const Triangle& t) { return t.material == LAMP; });
        std::erase_if(s.regions, [](const Region& region) { return region.name == "lamp"; });
        const Vec3 at{Real(-1.1), 0, 3};
        s.points.push_back({at, {10, 10, 10}});
        Material& metal = s.materials[BALL];
        metal.mirror = false;
        metal.gltf = true;
        metal.metallic = 1;
        metal.roughness = roughness;
        const World world(s);
        const Carrier& carrier = *world.carrier;
        const int plate_at = carrier.inside({0, 0, 0}), upper_at = carrier.inside({Real(1.1), 0, 3}),
                  floor_at = carrier.inside({Real(2.2), 0, 0});
        // (Of divided tiles few lines go on: the mean of so many draws.)
        constexpr std::uint64_t DRAWS = 8;
        std::array<Real, DRAWS> landed{};
        std::vector<TurnedBeams> beams;
        for (std::uint64_t draw = 0; draw < DRAWS; ++draw) {
            std::vector<UnfoundSheet> sheets;
            for (int c = 0; c < carrier.count(); ++c) {
                for (const std::size_t pencil : pencils_without_extent(carrier.cell(c))) {
                    add_bare_sheets(carrier, c, pencil, plate_at, copies, 8, STREAM + draw, &sheets);
                }
            }
            divide(&sheets);
            take_lobes(&sheets, 0, STREAM + draw);
            TurnedLight light = turned_light(carrier, unsolved(carrier), sheets, {0, EVENTS, STEPS, false});
            for (const TurnedBeam& beam : light.beams) {
                landed[draw] += beam.cell == floor_at ? beam.flux.y : Real(0);
            }
            beams.emplace_back(carrier.count(), std::move(light.beams));
        }
        constexpr int OVER = 24, ALONG = 4;
        const Frame up{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, down{{1, 0, 0}, {0, -1, 0}, {0, 0, -1}};
        const auto over = [](int k) {
            return Vec3{(k % OVER + Real(0.5)) / OVER - Real(0.5), (k / OVER + Real(0.5)) / OVER - Real(0.5), 0};
        };
        struct Nothing : Receiver {
            void add(const Unknown&, Colour) override {}
        };
        // The event on the plate `on` that a line from `from` to its place `y` meets.
        const auto event = [&](int on, Vec3 from, Vec3 y) {
            CarrierHit hit;
            const Vec3 way = normalize(y - from);
            if (!carrier.first_region(Real(0.5) * (from + y), way, -1, 1, &hit) || hit.cell != on) {
                return Answer{};
            }
            Line line;
            line.face = hit.face;
            line.st = hit.st;
            line.direction = carrier.cell(on).placement.to_local_direction(way);
            Nothing nothing;
            return carrier.cell(on).rays.answer(line, nothing);
        };
        const auto lines_of = [&](int on, const Answer& a, Vec3 toward) {
            Real sum = 0;
            for (int slot = 0; a.kind == Answer::Kind::EVENT && slot < a.lines; ++slot) {
                const auto of = carrier.cell(on).rays.line_kernel(
                    a.handle, slot, Toward{false, carrier.cell(on).placement.to_local_direction(toward)});
                sum += of ? of->value.y : Real(0);
            }
            return sum;
        };
        // What goes from a place of the lower plate to one of the upper: the irradiance there, by the area it leaves.
        std::vector<Real> between(static_cast<std::size_t>(OVER * OVER) * (OVER * OVER));
#pragma omp parallel for
        for (int k = 0; k < OVER * OVER; ++k) {
            const Vec3 y = over(k) + Vec3{Real(1.1), 0, 3};
            for (int l = 0; l < OVER * OVER; ++l) {
                const Vec3 z = over(l), from = at - z, to = y - z;
                const Real first = dot(from, from), way = dot(to, to);
                const Vec3 toward = normalize(from);
                const Real of = connected ? lines_of(plate_at, event(plate_at, y, z), toward)
                                          : rough_response(metal, up, normalize(to), toward).f.y * toward.z;
                between[static_cast<std::size_t>(k) * (OVER * OVER) + static_cast<std::size_t>(l)] =
                    10 / first * of * (to.z * to.z / way) / way;
            }
        }
        // Over the whole floor, whose side is 1; and at places within it, for a line alone by its edge is laid within it whole.
        std::array<Real, DRAWS> sum{};
        Real all = 0, inner = 0;
        for (const Real within : {Real(1), Real(0.9)}) {
            for (int place = 0; place < ALONG * ALONG; ++place) {
                const Vec3 x{Real(2.2) + within * ((place % ALONG + Real(0.5)) / ALONG - Real(0.5)),
                             within * ((place / ALONG + Real(0.5)) / ALONG - Real(0.5)), 0};
                Real expected = 0;
#pragma omp parallel for reduction(+ : expected)
                for (int k = 0; k < OVER * OVER; ++k) {
                    const Vec3 y = over(k) + Vec3{Real(1.1), 0, 3}, on = x - y;
                    const Real far = dot(on, on);
                    const Answer there = connected ? event(upper_at, x, y) : Answer{};
                    Real here = 0;
                    for (int l = 0; l < OVER * OVER; ++l) {
                        // (The cosine of the arrival is in what a line of the lobe has, and in the irradiance.)
                        const Vec3 back = normalize(over(l) - y);
                        here += between[static_cast<std::size_t>(k) * (OVER * OVER) + static_cast<std::size_t>(l)] *
                                (connected ? lines_of(upper_at, there, back) / -back.z
                                           : rough_response(metal, down, normalize(on), back).f.y);
                    }
                    expected += here * (on.z * on.z / far) / far;
                }
                expected /= Real(OVER * OVER) * Real(OVER * OVER) * Real(ALONG * ALONG);
                if (within == 1) {
                    all += expected;
                    continue;
                }
                inner += expected;
                for (std::size_t draw = 0; draw < DRAWS; ++draw) {
                    std::vector<TurnedBeams::Light> under;
                    beams[draw].at(floor_at, x, {0, 0, 1}, true, &under);
                    for (const TurnedBeams::Light& l : under) {
                        sum[draw] += l.irradiance.y * l.toward.z / (ALONG * ALONG);
                        failures += l.goes_on ? 0 : 1;
                    }
                }
            }
        }
        std::printf(" two plates under a point, roughness %.2f%s: %d sheets\n", double(roughness),
                    connected ? ", what lines connect" : "", copies);
        const auto mean = [](const std::array<Real, DRAWS>& of, Real* apart) {
            Real middle = 0, squares = 0;
            for (const Real one : of) {
                middle += one / DRAWS;
                squares += one * one / DRAWS;
            }
            *apart = std::sqrt(std::max(squares - middle * middle, Real(0))) / middle;
            return middle;
        };
        Real apart = 0;
        const Real lands = mean(landed, &apart), lies = mean(sum, &apart);
        hold("the light by two lobes that lands on the floor", lands, all, Real(0.03) * all);
        hold("the irradiance at places within it", lies, inner, Real(0.05) * inner);
    }
    void bare_sources(Real roughness, bool connected) {
        const Vec3 at{Real(-1.1), 0, 3}, down = normalize(Vec3{} - at);
        Scene point, spot, sun;
        point.points.push_back({at, {10, 10, 10}});
        // (Its light falls off across the plate.)
        spot.spots.push_back({at, down, Real(0.05), Real(0.2), {10, 10, 10}});
        sun.directionals.push_back({down, {1, 1, 1}, 0});
        bare("a point", point, roughness, 512, connected);
        bare("a spot", spot, roughness, 512, connected);
        bare("a sun", sun, roughness, 512, connected);
    }
    // The mirroring ball of rough metal: at places of the wall the light of its lobe, and what it is by the metal's law
    // over the ball and the lamp.
    void rough_ball(Real roughness, int points, int side) {
        Scene s = scene_of();
        Material& metal = s.materials[BALL];
        metal.mirror = false;
        metal.gltf = true;
        metal.metallic = 1;
        metal.roughness = roughness;
        const World world(s);
        std::vector<UnfoundSheet> sheets;
        for (std::size_t piece = 0; piece < world.carrier->cell(lamp_cell).source.emitter_groups.size(); ++piece) {
            add_lamp_sheets(*world.carrier, lamp_cell, piece, ball_cell, points, side, STREAM, &sheets);
        }
        divide(&sheets);
        take_lobes(&sheets, 0, STREAM);
        TurnedLight light = turned_light(*world.carrier, unsolved(*world.carrier), sheets, {0, EVENTS, STEPS, false});
        const TurnedBeams beams(world.carrier->count(), std::move(light.beams));
        constexpr int OVER = 480, LAMP_PARTS = 12, ALONG = 4;
        // (The tiles that lie across the edge of the wall are laid on what of it is beside them.)
        constexpr Real INSIDE = Real(0.6);
        Real sum = 0, all = 0, apart = 0;
        for (int place = 0; place < ALONG * ALONG; ++place) {
            const Vec3 x{1 + INSIDE * ((place % ALONG + Real(0.5)) / ALONG - Real(0.5)),
                         INSIDE * ((place / ALONG + Real(0.5)) / ALONG - Real(0.5)), 3};
            Real expected = 0;
#pragma omp parallel for reduction(+ : expected) schedule(dynamic, 64)
            for (int k = 0; k < OVER * OVER; ++k) {
                // Even in area over the upper half of the sphere.
                const Real z = (k % OVER + Real(0.5)) / OVER, f = 2 * PI * (k / OVER + Real(0.5)) / OVER, q = std::sqrt(1 - z * z);
                const Vec3 y{q * std::cos(f), q * std::sin(f), z}, to = x - y;
                if (!(dot(to, y) > 0)) {
                    continue;
                }
                const auto [t1, t2] = across(y);
                const Real far = dot(to, to);
                for (int l = 0; l < LAMP_PARTS * LAMP_PARTS; ++l) {
                    const Vec3 from = Vec3{(l % LAMP_PARTS + Real(0.5)) / LAMP_PARTS - Real(1.5),
                                           (l / LAMP_PARTS + Real(0.5)) / LAMP_PARTS - Real(0.5), 3} - y;
                    if (!(dot(from, y) > 0)) {
                        continue;
                    }
                    const Real near = dot(from, from);
                    const Colour f_r = rough_response(metal, Frame{t1, t2, y}, normalize(to), normalize(from)).f;
                    expected += f_r.y * dot(from, y) * from.z / (near * near) * dot(to, y) * to.z / (far * far);
                }
            }
            expected *= 2 * PI / (Real(OVER * OVER) * (LAMP_PARTS * LAMP_PARTS));
            std::vector<TurnedBeams::Light> over;
            beams.at(wall_cell, x, {0, 0, -1}, true, &over);
            Real got = 0;
            for (const TurnedBeams::Light& l : over) {
                got += l.irradiance.y * -l.toward.z;
            }
            sum += got;
            all += expected;
            apart += std::abs(got - expected);
        }
        std::printf(" the ball, roughness %.2f: %zu sheets, %d tiles along it, %.3g of the light alone\n", double(roughness), sheets.size(), side, double(light.in_rest.y / (light.in_rest.y + light.in_beams.y)));
        hold("the wall's mean irradiance", sum / (ALONG * ALONG), all / (ALONG * ALONG), Real(0.02) * all / (ALONG * ALONG));
        hold("how far from it a place is, by their mean", apart / all, 0, Real(0.05));
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    KindChoice kind;
    kind.formula = true;
    UnifiedScene u = unified_scene(std::make_shared<const Scene>(scene_of()), 8, 4, {}, kind);
    std::vector<const UnifiedCell*> cells;
    for (const UnifiedCell& cell : u.cells) {
        cells.push_back(&cell);
    }
    const Carrier carrier(cells);
    lamp_cell = carrier.inside({-1, 0, 3});
    wall_cell = carrier.inside({1, 0, 3});
    ball_cell = carrier.inside({0, 0, 0});
    lamp(carrier, 2, 20);
    lamp(carrier, 2, 60);
    lamp(carrier, 4, 60);
    cover(carrier);
    image();
    flats();
    for (const Real roughness : {Real(0.1), Real(0.2)}) {
        rough_ball(roughness, 8, 20);
        plate(roughness, 8);
        bare_sources(roughness, false);
    }
    for (const Real roughness : {Real(0.25), Real(0.27)}) {
        bare_sources(roughness, true);
    }
    chain(Real(0.2), 512, false);
    for (const Real roughness : {Real(0.25), Real(0.27)}) {
        chain(roughness, 512, true);
    }
    lamp_aside(Real(0.27), 0);
    for (const Real roughness : {Real(0.25), Real(0.27), Real(0.3)}) {
        lamp_aside(roughness, 2);
    }
    std::printf(failures == 0 ? "PASS\n" : "%d FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}
