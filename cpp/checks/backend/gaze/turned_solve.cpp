// Check: a lamp's light by turns as it comes to the solve from the lamp's side (docs/gaze.md 7, gaze::add_turned). A square
// lamp, a mirror below it and a matt board beside the lamp, all of side 1 and parallel: the light that the board gets by
// the mirror is that of the lamp unfolded in it. Held against it: what arrives on the board's own unknowns, what crossed
// its in-entries, and what the board sends on of it. And of what the lines of its entries met of lamps after a turn, only
// that is laid whose pair of a lamp and a mirror is not brought so. Arguments: none.
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/carry/turned/turned_light.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/lamp/turning_sheets.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real SHINE = 0.9, RHO = 0.5, HEIGHT = 3, BESIDE = 2.2, THICK = 0.02;
    enum Cells { LAMP, MIRROR, BOARD };
    int failures = 0;

    void hold(const char* what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-66s %.6g  expected %.6g  allowed %.1e%s\n", what, double(got), double(expected), double(allowed),
                    good ? "" : "  FAILED");
    }

    Scene scene_of() {
        Scene s;
        s.name = "a lamp, a mirror and a board";
        s.camera.width = s.camera.height = 1;
        s.materials.resize(3);
        s.materials[LAMP].emitted = {1, 1, 1};
        s.materials[MIRROR].mirror = true;
        s.materials[MIRROR].rho = {SHINE, SHINE, SHINE};
        s.materials[BOARD].rho = {RHO, RHO, RHO};
        const Real half = 0.5, thick = THICK;
        const auto square = [&](const char* name, Real x, Real wide, Real z, bool down, int material) {
            const Vec3 a{x - wide, -wide, z}, b{x - wide, wide, z}, c{x + wide, wide, z}, d{x + wide, -wide, z};
            for (const auto& p : {std::array<Vec3, 3>{a, b, c}, std::array<Vec3, 3>{a, c, d}}) {
                Triangle t;
                t.p = down ? p : std::array<Vec3, 3>{p[0], p[2], p[1]};
                t.material = material;
                s.triangles.push_back(t);
            }
            s.regions.push_back({name, {x, 0, z}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {wide + thick, wide + thick, thick}});
        };
        square("lamp", -BESIDE / 2, half, HEIGHT, true, LAMP);
        // (Wide enough for every way from the lamp to the board.)
        square("mirror", 0, 1, 0, false, MIRROR);
        square("board", BESIDE / 2, half, HEIGHT, true, BOARD);
        return s;
    }

    // The lamp unfolded in the mirror: its light on a square of side `wide` that lies `apart` above it, BESIDE beside.
    Real by_mirror(Real wide, Real apart) {
        constexpr int PARTS = 24;
        Real sum = 0;
        for (int k = 0; k < PARTS * PARTS; ++k) {
            for (int l = 0; l < PARTS * PARTS; ++l) {
                const auto at = [](int i) { return (i + Real(0.5)) / PARTS - Real(0.5); };
                const Real x = BESIDE + wide * at(k % PARTS) - at(l % PARTS), y = wide * at(k / PARTS) - at(l / PARTS);
                const Real square = x * x + y * y + apart * apart;
                sum += apart * apart / (square * square);
            }
        }
        return SHINE * wide * wide * sum / (Real(PARTS * PARTS) * (PARTS * PARTS));
    }

    Real sum(const std::vector<std::vector<Colour>>& sets) {
        Real all = 0;
        for (const std::vector<Colour>& set : sets) {
            for (const Colour& c : set) {
                all += c.y;
            }
        }
        return all;
    }
    Real sum(const std::vector<Colour>& of) { return sum(std::vector<std::vector<Colour>>{of}); }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    KindChoice kind;
    kind.formula = true;
    const UnifiedScene unified = unified_scene(std::make_shared<const Scene>(scene_of()), 4, 4, {}, kind);
    std::vector<const UnifiedCell*> cells;
    for (const UnifiedCell& cell : unified.cells) {
        cells.push_back(&cell);
    }
    const Carrier carrier(cells);
    gaze::AssetStore store;
    gaze::World world(carrier, FieldBuildCounts{4, 4, 16, 1}, 1, store);
    gaze::GazeCounts counts;
    counts.line_steps = 64;
    counts.branch_target = Real(1e-3);
    counts.history = true;
    counts.turned_later = true;
    gaze::Region region;
    region.cells = {BOARD};
    region.joined[BOARD] = 0;
    region.demand[BOARD].in.assign(world.asset(BOARD).entries.in_ref.size(), {1, 1, 1});

    std::vector<UnfoundSheet> sheets;
    for (std::size_t piece = 0; piece < carrier.cell(LAMP).source.emitter_groups.size(); ++piece) {
        add_lamp_sheets(carrier, LAMP, piece, MIRROR, 4, 30, 1, &sheets);
    }
    const gaze::Handed handed = gaze::hand_cells(world, region);
    TurnedCounts lines;
    lines.max_events = 8;
    lines.max_steps = 32;
    lines.landings = true;
    const TurnedLight light = turned_light(carrier, handed.scene, sheets, lines);
    gaze::FromLamps from;
    for (const TurnedLight::Landing& landing : light.landings) {
        from.landings.push_back({LAMP, landing.at, landing.flux});
    }
    for (const TurnedLight::Crossing& crossing : light.crossings) {
        from.crossings.push_back(
            {LAMP, {BOARD, crossing.entry - handed.scene.numbering.in(BOARD, 0)}, crossing.flux});
    }
    // Two entries whose lines met a lamp by a mirror: one of the pair that is brought, and one of another.
    constexpr Real MET = 0.25;
    for (const int k : {0, 1}) {
        gaze::Relation relation;
        relation.in = {BOARD, k};
        gaze::EmissionMet met;
        met.cell = LAMP;
        met.turned = true;
        met.flux = {MET, MET, MET};
        met.way = front::Way::SHARP;
        met.turned_by = k == 0 ? static_cast<int>(MIRROR) : static_cast<int>(BOARD);
        relation.emitted.push_back(met);
        region.relations[relation.in] = relation;
    }
    TurnedPairs pairs;
    pairs.add(LAMP, MIRROR, front::Way::SHARP);
    gaze::Sources sources;
    gaze::add_turned(world, region, counts, pairs, false, from, &sources);

    const Real flux = by_mirror(1, 2 * HEIGHT);
    // (Its region is wider and its lower face lies before it: a line through its rim meets no board.)
    const Real crossing = by_mirror(1 + 2 * THICK, 2 * HEIGHT - THICK);
    const gaze::CellSource& laid = sources.laid.at(BOARD);
    std::printf("%zu lines landed\n", from.landings.size());
    hold("the light that arrives on the board", sum(laid.incident), flux, Real(0.01) * flux);
    hold("the light that crossed its in-entries", sum(laid.met), crossing, Real(0.01) * crossing);
    hold("what the board makes of it", sum(laid.sets) + sum(laid.out), RHO * flux, Real(0.01) * RHO * flux);
    hold("the same kept as light that a turned line finds", sum(sources.apart[gaze::TURNED].at(BOARD).incident), flux,
         Real(0.01) * flux);
    hold("what lines of the entries met, of the other pair alone", sum(laid.in), MET, Real(1e-6));
    std::printf(failures == 0 ? "PASS\n" : "%d FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}
