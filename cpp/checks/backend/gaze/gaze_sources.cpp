// Who brings the light of a source to a cell in the solve (docs/gaze.md 7), on the hand-made rooms: each way against a
// quadrature or a closed form of its own, and the table of a lamp's straight and turned light entry by entry.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/sources.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/sum.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/empty/empty_space.hpp"
#include "bolt/frontend/handmade/arrangements.hpp"
#include "bolt/frontend/handmade/diffuse_slab.hpp"
#include "bolt/frontend/handmade/mirror_slab.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    // Counts of the run.
    constexpr int N = 4, K = 2, RUNS = 32;
    // More than a hemisphere: no lamp is near for what it spans.
    constexpr Real NEVER_NEAR = 2;
    // A mean of drawn numbers is held to this many of its standard errors.
    constexpr Real STANDARD_ERRORS = 4;
    constexpr int PLUS_Y = 3, MINUS_Y = 2, FLOOR = 0;

    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-72s %11.6f  expected %11.6f  allowed %.1e%s\n", what.c_str(), double(got), double(expected),
                    double(allowed), good ? "" : "  FAILED");
    }

    GazeCounts gaze_counts() {
        GazeCounts g;
        g.line_price = 0.1;
        g.source_price = 0.01;
        g.look_side = 8;
        g.look_points = 2;
        g.lamp_share = NEVER_NEAR;
        g.line_steps = 256;
        g.max_tries = 1;
        g.branch_target = 1e-3;
        return g;
    }

    // An arrangement with the empty space given, in a world of its own; every cell in the solve, demand 1.
    struct Room {
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;
        int lamp = -1;
        gaze::Region region;

        // `field_form`: the room's lamp states its emission on entries too, else by its lines only.
        Room(const std::string& name, const UnifiedCell* space, bool field_form = true) {
            ArrangementCounts counts;
            counts.n = N;
            counts.K = K;
            counts.passage = {2, 2, 4, 1};
            for (HandmadeCell& h : make_arrangement(name, 16, 9, counts).cells) {
                UnifiedCell& c = h.cell;
                if (!c.geometry.has_region()) {
                    continue;
                }
                if (c.source.present() && !field_form) {
                    lamp = static_cast<int>(cells.size());
                } else if (c.source.present()) {
                    // The panel of the room states its emission by lines only; its field form is the lamp's.
                    lamp = static_cast<int>(cells.size());
                    const FaceGeometry& face = c.geometry.faces[MINUS_Y];
                    const FaceGeometry& side = c.geometry.faces[PLUS_Y];
                    const Vec3 half{length(face.eu) / 2, std::abs(dot(side.origin - face.origin, face.normal())) / 2,
                                    length(face.ev) / 2};
                    c.callbacks.express_source =
                        bolt::lamp(half, N, K, MINUS_Y, {0, 0}, {1, 1}, c.abilities.emitters[0].radiance)
                            .cell.callbacks.express_source;
                    c.abilities.set(Ability::SOURCE_FIELD);
                }
                cells.push_back(std::move(c));
            }
            if (space) {
                cells.push_back(*space);
            }
            settle(counts.passage);
        }
        Room(std::vector<UnifiedCell> given, const FieldBuildCounts& passage) : cells(std::move(given)) { settle(passage); }

        void settle(const FieldBuildCounts& passage) {
            std::vector<const UnifiedCell*> pointers;
            for (const UnifiedCell& c : cells) {
                pointers.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(pointers);
            world = std::make_unique<World>(*carrier, passage, 1, store);
            for (int c = 0; c < carrier->count(); ++c) {
                if (cells[static_cast<std::size_t>(c)].geometry.has_region()) {
                    join(c);
                }
            }
        }

        void join(int c) {
            const Asset& a = world->asset(c);
            region.cells.push_back(c);
            region.joined[c] = 0;
            CellDemand& w = region.demand[c];
            w.in.assign(a.entries.in_ref.size(), {1, 1, 1});
            w.out.assign(a.entries.out_ref.size(), {1, 1, 1});
            w.through = w.out;
        }
        void leave(int c) {
            region.cells.erase(std::find(region.cells.begin(), region.cells.end(), c));
            region.joined.erase(c);
            region.demand.erase(c);
        }

        // The mean over keyed runs, and its standard error, of a number of the sources found.
        std::pair<Real, Real> mean(GazeCounts g, const std::function<Real(const Sources&)>& of) {
            Real sum = 0, squares = 0;
            for (int k = 0; k < RUNS; ++k) {
                g.stream = static_cast<std::uint64_t>(k) + 1;
                const Real v = of(find_sources(*world, region, g));
                sum += v;
                squares += v * v;
            }
            const Real m = sum / RUNS;
            return {m, std::sqrt(std::max<Real>(0, squares / RUNS - m * m) / (RUNS - 1))};
        }
    };

    Real red(const std::vector<Colour>& v) {
        Real sum = 0;
        for (const Colour& c : v) {
            sum += c.x;
        }
        return sum;
    }

    // The first channel of the flux laid on the in-entries or the out-entries of a cell.
    std::function<Real(const Sources&)> laid_in(int cell) {
        return [cell](const Sources& s) { return s.laid.count(cell) ? red(s.laid.at(cell).in) : Real(0); };
    }
    std::function<Real(const Sources&)> laid_out(int cell) {
        return [cell](const Sources& s) { return s.laid.count(cell) ? red(s.laid.at(cell).out) : Real(0); };
    }

    void hold_mean(const std::string& what, const std::pair<Real, Real>& got, Real expected) {
        hold(what, got.first, expected, STANDARD_ERRORS * got.second + numerics().check_two_level * expected);
    }

    // The flux of the lamp [1.5, 2.5] x [2, 3] at the height 3 on the floor [0, 4] x [0, 5], of radiance 1.
    Real lamp_on_floor() {
        constexpr int M = 60;
        CompensatedSum sum;
        for (int i = 0; i < M * M; ++i) {
            const Real x = 4 * (i % M + Real(0.5)) / M, z = 5 * (i / M + Real(0.5)) / M;
            for (int k = 0; k < M * M; ++k) {
                const Real dx = x - Real(1.5) - (k % M + Real(0.5)) / M, dz = z - 2 - (k / M + Real(0.5)) / M;
                const Real r2 = dx * dx + dz * dz + 9;
                sum += 9 / (r2 * r2);
            }
        }
        return 20 * sum.value() / (static_cast<Real>(M * M) * static_cast<Real>(M * M));
    }

    void a_lamp() {
        Room room("room", nullptr);
        const Real le = room.cells[static_cast<std::size_t>(room.lamp)].abilities.emitters[0].radiance.x;
        const Real exact = le * lamp_on_floor();
        const GazeCounts far = gaze_counts();
        hold_mean("a face not asked, the lamp's cell in the solve: connections", room.mean(far, laid_in(FLOOR)), exact);
        room.region.asked.insert({FLOOR, PLUS_Y});
        hold_mean("a face asked, a lamp that is not near: connections", room.mean(far, laid_in(FLOOR)), exact);
        // The same where a look has met the lamp: half of the draws go to it by name.
        const Port in{FLOOR, room.world->asset(FLOOR).face_in[PLUS_Y][0]};
        Relation& relation = room.region.relations[in];
        relation.in = in;
        relation.by = Through::LINES;
        relation.seen.push_back({{room.lamp, 0}, 0});
        hold_mean("  and one that the face sees", room.mean(far, laid_in(FLOOR)), exact);
        room.region.relations.clear();
        room.region.asked.clear();
        room.leave(room.lamp);
        hold_mean("a face not asked, the lamp's cell not in the solve", room.mean(far, laid_in(FLOOR)), exact);
        GazeCounts near = far;
        near.lamp_share = 0;
        // The look turns its directions and shifts its points by keyed numbers: it is right in the mean.
        for (const int side : {8, 16}) {
            near.look_side = side;
            hold_mean("a face not asked, a near lamp: the look, " + std::to_string(side) + " directions a side",
                      room.mean(near, laid_in(FLOOR)), exact);
        }
    }

    void a_lamp_by_its_lines() {
        Room room("room", nullptr, false);
        const Real le = room.cells[static_cast<std::size_t>(room.lamp)].abilities.emitters[0].radiance.x;
        const Real rho = room.cells[FLOOR].abilities.albedo(Handle{}).x;
        hold_mean("a lamp that no entry holds, by its own lines: the floor, reflected",
                  room.mean(gaze_counts(), laid_out(FLOOR)), rho * le * lamp_on_floor());
        hold_mean("  and nothing of it by a connection", room.mean(gaze_counts(), laid_in(FLOOR)), 0);
    }

    // One relation made by hand: which of the things its entry met of the lamp are counted.
    void the_table() {
        Room room("room", nullptr);
        const int lamp = room.lamp;
        const Asset& floor = room.world->asset(FLOOR);
        const Port in{FLOOR, floor.face_in[PLUS_Y][0]};
        room.region.asked.insert({FLOOR, PLUS_Y});
        const Asset& panel = room.world->asset(lamp);
        const auto lit = static_cast<int>(
            std::find_if(panel.emitted_out.begin(), panel.emitted_out.end(), [](const Colour& e) { return e.x > 0; }) -
            panel.emitted_out.begin());
        const Real nu = panel.entries.out_measure[static_cast<std::size_t>(lit)];
        const Real e = panel.emitted_out[static_cast<std::size_t>(lit)].x;
        for (const bool field : {false, true}) for (const bool near : {false, true}) {
            GazeCounts g = gaze_counts();
            g.lamp_share = near ? Real(0) : NEVER_NEAR;
            // The connections of the face are the same with and without what is tried (the face sees the lamp in
            // both): their light is taken off.
            const auto with = [&](const std::function<void(Relation*)>& make) {
                Relation r;
                r.in = in;
                r.by = field ? Through::FIELD : Through::LINES;
                r.seen.push_back({{lamp, lit}, 0});
                room.region.relations = {{in, r}};
                const Real before = laid_in(FLOOR)(find_sources(*room.world, room.region, g));
                make(&r);
                room.region.relations = {{in, r}};
                return laid_in(FLOOR)(find_sources(*room.world, room.region, g)) - before;
            };
            const std::string who = std::string(field ? "in the field, " : "by lines, ") + (near ? "a near lamp" : "another lamp");
            const Real round = numerics().check_two_level;
            hold(who + ", seen first by an asked entry", with([&](Relation* r) { r->seen.push_back({{lamp, lit}, nu}); }),
                 near ? e : Real(0), round * e);
            hold(who + ", met by a line without a turn",
                 with([&](Relation* r) { r->emitted.push_back({lamp, false, {1, 1, 1}}); }), near ? 1 : 0, round);
            hold(who + ", met by a line after a turn",
                 with([&](Relation* r) { r->emitted.push_back({lamp, true, {1, 1, 1}}); }), 1, round);
        }
    }

    void sources_without_extent() {
        const Vec3 at{0.5, 1.5, 0.3};
        const UnifiedCell point = EmptySpace({0, 0, 0}, 20).add(PointSource{at, {4, 3, 2}}).unified();
        Room slab("slab_point", &point);
        const Real rho = slab.cells[FLOOR].abilities.albedo(Handle{}).x;
        constexpr int M = 2000;
        CompensatedSum omega;
        for (int i = 0; i < M * M; ++i) {
            const Vec3 d = Vec3{-3 + 6 * (i % M + Real(0.5)) / M, 0, -3 + 6 * (i / M + Real(0.5)) / M} - at;
            omega += at.y / (dot(d, d) * length(d)) * 36 / (static_cast<Real>(M) * M);
        }
        hold_mean("a point over a slab: rho I times its solid angle", slab.mean(gaze_counts(), laid_out(FLOOR)),
                  rho * 4 * omega.value());

        // In the room with the mirror [1, 3] x [0.6, 2.25] in the wall z = 0: the floor by the mirror and directly.
        const Vec3 p{2, 2, 2.5};
        const UnifiedCell inside = EmptySpace({2, 1.5, 2.5}, 10).add(PointSource{p, {1, 1, 1}}).unified();
        Room room("mirror_wall", &inside);
        constexpr Real MIRROR = 0.82;
        CompensatedSum flux;
        for (int i = 0; i < M * M; ++i) {
            const Real u = (i % M + Real(0.5)) / M, v = (i / M + Real(0.5)) / M;
            const Vec3 d = Vec3{4 * u, 0, 5 * v} - p;
            flux += p.y / (dot(d, d) * length(d)) * 20 / (static_cast<Real>(M) * M);
            const Vec3 m{1 + 2 * u, Real(0.6) + Real(1.65) * v, 0}, e = m - p;
            if (e.y < 0) {
                const Vec3 y = m + (m.y / -e.y) * Vec3{e.x, e.y, -e.z};
                flux += y.x > 0 && y.x < 4 && y.z < 5
                            ? MIRROR * p.z / (dot(e, e) * length(e)) * Real(3.3) / (static_cast<Real>(M) * M)
                            : Real(0);
            }
        }
        const Real floor_rho = room.cells[FLOOR].abilities.albedo(Handle{}).x;
        hold_mean("a point in a room with a mirror: the floor by both ways", room.mean(gaze_counts(), laid_out(FLOOR)),
                  floor_rho * flux.value());
        hold_mean("  and before the response, by the in-entries crossed",
                  room.mean(gaze_counts(), [](const Sources& s) { return red(s.laid.at(FLOOR).met); }), flux.value());

        // A hundred more of its kind far away bring next to nothing, and get next to no lines.
        EmptySpace many({0, 0, 0}, 200);
        many.add(PointSource{at, {4, 3, 2}});
        for (int k = 0; k < 100; ++k) {
            const Real turn = 2 * PI * k / 100;
            many.add(PointSource{{100 * std::cos(turn), 20, 100 * std::sin(turn)}, {4, 3, 2}});
        }
        const UnifiedCell crowd = many.unified();
        Room crowded("slab_point", &crowd);
        const Sources alone = find_sources(*slab.world, slab.region, gaze_counts());
        const Sources all = find_sources(*crowded.world, crowded.region, gaze_counts());
        std::printf("  lines of one lamp %ld, with a hundred far lamps %ld\n", alone.lines, all.lines);
        Real asked = 0;
        const Asset& entries = slab.world->asset(FLOOR);
        for (const auto& face : entries.face_in) {
            Real demand = 0;
            for (const int i : face) {
                demand += entries.entries.in_measure[static_cast<std::size_t>(i)];
            }
            asked += std::ceil(demand / gaze_counts().line_price);
        }
        std::printf("  the faces ask for %.0f lines\n", double(asked));
        hold("  what the far lamps add, beyond the lines the faces ask for",
             std::max<Real>(0, static_cast<Real>(all.lines - alone.lines) - asked), 0, 0);

        const Real half = 0.4;
        const UnifiedCell spot =
            EmptySpace({2, 1.5, 2.5}, 10).add(SpotSource{{2, 2.5, 2.5}, {0, -1, 0}, half / 2, half, {5, 4, 3}}).unified();
        Room lit("room", &spot);
        const Real power = 5 * 2 * PI * ((1 - std::cos(half / 2)) + (std::cos(half / 2) - std::cos(half)) / 3);
        // A tile takes the angular law's mean by a rule.
        hold("a spot that lights the floor alone: rho times its power", lit.mean(gaze_counts(), laid_out(FLOOR)).first,
             floor_rho * power, numerics().check_rows_class_mean * floor_rho * power);

        const Vec3 down = normalize(Vec3{0.3, -1, 0.2});
        for (const Real width : {Real(0), Real(0.00465), Real(0.1)}) {
            // The scene's sphere is far larger than the slab: the lines are aimed at the slab.
            const UnifiedCell sun = EmptySpace({0, 0, 0}, 2000).add(DirectionalSource{down, {3, 2, 1}, width}).unified();
            Room open("slab_env", &sun);
            // A disc of even radiance over its cap: the cosine's mean over the cap is that of its axis times (1 + cos) / 2.
            const Real exact = rho * 3 * -down.y * 36 * (1 + std::cos(width)) / 2;
            hold_mean("a sun of half angle " + std::to_string(double(width)) + " on a slab",
                      open.mean(gaze_counts(), laid_out(FLOOR)), exact);
        }
        // Beside a sky and a point, each its own.
        const UnifiedCell mixed = EmptySpace({0, 0, 0}, 20)
                                      .add(PointSource{at, {4, 3, 2}})
                                      .add(DirectionalSource{down, {3, 2, 1}, 0.00465})
                                      .add(ConstantEnvironment{{0.8, 0.8, 0.8}})
                                      .unified();
        Room all_three("slab_env", &mixed);
        hold_mean("a point, a sun with a width and a sky: the first two by lines",
                  all_three.mean(gaze_counts(), laid_out(FLOOR)), rho * (4 * omega.value() + 3 * -down.y * 36));
        // A spot wider than a hemisphere, straight up: the slab under it is lit by the ramp of its law alone.
        const Real inner = 1.6, outer = 3.1;
        const UnifiedCell wide =
            EmptySpace({0, 0, 0}, 20).add(SpotSource{at, {0, 1, 0}, inner, outer, {4, 3, 2}}).unified();
        Room under("slab_point", &wide);
        CompensatedSum lit_by;
        for (int i = 0; i < M * M; ++i) {
            const Vec3 d = Vec3{-3 + 6 * (i % M + Real(0.5)) / M, 0, -3 + 6 * (i / M + Real(0.5)) / M} - at;
            const Real c = d.y / length(d), t = (c - std::cos(outer)) / (std::cos(inner) - std::cos(outer));
            const Real law = std::clamp<Real>(t, 0, 1);
            lit_by += law * law * at.y / (dot(d, d) * length(d)) * 36 / (static_cast<Real>(M) * M);
        }
        const auto got = under.mean(gaze_counts(), laid_out(FLOOR));
        hold("a spot wider than a hemisphere, over a slab", got.first, rho * 4 * lit_by.value(),
             STANDARD_ERRORS * got.second + numerics().check_rows_class_mean * rho * 4 * lit_by.value());
    }

    // A spot that points up at a mirror, away from the floor [-1, 1]^2 below it that alone is in the solve: an asked
    // entry sees the mirror, and the mirror sends the whole cone down to the floor. Beside it a spot of a millionth of
    // its strength that points at the floor changes nothing.
    void a_spot_at_a_mirror() {
        constexpr Real RHO = 0.5, MIRROR = 0.9, MILLIONTH = 1e-6;
        const Vec3 half{1, 0.1, 1}, at{0, 3.5, 0};
        const Real inner = 0.1, outer = 0.15, strength = 10;
        const FieldBuildCounts passage{2, 2, 4, 1};
        const Real power = strength * 2 * PI * ((1 - std::cos(inner)) + (std::cos(inner) - std::cos(outer)) / 3);
        for (const bool second : {false, true}) {
            EmptySpace space({0, 2.5, 0}, 10);
            space.add(SpotSource{at, {0, 1, 0}, inner, outer, {strength, strength, strength}});
            if (second) {
                const Real weak = MILLIONTH * strength;
                space.add(SpotSource{at, {0, -1, 0}, inner, outer, {weak, weak, weak}});
            }
            std::vector<UnifiedCell> cells{
                diffuse_slab(half, N, K, PLUS_Y, {RHO, RHO, RHO}, SlabParts::BOTH, passage).cell,
                mirror_slab(half, N, K, MINUS_Y, {MIRROR, MIRROR, MIRROR}).cell, space.unified()};
            cells[0].placement.origin = {0, -0.1, 0};
            cells[1].placement.origin = {0, 5.1, 0};
            Room open(std::move(cells), passage);
            const Asset &floor = open.world->asset(FLOOR), &mirror = open.world->asset(1);
            open.leave(1);
            // One entry of the floor sees the mirror from below, by an out-entry that sends on what the mirror turns.
            const Port in{FLOOR, floor.face_in[PLUS_Y].front()};
            const auto turns = [&](int j) { return mirror.through_share[static_cast<std::size_t>(j)] > 0; };
            const std::vector<int>& below = mirror.face_out[MINUS_Y];
            Relation& r = open.region.relations[in];
            r.in = in;
            r.by = Through::LINES;
            r.seen.push_back({{1, *std::find_if(below.begin(), below.end(), turns)},
                              floor.entries.in_measure[static_cast<std::size_t>(in.entry)]});
            open.region.asked.insert({FLOOR, PLUS_Y});
            // A line takes the mean of the spot's ramp by a rule: enough of them that each has a small part of it.
            GazeCounts fine = gaze_counts();
            fine.line_price = 1e-3;
            const auto laid = open.mean(fine, laid_out(FLOOR));
            hold(second ? "  and beside a millionth of it that points down" : "a spot at a mirror: rho k times its power",
                 laid.first, RHO * MIRROR * power,
                 STANDARD_ERRORS * laid.second + numerics().check_rows_class_mean * RHO * MIRROR * power);
        }
    }

    void the_sky() {
        const UnifiedCell sky = EmptySpace({0, 0, 0}, 20).add(ConstantEnvironment{{0.8, 0.8, 0.8}}).unified();
        Room open("slab_env", &sky);
        const Asset& slab = open.world->asset(FLOOR);
        const auto top = [&](const Sources& s) {
            Real sum = 0;
            for (const int i : slab.face_in[PLUS_Y]) {
                sum += s.laid.at(FLOOR).in[static_cast<std::size_t>(i)].x;
            }
            return sum;
        };
        const Real exact = PI * Real(0.8) * 36;
        hold_mean("the sky on a face not asked: pi L A", open.mean(gaze_counts(), top), exact);
        for (int f = 0; f < 6; ++f) {
            open.region.asked.insert({FLOOR, f});
        }
        for (const int i : slab.face_in[PLUS_Y]) {
            Relation& r = open.region.relations[{FLOOR, i}];
            r.in = {FLOOR, i};
            r.sky.push_back({{0, 1, 0}, slab.entries.in_measure[static_cast<std::size_t>(i)]});
        }
        hold("the sky seen by a face asked, once", top(find_sources(*open.world, open.region, gaze_counts())), exact,
             numerics().check_two_level * exact);
    }
}  // namespace

int main() {
    a_lamp();
    a_lamp_by_its_lines();
    the_table();
    sources_without_extent();
    a_spot_at_a_mirror();
    the_sky();
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
