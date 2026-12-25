// The connections of a face to a lamp (docs/gaze.md 7) where the lamp is far nearer than the face's pieces are wide and
// stands behind another region: the light in the mean over many streams, the most that one draw brings, and the light of
// ten thousand to a hundred million draws.
#include "../../../src/backend/gaze/sources/connections.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/core/sum.hpp"
#include "bolt/frontend/handmade/diffuse_slab.hpp"
#include "bolt/frontend/handmade/lamp.hpp"
#include "bolt/frontend/handmade/scattering_box.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, K = 2, PLUS_Y = 3, MINUS_Y = 2, FLOOR = 0, LAMP = 2;
    constexpr Real STANDARD_ERRORS = 4, RADIANCE = 2, SIDE = 6, LAMP_SIDE = 0.4;
    constexpr Vec2 LAMP_LO{-0.3, -0.1};

    int failures = 0;

    void hold(const std::string& what, bool good, Real got, const char* how, Real expected, Real allowed) {
        failures += good ? 0 : 1;
        std::printf("%-76s %.7g  %s %.7g  allowed %.1e%s\n", what.c_str(), double(got), how, double(expected), double(allowed),
                    good ? "" : "  FAILED");
    }

    UnifiedCell at(HandmadeCell h, Vec3 lo, Vec3 hi) {
        h.cell.placement.origin = 0.5 * (lo + hi);
        return std::move(h.cell);
    }

    // A floor of 6 by 6, a region over it that lets all light pass, and a lamp of 0.4 by 0.4 that looks down on both.
    struct Scene {
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;
        gaze::Region region;

        // The lamp's region from `corner` on, `wide` a side; `edge`: the share of its face at each side that is dark.
        // `behind`: whether the clear region is there.
        explicit Scene(Real height, Vec2 corner = LAMP_LO, Real wide = LAMP_SIDE, Real edge = 0, bool behind = true) {
            const FieldBuildCounts passage{2, 2, 4, 1};
            const auto add = [&](const HandmadeCell& h, Vec3 lo, Vec3 hi) { cells.push_back(at(h, lo, hi)); };
            const Vec3 lo{corner.x, height, corner.y}, hi = lo + Vec3{wide, 0.2, wide}, half = Real(0.5) * SIDE * Vec3{1, 0, 1};
            const Real thick = height / 5;
            add(diffuse_slab(half + Vec3{0, 0.1, 0}, N, K, PLUS_Y, {0.5, 0.5, 0.5}, SlabParts::BOTH, passage), {-3, -0.2, -3},
                {3, 0, 3});
            if (behind) {
                add(scattering_box(half + Vec3{0, thick, 0}, N, K, 0, {0, 0, 0}), {-3, thick, -3}, {3, 3 * thick, 3});
            }
            add(bolt::lamp(Real(0.5) * (hi - lo), N, K, MINUS_Y, {edge, edge}, {1 - edge, 1 - edge}, {RADIANCE, RADIANCE, RADIANCE}), lo, hi);
            std::vector<const UnifiedCell*> pointers;
            for (const UnifiedCell& c : cells) {
                pointers.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(pointers);
            world = std::make_unique<World>(*carrier, passage, store);
            const Asset& a = world->asset(FLOOR);
            region.cells = {FLOOR};
            region.joined[FLOOR] = 0;
            CellDemand& w = region.demand[FLOOR];
            // The top alone, so that every draw is one of it.
            w.in.assign(a.entries.in_ref.size(), {});
            for (const int i : a.face_in[PLUS_Y]) {
                w.in[static_cast<std::size_t>(i)] = {1, 1, 1};
            }
            w.out.assign(a.entries.out_ref.size(), {1, 1, 1});
            w.through = w.out;
        }
    };

    // The share of what the point p of a lamp that looks down sends to the floor.
    Real share_down(Vec3 p) {
        const auto corner = [&](Real a, Real b) {
            const Real x = std::sqrt(a * a + p.y * p.y), y = std::sqrt(b * b + p.y * p.y);
            return (a / x * std::atan(b / x) + b / y * std::atan(a / y)) / (2 * PI);
        };
        const Real h = SIDE / 2;
        return corner(h - p.x, h - p.z) + corner(h + p.x, h - p.z) + corner(h - p.x, h + p.z) + corner(h + p.x, h + p.z);
    }

    // What the lamp at that height sends to the floor.
    Real light_on_floor(Real height) {
        constexpr int M = 40;
        const Vec2 lo = LAMP_LO;
        Real share = 0;
        for (int k = 0; k < M * M; ++k) {
            const Vec2 at{(k % M + Real(0.5)) / M, (k / M + Real(0.5)) / M};
            share += share_down({lo.x + LAMP_SIDE * at.x, height, lo.y + LAMP_SIDE * at.y}) / (M * M);
        }
        return PI * RADIANCE * LAMP_SIDE * LAMP_SIDE * share;
    }

    // The light that `draws` draws bring to the floor.
    Real found(Scene* s, Real draws, std::uint64_t stream) {
        GazeCounts g;
        g.look_side = 4;
        g.look_points = 2;
        g.lamp_share = 0.25;
        g.source_price = PI * SIDE * SIDE / draws * (1 + numerics().check_two_level);
        g.stream = stream;
        CompensatedSum all;
        for (const Connections::Laid& c : connect(*s->world, s->region, NearLamps(*s->world, s->region, g), g).laid) {
            all.add(c.flux.x);
        }
        return all.value();
    }

    // Returns the most that one draw brought.
    Real behind_a_region(Real height) {
        Scene s(height);
        const Real expected = light_on_floor(height);
        constexpr int RUNS = 400, SINGLE = 40000;
        Real sum = 0, squares = 0, most = 0;
        for (int k = 1; k <= RUNS; ++k) {
            const Real all = found(&s, 1000, static_cast<std::uint64_t>(k));
            sum += all;
            squares += all * all;
        }
        for (int k = 1; k <= SINGLE; ++k) {
            most = std::max(most, found(&s, 1, static_cast<std::uint64_t>(k)));
        }
        const Real mean = sum / RUNS, error = std::sqrt(std::max<Real>(0, squares / RUNS - mean * mean) / (RUNS - 1));
        const std::string who = "a lamp " + std::to_string(double(height)) + " over a floor, behind a region";
        const Real allowed = STANDARD_ERRORS * error + numerics().check_two_level * expected;
        hold(who + ": the light", std::abs(mean - expected) <= allowed, mean, "expected", expected, allowed);
        // A lamp of one radiance brings a surface at most that radiance times the hemisphere's solid angle.
        const Real bound = 2 * PI * RADIANCE * SIDE * SIDE, round = numerics().check_rows_class_mean * bound;
        hold("  the most of one draw", most <= bound + round, most, "at most", bound, round);
        return most;
    }

    // The same floor where the beams found nearly all demand on one piece: the light of the others does not hang on a few
    // draws. Half of the draws go by area, so that one brings at most twice what it may where the demand is even.
    void uneven_demand(Real height) {
        Scene s(height);
        const Asset& floor = s.world->asset(FLOOR);
        const EntryGroup& first = floor.entries.in_group[static_cast<std::size_t>(
            floor.entries.in_ref[static_cast<std::size_t>(floor.face_in[PLUS_Y][0])].piece)];
        for (const int i : floor.face_in[PLUS_Y]) {
            const Real w = i >= first.first && i < first.first + first.count ? 1 : 1e-4;
            s.region.demand[FLOOR].in[static_cast<std::size_t>(i)] = {w, w, w};
        }
        const Real expected = light_on_floor(height);
        Real demand = 0;
        for (const int i : floor.face_in[PLUS_Y]) {
            demand += s.region.demand[FLOOR].in[static_cast<std::size_t>(i)].x * floor.entries.in_measure[static_cast<std::size_t>(i)];
        }
        // The count of draws follows the demand: as many as it would hold were it even.
        const Real even = PI * SIDE * SIDE / demand;
        constexpr int RUNS = 400, SINGLE = 40000;
        Real sum = 0, squares = 0, most = 0;
        for (int k = 1; k <= RUNS; ++k) {
            const Real all = found(&s, 1000 * even, static_cast<std::uint64_t>(k));
            sum += all;
            squares += all * all;
        }
        for (int k = 1; k <= SINGLE; ++k) {
            most = std::max(most, found(&s, 1, static_cast<std::uint64_t>(k)));
        }
        const Real mean = sum / RUNS, error = std::sqrt(std::max<Real>(0, squares / RUNS - mean * mean) / (RUNS - 1));
        const Real allowed = STANDARD_ERRORS * error + numerics().check_two_level * expected;
        hold("the demand on one piece of the floor, the others 1e-4 of it: the light", std::abs(mean - expected) <= allowed, mean,
             "expected", expected, allowed);
        const Real bound = 2 * 2 * PI * RADIANCE * SIDE * SIDE, round = numerics().check_rows_class_mean * bound;
        hold("  the most of one draw", most <= bound + round, most, "at most", bound, round);
    }

    // Many draws bring the light that few bring: none is lost in a sum. The square of a draw is in the mean at most
    // `most` times its mean.
    void many_draws(Real height, Real most) {
        Scene s(height);
        const Real expected = light_on_floor(height);
        for (const Real draws : {Real(1e4), Real(1e6), Real(1e8)}) {
            const Real got = found(&s, draws, 5);
            const Real allowed = STANDARD_ERRORS * std::sqrt(most * expected / draws) + numerics().check_rows_class_mean * expected;
            hold("  by " + std::to_string(static_cast<long>(draws)) + " draws", std::abs(got - expected) <= allowed, got, "expected",
                 expected, allowed);
        }
    }

    // A lamp whose emitter fills little of its region, .1 wide of 2.1, seen by an asked face 3 under it: the draws go to
    // the piece that shines, so 2,000 of them scatter by no more than those to a lamp that is all emitter.
    void a_small_emitter() {
        constexpr Real REGION = 2.1, HEIGHT = 3, DRAWS = 2000;
        constexpr int RUNS = 64;
        Real of_all = 0;
        for (const Real wide : {REGION, Real(0.5), Real(0.1)}) {
            const Real edge = (1 - wide / REGION) / 2;
            Scene s(HEIGHT, {-REGION / 2, -REGION / 2}, REGION, edge, false);
            const Port in{FLOOR, s.world->asset(FLOOR).face_in[PLUS_Y][0]};
            s.region.asked.insert({FLOOR, PLUS_Y});
            Relation& r = s.region.relations[in];
            r.in = in;
            r.by = Through::LINES;
            r.seen.push_back({{LAMP - 1, 0}, 0});
            Real sum = 0, squares = 0;
            for (int k = 1; k <= RUNS; ++k) {
                const Real all = found(&s, DRAWS, static_cast<std::uint64_t>(k)) / (wide * wide);
                sum += all;
                squares += all * all;
            }
            const Real mean = sum / RUNS, scatter = std::sqrt(std::max<Real>(0, squares / RUNS - mean * mean)) / mean;
            of_all = wide == REGION ? scatter : of_all;
            hold("an emitter " + std::to_string(double(wide)) + " wide in a region of 2.1: light " + std::to_string(double(mean)) +
                     " of its area, scatter",
                 scatter <= 2 * of_all, scatter, "at most", 2 * of_all, 0);
        }
    }
}  // namespace

int main() {
    const Real most = behind_a_region(0.5);
    many_draws(0.5, most);
    behind_a_region(0.05);
    behind_a_region(0.005);
    uneven_demand(0.05);
    a_small_emitter();
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
