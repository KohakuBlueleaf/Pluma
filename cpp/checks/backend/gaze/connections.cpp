// The connections of a face to a lamp (docs/gaze.md 7) where the lamp is far nearer than the face's pieces are wide and
// stands behind another region: the light in the mean over many streams, the most that one line of every piece brings, and the
// light of ten thousand to a hundred million lines. And a far lamp beside a near one that a large face gets nothing from.
#include "../../../src/backend/gaze/sources/points/connections.hpp"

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

        Scene() = default;
        // The lamp's region from `corner` on, `wide` a side; `edge`: the share of its face at each side that is dark.
        // `behind`: whether the clear region is there. `lamps`: how many of these stand side by side, a lamp's width apart.
        explicit Scene(Real height, Vec2 corner = LAMP_LO, Real wide = LAMP_SIDE, Real edge = 0, bool behind = true, int lamps = 1) {
            const FieldBuildCounts passage{2, 2, 4, 1};
            const auto add = [&](const HandmadeCell& h, Vec3 lo, Vec3 hi) { cells.push_back(at(h, lo, hi)); };
            const Vec3 lo{corner.x, height, corner.y}, hi = lo + Vec3{wide, 0.2, wide}, half = Real(0.5) * SIDE * Vec3{1, 0, 1};
            const Real thick = height / 5;
            add(diffuse_slab(half + Vec3{0, 0.1, 0}, N, K, PLUS_Y, {0.5, 0.5, 0.5}, SlabParts::BOTH, passage), {-3, -0.2, -3},
                {3, 0, 3});
            if (behind) {
                add(scattering_box(half + Vec3{0, thick, 0}, N, K, 0, {0, 0, 0}), {-3, thick, -3}, {3, 3 * thick, 3});
            }
            for (int k = 0; k < lamps; ++k) {
                const Vec3 aside{2 * wide * static_cast<Real>(k), 0, 0};
                add(bolt::lamp(Real(0.5) * (hi - lo), N, K, MINUS_Y, {edge, edge}, {1 - edge, 1 - edge}, {RADIANCE, RADIANCE, RADIANCE}),
                    lo + aside, hi + aside);
            }
            begin();
        }
        // The world of the cells, the first of them the floor.
        void begin() {
            const FieldBuildCounts passage{2, 2, 4, 1};
            std::vector<const UnifiedCell*> pointers;
            for (const UnifiedCell& c : cells) {
                pointers.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(pointers);
            world = std::make_unique<World>(*carrier, passage, 1, store);
            const Asset& a = world->asset(FLOOR);
            region.cells = {FLOOR};
            region.joined[FLOOR] = 0;
            CellDemand& w = region.demand[FLOOR];
            // The top alone, so that every line is one of it.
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

    // What about `lines` lines lay on the floor, one at least from each of its pieces; `worth`: what one stands for, instead.
    Connections laid(Scene* s, Real lines, std::uint64_t stream, Real worth = 0) {
        GazeCounts g;
        g.look_side = 4;
        g.look_points = 2;
        g.lamp_share = 0.25;
        g.stream = stream;
        const NearLamps lamps(*s->world, s->region, g);
        Real demand = 0;
        for (const LitFace& face : lamps.faces()) {
            demand += face.demand;
        }
        g.source_price = demand / lines;
        std::set<int> met;
        for (std::size_t c = 0; c < s->cells.size(); ++c) {
            if (s->world->source_index().holds(static_cast<int>(c))) {
                met.insert(static_cast<int>(c));
            }
        }
        return connect(*s->world, s->region, lamps, met, g, worth);
    }

    // The light they bring.
    Real found(Scene* s, Real lines, std::uint64_t stream, Real worth = 0) {
        CompensatedSum all;
        for (const Connections::Laid& c : laid(s, lines, stream, worth).laid) {
            all.add(c.flux.x);
        }
        return all.value();
    }

    // The light of the lamp at that height in the mean over streams, and the most that one line of every piece brings.
    void behind_a_region(Real height) {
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
        hold("  the most of one line of every piece", most <= bound + round, most, "at most", bound, round);
    }

    // The same floor where the beams found nearly all demand on one piece: the others have fewer lines, and these bring all of
    // their light.
    void uneven_demand(Real height) {
        Scene s(height);
        const Asset& floor = s.world->asset(FLOOR);
        const EntryGroup& first = floor.entries.in_group[static_cast<std::size_t>(
            floor.entries.in_ref[static_cast<std::size_t>(floor.face_in[PLUS_Y][0])].piece)];
        for (const int i : floor.face_in[PLUS_Y]) {
            const Real w = i >= first.first && i < first.first + first.count ? 1 : 0.01;
            s.region.demand[FLOOR].in[static_cast<std::size_t>(i)] = {w, w, w};
        }
        const Real expected = light_on_floor(height);
        constexpr int RUNS = 8000, SINGLE = 40000;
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
        const Real allowed = STANDARD_ERRORS * error + numerics().check_two_level * expected;
        hold("the demand on one piece of the floor, the others .01 of it: the light", std::abs(mean - expected) <= allowed, mean,
             "expected", expected, allowed);
        const Real bound = 2 * PI * RADIANCE * SIDE * SIDE, round = numerics().check_rows_class_mean * bound;
        hold("  the most of one line of every piece", most <= bound + round, most, "at most", bound, round);
    }

    // Many lines bring the light that few bring: none is lost in a sum. The scatter of few is measured over streams; that of
    // more is at most smaller by the root of their number.
    void many_lines(Real height) {
        constexpr int RUNS = 400;
        constexpr Real FEW = 1e4;
        const Real expected = light_on_floor(height);
        Scene s(height);
        Real sum = 0, squares = 0;
        for (int k = 1; k <= RUNS; ++k) {
            const Real got = found(&s, FEW, static_cast<std::uint64_t>(k));
            sum += got / RUNS;
            squares += got * got / RUNS;
        }
        const Real scatter = std::sqrt(std::max<Real>(0, squares - sum * sum) * RUNS / (RUNS - 1));
        for (const Real lines : {FEW, Real(1e6), Real(1e8)}) {
            const Real got = found(&s, lines, 5);
            const Real allowed = STANDARD_ERRORS * scatter * std::sqrt(FEW / lines) + numerics().check_rows_class_mean * expected;
            hold("  by " + std::to_string(static_cast<long>(lines)) + " lines", std::abs(got - expected) <= allowed, got, "expected",
                 expected, allowed);
        }
    }

    // A lamp whose emitter fills little of its region, .1 wide of 2.1, over a face 3 under it: the lines go to
    // the part that shines, so 2,000 of them scatter by no more than those to a lamp that is all emitter.
    void a_small_emitter() {
        constexpr Real REGION = 2.1, HEIGHT = 3, LINES = 2000;
        constexpr int RUNS = 64;
        Real of_all = 0;
        for (const Real wide : {REGION, Real(0.5), Real(0.1)}) {
            const Real edge = (1 - wide / REGION) / 2;
            Scene s(HEIGHT, {-REGION / 2, -REGION / 2}, REGION, edge, false);
            Real sum = 0, squares = 0;
            for (int k = 1; k <= RUNS; ++k) {
                const Real all = found(&s, LINES, static_cast<std::uint64_t>(k)) / (wide * wide);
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

    // A lamp close over the floor that shines up, and one far off that shines down: all light is of the second, and nothing
    // says so beforehand. Each has lines of its own, so the first takes none from the second: the light is right, and scatters as
    // it does without the first, which is as strong as a hundredth of its width allows, so that it throws next to no shadow.
    void a_far_lamp() {
        constexpr Real WIDE = 0.4, LOW = 0.05, SMALL = 0.01;
        constexpr Vec3 FAR{12, 8, 0};
        constexpr int M = 200, RUNS = 4000;
        Real light = 0;
        for (int k = 0; k < M * M; ++k) {
            const Vec2 u{(k % M + Real(0.5)) / M, (k / M + Real(0.5)) / M};
            light += PI * RADIANCE * WIDE * WIDE * share_down({FAR.x + WIDE * u.x, FAR.y, FAR.z + WIDE * u.y}) / (M * M);
        }
        Real worth = 0, alone = 0;
        for (const bool both : {false, true}) {
            Scene s;
            const auto add = [&](HandmadeCell h, Vec3 lo, Vec3 hi) { s.cells.push_back(at(std::move(h), lo, hi)); };
            add(diffuse_slab({SIDE / 2, 0.1, SIDE / 2}, N, K, PLUS_Y, {0.5, 0.5, 0.5}, SlabParts::BOTH, {2, 2, 4, 1}), {-3, -0.2, -3}, {3, 0, 3});
            const auto put = [&](int face, Vec3 lo, Real share) {
                const Vec3 half = share / 2 * Vec3{WIDE, WIDE / 2, WIDE};
                const Real radiance = RADIANCE / (share * share);
                add(bolt::lamp(half, N, K, face, {0, 0}, {1, 1}, {radiance, radiance, radiance}), lo, lo + Real(2) * half);
            };
            put(MINUS_Y, FAR, 1);
            if (both) {
                put(PLUS_Y, {0, LOW, 0}, SMALL);
            }
            s.begin();
            worth = both ? worth : laid(&s, 100, 1).lamps.line_worth;
            Real sum = 0, squares = 0;
            for (int k = 1; k <= RUNS; ++k) {
                const Real all = found(&s, 100, static_cast<std::uint64_t>(k), worth);
                sum += all / RUNS;
                squares += all * all / RUNS;
            }
            const Real scatter = std::sqrt(std::max<Real>(0, squares - sum * sum)), error = scatter / std::sqrt(Real(RUNS));
            hold(both ? "a far lamp beside a near one that gives nothing: the light" : "a far lamp: the light",
                 std::abs(sum - light) <= STANDARD_ERRORS * error, sum, "expected", light, STANDARD_ERRORS * error);
            alone = both ? alone : scatter;
            if (both) {
                hold("  its scatter over that without the near one", scatter <= Real(1.1) * alone, scatter / alone, "at most", Real(1.1), 0);
            }
        }
    }
}  // namespace

int main() {
    a_far_lamp();
    behind_a_region(0.5);
    many_lines(0.5);
    behind_a_region(0.05);
    behind_a_region(0.005);
    uneven_demand(0.05);
    a_small_emitter();
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
