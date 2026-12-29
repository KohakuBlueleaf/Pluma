// Check: a lamp's straight light through a cell to a face that takes what comes through in the field (docs/gaze.md 7). A
// matt floor, a lamp beside it, and a box over the floor in the lamp's way whose cell is in the solve. By in-entry of the
// floor, in the mean over streams: under an empty box the light is that of the floor without the box; under a box that
// absorbs it is that of the floor whose entries send lines through the box, and in all that of a quadrature. So none of it
// is missing, and nothing of the lamp's light on the box's faces goes on to the floor as well. Arguments: none.
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/drive.hpp"
#include "bolt/backend/gaze/look.hpp"
#include "bolt/backend/gaze/sources.hpp"
#include "bolt/backend/gaze/world.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/handmade/diffuse_slab.hpp"
#include "bolt/frontend/handmade/lamp.hpp"
#include "bolt/frontend/handmade/scattering_box.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, K = 4, PLUS_Y = 3, MINUS_Y = 2, FLOOR = 0, LAMP = 1, BOX = 2, STREAMS = 300;
    constexpr Real STANDARD_ERRORS = 5, RADIANCE = 2;

    int failures = 0;

    void hold(const char* what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-78s %.6g  expected %.6g  allowed %.1e%s\n", what, double(got), double(expected), double(allowed),
                    good ? "" : "  FAILED");
    }

    enum class Way { NO_BOX, FIELD, LINES };

    struct World1 {
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;

        World1(bool box, Real extinction) {
            const FieldBuildCounts passage{2, 2, 4, 1};
            const auto add = [&](HandmadeCell h, Vec3 lo, Vec3 hi) {
                h.cell.placement.origin = Real(0.5) * (lo + hi);
                cells.push_back(std::move(h.cell));
            };
            add(diffuse_slab({2, 0.1, 2}, N, K, PLUS_Y, {0.5, 0.5, 0.5}, SlabParts::BOTH, passage), {-2, -0.2, -2}, {2, 0, 2});
            add(bolt::lamp({0.25, 0.1, 0.25}, N, K, MINUS_Y, {0, 0}, {1, 1}, {RADIANCE, RADIANCE, RADIANCE}), {1.5, 1.6, -0.25},
                {2, 1.8, 0.25});
            if (box) {
                add(scattering_box({0.5, 0.5, 0.5}, N, K, extinction, {0, 0, 0}), {-0.4, 0.2, -0.5}, {0.6, 1.2, 0.5});
            }
            std::vector<const UnifiedCell*> all;
            for (const UnifiedCell& cell : cells) {
                all.push_back(&cell);
            }
            carrier = std::make_unique<Carrier>(all);
            world = std::make_unique<World>(*carrier, passage, 1, store);
        }
    };

    // By in-entry of the floor's top the mean over the streams of what arrives, and its standard error.
    struct Arrives {
        std::vector<Real> mean, error;
        Real all = 0, all_error = 0, by_field = 0;
    };

    Arrives on_floor(Way way, Real extinction) {
        World1 w(way != Way::NO_BOX, extinction);
        World& world = *w.world;
        GazeCounts g;
        g.look_side = 4;
        g.look_points = 2;
        g.lamp_share = 0.25;
        g.source_price = 0.02;
        g.max_tries = 64;
        g.line_steps = 64;
        g.branch_target = 1e-3;
        g.max_waves = 1000;
        g.history = true;
        g.line_price = way == Way::LINES ? 0.02 : 1e6;
        const std::vector<int>& top = world.asset(FLOOR).face_in[PLUS_Y];
        std::vector<Real> sum(top.size()), squares(top.size());
        Arrives out;
        Real whole = 0, whole_squares = 0;
        for (int stream = 1; stream <= STREAMS; ++stream) {
            g.stream = static_cast<std::uint64_t>(stream);
            gaze::Region region;
            region.cells = {FLOOR};
            if (way != Way::NO_BOX) {
                region.cells.push_back(BOX);
            }
            for (const int c : region.cells) {
                const Asset& a = world.asset(c);
                region.joined[c] = 0;
                CellDemand& d = region.demand[c];
                d.in.assign(a.entries.in_ref.size(), {});
                d.out.assign(a.entries.out_ref.size(), {1, 1, 1});
                d.through = d.out;
                for (std::size_t f = 0; f < a.face_in.size(); ++f) {
                    if (c == FLOOR && f != PLUS_Y) {
                        continue;
                    }
                    const Face face{c, static_cast<int>(f)};
                    region.asked.insert(face);
                    std::vector<Port> in;
                    std::vector<Real> demand;
                    for (const int i : a.face_in[f]) {
                        d.in[static_cast<std::size_t>(i)] = {1, 1, 1};
                        in.push_back({c, i});
                        demand.push_back(a.entries.in_measure[static_cast<std::size_t>(i)]);
                    }
                    for (Relation& r : look_out(world, face, in, demand, g, nullptr)) {
                        out.by_field += r.by == Through::FIELD && c == FLOOR ? 1 : 0;
                        region.relations[r.in] = std::move(r);
                    }
                }
            }
            const Sources sources = find_sources(world, region, g);
            const Light light = drive(world, region, sources, g);
            const CellLight& floor = light.cells.at(FLOOR);
            Real all = 0;
            for (std::size_t k = 0; k < top.size(); ++k) {
                const Real x = floor.in[static_cast<std::size_t>(top[k])].x;
                sum[k] += x;
                squares[k] += x * x;
                all += x;
            }
            whole += all;
            whole_squares += all * all;
        }
        const auto error = [](Real of, Real of_squares) {
            const Real mean = of / STREAMS;
            return std::sqrt(std::max<Real>(0, of_squares / STREAMS - mean * mean) / (STREAMS - 1));
        };
        for (std::size_t k = 0; k < sum.size(); ++k) {
            out.mean.push_back(sum[k] / STREAMS);
            out.error.push_back(error(sum[k], squares[k]));
        }
        out.all = whole / STREAMS;
        out.all_error = error(whole, whole_squares);
        out.by_field /= STREAMS;
        return out;
    }

    void same(const char* what, const Arrives& got, const Arrives& expected) {
        const Real joined = std::hypot(got.all_error, expected.all_error);
        std::printf("%s: %.0f entries of the floor in the field\n", what, double(got.by_field));
        hold("  the light on the floor", got.all, expected.all, 4 * joined);
        Real worst = 0, apart = 0;
        for (std::size_t k = 0; k < got.mean.size(); ++k) {
            const Real difference = std::abs(got.mean[k] - expected.mean[k]), se = std::hypot(got.error[k], expected.error[k]);
            worst = std::max(worst, se > 0 ? difference / se : difference > 0 ? Real(1e6) : Real(0));
            apart += difference;
        }
        hold("  by in-entry: the largest difference, in standard errors", worst, 0, STANDARD_ERRORS);
        hold("  by in-entry: all differences over the light", apart / expected.all, 0, Real(0.02));
    }
    // The light on the floor by the lamp's points and the floor's, less what the box takes on the way.
    Real by_quadrature(Real extinction) {
        constexpr int ON_FLOOR = 80, ON_LAMP = 12;
        Real sum = 0;
#pragma omp parallel for reduction(+ : sum)
        for (int k = 0; k < ON_FLOOR * ON_FLOOR; ++k) {
            const Vec3 x{4 * (k % ON_FLOOR + Real(0.5)) / ON_FLOOR - 2, 0, 4 * (k / ON_FLOOR + Real(0.5)) / ON_FLOOR - 2};
            for (int l = 0; l < ON_LAMP * ON_LAMP; ++l) {
                const Vec3 to = Vec3{Real(1.5) + Real(0.5) * (l % ON_LAMP + Real(0.5)) / ON_LAMP, 1.6,
                                     Real(0.5) * (l / ON_LAMP + Real(0.5)) / ON_LAMP - Real(0.25)} - x;
                // The part of the way within the box.
                Real from = 0, until = 1;
                const Real lo[3] = {-0.4, 0.2, -0.5}, hi[3] = {0.6, 1.2, 0.5}, at[3] = {x.x, x.y, x.z}, d[3] = {to.x, to.y, to.z};
                for (int a = 0; a < 3; ++a) {
                    const Real one = d[a] != 0 ? (lo[a] - at[a]) / d[a] : at[a] > lo[a] ? Real(-1e9) : Real(1e9),
                               two = d[a] != 0 ? (hi[a] - at[a]) / d[a] : at[a] < hi[a] ? Real(1e9) : Real(-1e9);
                    from = std::max(from, std::min(one, two));
                    until = std::min(until, std::max(one, two));
                }
                const Real square = dot(to, to), way = std::max<Real>(0, until - from) * std::sqrt(square);
                sum += RADIANCE * to.y * to.y / (square * square) * std::exp(-extinction * way);
            }
        }
        return sum * 16 / (ON_FLOOR * ON_FLOOR) * Real(0.25) / (ON_LAMP * ON_LAMP);
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    same("under an empty box, against no box", on_floor(Way::FIELD, 0), on_floor(Way::NO_BOX, 0));
    const Arrives dimmed = on_floor(Way::FIELD, 1);
    same("under a box that absorbs, against lines through it", dimmed, on_floor(Way::LINES, 1));
    const Real expected = by_quadrature(1);
    std::printf("the same against a quadrature (%.6g without the box)\n", double(by_quadrature(0)));
    hold("  the light on the floor", dimmed.all, expected, STANDARD_ERRORS * dimmed.all_error + Real(1e-3) * expected);
    std::printf(failures == 0 ? "PASS\n" : "%d FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}
