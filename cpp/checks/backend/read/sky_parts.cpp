// The draws of the sky by parts of its directions (docs/implementation/solve.md 6.6). (a) The parts are the source's own law
// cut up: their shares add to 1, a draw in a part lies in it, and share times density is the density of the whole, which
// is also what the parts give for a direction by itself.
// (b) An event under a roof with a hole, in a room and open at the sides: whatever a solve said of where the sky stands open, the mean of the draws is
// that of the law alone, and where it is said rightly one draw scatters less. (c) Where nothing was seen the draws are
// the law's to the bit.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <vector>

#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/backend/read/connect.hpp"
#include "bolt/backend/read/front/lamps/sky_seen.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/core/sum.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int FLOOR = 0, WIDTH = 64, HEIGHT = 32, DRAWS = 100000, EVENTS = 40000, SKY = 16, LOOKS = 16, BATCHES = 40;
    constexpr Real STANDARD_ERRORS = 4, CLOSE = 1e-9, GAP = 0.05, ROOF = 2, HALF = 3, HOLE = 0.4, GLOW = 40, FAR = 100;
    int failed = 0;

    void say(const char* what, bool good) {
        std::printf("  %s: %s\n", what, good ? "good" : "NOT GOOD");
        failed += good ? 0 : 1;
    }

    class Nothing final : public Receiver {
        void add(const Unknown&, Colour) override {}
    };

    void box(Scene* s, Vec3 lo, Vec3 hi, Real gap) {
        const Vec3 top{hi.x, hi.y + gap, hi.z};
        s->regions.push_back(
            {"box", Real(0.5) * (lo + top), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (top - lo)});
        const int faces[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
        for (const auto& f : faces) {
            for (const std::array<int, 3>& t : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
                Triangle triangle;
                triangle.mesh = static_cast<int>(s->regions.size());
                for (std::size_t c = 0; c < 3; ++c) {
                    const int k = f[t[c]];
                    triangle.p[c] = {k & 1 ? hi.x : lo.x, k & 2 ? hi.y : lo.y, k & 4 ? hi.z : lo.z};
                }
                s->triangles.push_back(triangle);
            }
        }
    }

    // A floor, and four boards over it that leave a hole in the middle, with walls or open at the sides; an uneven sky
    // with a bright spot, or a constant one.
    std::vector<UnifiedCell> cells_of(bool constant, bool walls) {
        auto scene = std::make_shared<Scene>();
        scene->name = "roof";
        scene->camera.width = scene->camera.height = 1;
        scene->materials.resize(1);
        scene->materials[0].rho = {0.8, 0.8, 0.8};
        box(scene.get(), {-HALF, -0.1, -HALF}, {HALF, 0, HALF}, GAP);
        box(scene.get(), {-HALF, ROOF, -HALF}, {-HOLE, ROOF + GAP, HALF}, 0);
        box(scene.get(), {HOLE, ROOF, -HALF}, {HALF, ROOF + GAP, HALF}, 0);
        box(scene.get(), {-HOLE, ROOF, -HALF}, {HOLE, ROOF + GAP, -HOLE}, 0);
        box(scene.get(), {-HOLE, ROOF, HOLE}, {HOLE, ROOF + GAP, HALF}, 0);
        if (walls) {
            box(scene.get(), {-HALF - 1, GAP, -HALF}, {-HALF, ROOF, HALF}, 0);
            box(scene.get(), {HALF, GAP, -HALF}, {HALF + 1, ROOF, HALF}, 0);
            box(scene.get(), {-HALF, GAP, -HALF - 1}, {HALF, ROOF, -HALF}, 0);
            box(scene.get(), {-HALF, GAP, HALF}, {HALF, ROOF, HALF + 1}, 0);
        }
        if (constant) {
            scene->environment = {0.4, 0.6, 0.9};
        } else {
            scene->sky.width = WIDTH;
            scene->sky.height = HEIGHT;
            for (int j = 0; j < HEIGHT; ++j) {
                for (int i = 0; i < WIDTH; ++i) {
                    const Real base = Real(1) + Real(0.5) * std::sin(Real(i)) + (j == 9 && i == 11 ? GLOW : Real(0));
                    scene->sky.rgb.insert(scene->sky.rgb.end(), {base, j < HEIGHT / 2 ? base : Real(0.2), Real(0.7)});
                }
            }
        }
        return unified_scene(scene, 8, 4, {}, {}).cells;
    }

    void parts(const UnifiedCell& sky, int rows) {
        const BroadParts p = sky.source.toward_broad_parts(rows);
        std::printf("asked for %d rows, %d x %d parts\n", rows, p.rows, p.columns);
        CompensatedSum share, angle;
        for (std::size_t k = 0; k < p.share.size(); ++k) {
            share += p.share[k];
            angle += p.solid_angle[k];
        }
        std::mt19937 draw(3);
        std::uniform_real_distribution<Real> number(0, 1);
        const Vec3 x{0.3, 0.2, -0.1};
        Nothing nothing;
        int outside = 0;
        Real off = 0;
        for (int i = 0; i < DRAWS; ++i) {
            const int k = std::min(static_cast<int>(number(draw) * p.share.size()), static_cast<int>(p.share.size()) - 1);
            const SourceToward t = p.toward(x, k, {number(draw), number(draw)});
            const Vec3 d = normalize(t.point - x);
            outside += p.of(d) == k ? 0 : 1;
            Line line;
            line.start = Line::Start::INSIDE;
            line.carries = Line::Carries::RADIANCE;
            line.weight = {1, 1, 1};
            line.origin = x;
            line.direction = d;
            const Answer a = sky.rays.answer(line, nothing);
            off = std::max({off, std::abs(p.share[static_cast<std::size_t>(k)] * t.density / a.density - 1),
                            std::abs(t.radiance.x - a.radiance.x)});
            // The same direction asked for by itself.
            const SourceToward s = p.along(x, d);
            off = std::max({off, std::abs(s.density / a.density - 1), std::abs(s.radiance.x - a.radiance.x),
                            length(s.point - t.point) / length(t.point - x)});
        }
        std::printf("  shares %.12f, solid angle over the sphere's %.12f; %d of %d draws outside their part; off by at most %.1e\n",
                    static_cast<double>(share.value()), static_cast<double>(angle.value() / (4 * PI)), outside, DRAWS,
                    static_cast<double>(off));
        // A direction on the border of two pixels may be found in either.
        say("the parts are the law cut up", std::abs(share.value() - 1) < CLOSE && std::abs(angle.value() / (4 * PI) - 1) < CLOSE &&
                                                outside == 0 && off < CLOSE);
    }

    struct Mean {
        Real mean = 0, error = 0, scatter = 0, scatter_error = 0, open = 0;
        long walked = 0, blocked = 0;
    };

    Mean mean_of(const Carrier& carrier, const front::SkySeen* seen, Vec3 at) {
        const UnifiedCell& floor = carrier.cell(FLOOR);
        Line line;
        line.start = Line::Start::INSIDE;
        line.carries = Line::Carries::RADIANCE;
        line.weight = {1, 1, 1};
        line.origin = floor.placement.to_local(at + Vec3{0, GAP / 2, 0});
        line.direction = floor.placement.to_local_direction({0, -1, 0});
        Nothing nothing;
        const Answer event = floor.rays.answer(line, nothing);
        const Connector connector(carrier, seen);
        std::size_t k = 0;
        while (!connector.parts(k, false).broad) {
            ++k;
        }
        ReadStats stats;
        CompensatedSum sum, squares;
        std::array<Real, BATCHES> batch_sum{}, batch_squares{};
        for (int i = 0; i < EVENTS; ++i) {
            const auto number = [&](std::uint64_t what) { return keyed_uniform(1, static_cast<std::uint64_t>(i), 7, what); };
            const Colour light = connector.broad(FLOOR, event, floor.placement.to_world(event.point), {1, 1, 1},
                                                 static_cast<std::uint64_t>(i), k, {number(1), number(2)}, SKY, &stats);
            sum += light.x + light.y + light.z;
            squares += (light.x + light.y + light.z) * (light.x + light.y + light.z);
            batch_sum[static_cast<std::size_t>(i % BATCHES)] += light.x + light.y + light.z;
            batch_squares[static_cast<std::size_t>(i % BATCHES)] += (light.x + light.y + light.z) * (light.x + light.y + light.z);
        }
        Mean out;
        out.mean = sum.value() / EVENTS;
        out.scatter = std::sqrt(std::max<Real>(0, squares.value() / EVENTS - out.mean * out.mean));
        out.error = out.scatter / std::sqrt(static_cast<Real>(EVENTS));
        // Its own error from the batches.
        Real of_scatter = 0;
        for (std::size_t b = 0; b < batch_sum.size(); ++b) {
            const Real n = static_cast<Real>(EVENTS / BATCHES), mean = batch_sum[b] / n;
            const Real one = std::sqrt(std::max<Real>(0, batch_squares[b] / n - mean * mean));
            of_scatter += (one - out.scatter) * (one - out.scatter);
        }
        out.scatter_error = std::sqrt(of_scatter / (BATCHES * (BATCHES - 1)));
        front::SkySeen::Chances chances;
        const Vec3 normal = floor.placement.to_world_direction(event.visibility.geometric_normal);
        if (seen != nullptr && seen->chances(FLOOR, floor.placement.to_world(event.point), normal, SKY, &chances)) {
            out.open = chances.open;
        }
        out.walked = stats.broad_walks;
        out.blocked = stats.broad_blocked;
        return out;
    }
}  // namespace

int main() {
    for (const auto& [constant, walls] : {std::pair{false, false}, {true, false}, {false, true}, {true, true}}) {
        const std::vector<UnifiedCell> made = cells_of(constant, walls);
        const auto sky = std::find_if(made.begin(), made.end(), [](const UnifiedCell& c) { return static_cast<bool>(c.source.toward_broad); });
        if (sky == made.end() || !sky->source.toward_broad_parts) {
            std::printf("the sky has no parts: NOT GOOD\n");
            return 1;
        }
        std::printf("%s sky, %s\n", constant ? "a constant" : "an uneven", walls ? "walls" : "open at the sides");
        for (const int rows : {1, 5, 16, 1000}) {
            if (!walls && (!constant || rows < 1000)) {
                parts(*sky, rows);
            }
        }
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& cell : made) {
            cells.push_back(&cell);
        }
        const Carrier carrier(cells);
        const AssembledScene scene = assemble(made, 8, 8, 1);
        // What the looks of a solve tell: from places all over each piece of the floor's cell, which directions are free.
        const front::SkySeen right(carrier, scene.cell_entries, LOOKS, [&](int cell) {
            std::vector<front::SkySeen::Open> out;
            const UnifiedCell& c = carrier.cell(cell);
            const CellEntries& entries = scene.cell_entries[static_cast<std::size_t>(cell)];
            const int empty = static_cast<int>(sky - made.begin());
            for (std::size_t p = 0; p < entries.pieces.size(); ++p) {
                const FaceGeometry& face = c.geometry.faces[static_cast<std::size_t>(entries.pieces[p].face)];
                Vec2 middle{};
                Real corners = 0;
                for (const auto& polygon : entries.pieces[p].polygons) {
                    for (const Vec2 v : polygon) {
                        middle = {middle.x + v.x, middle.y + v.y};
                        corners += 1;
                    }
                }
                for (int k = 0; k < LOOKS * LOOKS; ++k) {
                    // Between the middle and a corner in turn, evenly by area.
                    const auto& around = entries.pieces[p].polygons.front();
                    const Vec2 corner = around[static_cast<std::size_t>(k) % around.size()];
                    const Real part = std::sqrt((static_cast<Real>(k * 7 % (LOOKS * LOOKS)) + Real(0.5)) / (LOOKS * LOOKS));
                    const Vec2 st{(1 - part) * middle.x / corners + part * corner.x, (1 - part) * middle.y / corners + part * corner.y};
                    const Vec2 u{(static_cast<Real>(k % LOOKS) + Real(0.5)) / LOOKS, (static_cast<Real>(k / LOOKS) + Real(0.5)) / LOOKS};
                    const Vec3 d = face_square_direction(face.frame(), u, true);
                    const Vec3 way = c.placement.to_world_direction(d), from = c.placement.to_world(face.point(st));
                    const Colour through = general_transmittance(carrier, cell, from, from + FAR * way, empty, 1);
                    if (through.x > 0) {
                        out.push_back({static_cast<int>(p), way, entries.pieces[p].area * PI / (LOOKS * LOOKS)});
                    }
                }
            }
            return out;
        });
        const front::SkySeen wrong(carrier, scene.cell_entries, 16, [&](int cell) {
            std::vector<front::SkySeen::Open> out;
            for (std::size_t p = 0; p < scene.cell_entries[static_cast<std::size_t>(cell)].pieces.size(); ++p) {
                out.push_back({static_cast<int>(p), normalize(Vec3{1, 0.4, 0.2}), 1});
            }
            return out;
        });
        const front::SkySeen none(carrier, scene.cell_entries, 16, [](int) { return std::vector<front::SkySeen::Open>{}; });
        for (const Vec3 at : {Vec3{0.1, 0, 0.1}, Vec3{1.3, 0, 0.7}, Vec3{-2.4, 0, 0.2}}) {
            const Mean law = mean_of(carrier, nullptr, at), by = mean_of(carrier, &right, at),
                       misled = mean_of(carrier, &wrong, at), same = mean_of(carrier, &none, at);
            std::printf("at (%.1f %.1f): the law alone %.5f +- %.5f, scatter of an event %.2f, %.1f %% blocked\n", static_cast<double>(at.x),
                        static_cast<double>(at.z), static_cast<double>(law.mean), static_cast<double>(law.error),
                        static_cast<double>(law.scatter / law.mean), 100.0 * static_cast<double>(law.blocked) / static_cast<double>(law.walked));
            for (const auto& [name, m] : {std::pair{"by the looks", by}, {"misled", misled}}) {
                std::printf("  %-13s %.5f +- %.5f, scatter of an event %.2f, %.1f %% blocked; open %.2f, scatter over the law's %.3f +- %.3f\n", name, static_cast<double>(m.mean),
                            static_cast<double>(m.error), static_cast<double>(m.scatter / m.mean),
                            100.0 * static_cast<double>(m.blocked) / static_cast<double>(m.walked), static_cast<double>(m.open),
                            static_cast<double>(m.scatter / law.scatter),
                            static_cast<double>(m.scatter / law.scatter * std::hypot(m.scatter_error / m.scatter, law.scatter_error / law.scatter)));
                say("the mean is the law's", std::abs(m.mean - law.mean) <= STANDARD_ERRORS * std::sqrt(m.error * m.error + law.error * law.error));
            }
            say("told rightly it scatters less", by.scatter < law.scatter);
            say("nothing seen, nothing changed", same.mean == law.mean && same.error == law.error);
        }
    }
    std::printf(failed ? "%d NOT GOOD\n" : "all good\n", failed);
    return failed ? 1 : 0;
}
