// The reading of C (docs/read_halves.md; front::Scattered) at events on a matt and on a rough metal sheet that a record gives
// even light: by the row of a matt side it is the albedo over pi of the irradiance; on a side of squares the cell's question
// and its row are two readings of the same light, and agree; twice the light is twice the answer. A row that names an open
// state is refused and the question answers past it; a cell without a record refuses both. On a round tube of rough metal
// under even light every question has the light times its law, beside the horizon too, where some of the nodes that a
// direction is joined from face no patch; a law toward the back of a sheet, which no patch faces, has no answer.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <optional>
#include <vector>

#include "../../../src/frontend/formula/formula_patches.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/read/front/scattered.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int SIDE = 9;
    constexpr Real LIGHT = 3, ALBEDO = 0.6;
    int failed = 0;

    void hold(const char* what, bool good, Real value) {
        std::printf("  %-78s %.4g  %s\n", what, static_cast<double>(value), good ? "good" : "NOT GOOD");
        failed += good ? 0 : 1;
    }

    std::shared_ptr<Scene> sheet(bool metal) {
        auto s = std::make_shared<Scene>();
        s->name = "sheet";
        s->camera.width = s->camera.height = 1;
        Material m;
        m.rho = {ALBEDO, ALBEDO, ALBEDO};
        if (metal) {
            m.gltf = true;
            m.metallic = 1;
            m.roughness = 0.6;
        }
        s->materials.push_back(m);
        s->regions.push_back({"sheet", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, 0.1, 1}});
        const Vec3 a{-1, 0, -1}, b{-1, 0, 1}, c{1, 0, 1}, d{1, 0, -1};
        for (const auto& t : {std::array<Vec3, 3>{a, b, c}, {a, c, d}}) {
            Triangle triangle;
            triangle.p = t;
            s->triangles.push_back(triangle);
        }
        return s;
    }

    // Keeps the cell's question, and lets it write its row all the same.
    struct Notes final : Receiver {
        std::vector<front::Weight> row;
        std::vector<WideTerm> law;
        front::Scattered::Question question;
        void add(const Unknown& u, Colour w) override { row.push_back(front::Weight::of(u, w)); }
        bool project(int chart, Vec3 x, Vec3 away, Colour carried, std::span<const WideTerm> terms) override {
            law.assign(terms.begin(), terms.end());
            question = {0, chart, x, away, carried, {}};
            return false;
        }
    };
    constexpr int FACETS = 48;
    constexpr Real RADIUS = 0.06, HALF = 0.7;
    const Vec3 MIDDLE{0.22, 0.1, 0.27};

    std::shared_ptr<Scene> tube() {
        std::shared_ptr<Scene> s = sheet(true);
        s->name = "tube";
        s->triangles.clear();
        s->regions[0].half = {1, 1, 1};
        const auto on = [](int k, Real y) {
            const Real t = 2 * PI * static_cast<Real>(k % FACETS) / FACETS;
            return MIDDLE + Vec3{RADIUS * std::sin(t), y, RADIUS * std::cos(t)};
        };
        for (int k = 0; k < FACETS; ++k) {
            for (const auto& t : {std::array<Vec3, 3>{on(k, -HALF), on(k + 1, -HALF), on(k + 1, HALF)},
                                  std::array<Vec3, 3>{on(k, -HALF), on(k + 1, HALF), on(k, HALF)}}) {
                Triangle triangle;
                triangle.p = t;
                s->triangles.push_back(triangle);
            }
        }
        return s;
    }

    void round_body() {
        std::printf("a rough metal tube\n");
        const std::shared_ptr<Scene> scene = tube();
        const UnifiedScene made = unified_scene(scene, 8, 4, {}, {});
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : made.cells) {
            cells.push_back(&c);
        }
        const Carrier bare(cells);
        gaze::AssetStore store;
        gaze::World world(bare, {4, 4, 16, 1}, 1, store);
        const gaze::Asset& asset = world.asset(0);
        const UnifiedCell& cell = asset.bound;
        cells[0] = &cell;
        const Carrier carrier(cells);
        const std::vector<Piece> pieces = own_scene(*scene).cells[0];
        const detail::PatchSet set(*scene, pieces, cell.placement.origin, cell.geometry, asset.entries, nullptr, false);
        front::Complement light;
        light.cells.resize(static_cast<std::size_t>(carrier.count()));
        light.cells[0].given = true;
        light.cells[0].arriving.assign(static_cast<std::size_t>(set.arriving_count()), {LIGHT, LIGHT, LIGHT});
        light.cells[0].slopes.assign(2 * static_cast<std::size_t>(set.arriving_count()), {});
        light.cells[0].leaving.assign(static_cast<std::size_t>(set.leaving_count()), {});
        const front::Scattered c(carrier, light);
        ReadStats stats;
        const Real even = static_cast<Real>(set.square_count()) / PI * LIGHT;
        long asked = 0, none = 0;
        Real off = 0;
        for (int i = 0; i < SIDE * SIDE; ++i) {
            Line line;
            line.start = Line::Start::INSIDE;
            line.carries = Line::Carries::RADIANCE;
            line.weight = {1, 1, 1};
            line.direction = normalize(Vec3{0.2, -0.3, -1});
            const Real across = Real(0.96) * RADIUS * (2 * (i % SIDE + Real(0.5)) / SIDE - 1),
                       up = Real(0.8) * HALF * (2 * (i / SIDE + Real(0.5)) / SIDE - 1);
            line.origin = MIDDLE + Vec3{across, up, 0} - Real(0.2) * line.direction;
            Notes notes;
            const Answer a = cell.rays.answer(line, notes);
            if (a.kind != Answer::Kind::EVENT || notes.law.empty()) {
                continue;
            }
            ++asked;
            front::Scattered::Question q = notes.question;
            q.law = notes.law;
            Colour got{};
            if (!c.answer(q, &got, stats)) {
                ++none;
                continue;
            }
            Real whole = 0;
            for (const WideTerm& t : notes.law) {
                whole += t.weight.x;
            }
            off = std::max(off, std::abs(got.x / (q.carried.x * whole * even) - 1));
        }
        hold("the case: events that put a question", asked > SIDE * SIDE / 2, static_cast<Real>(asked));
        hold("events without an answer", none == 0, static_cast<Real>(none));
        hold("the answer over the law's whole times the light, less 1, at the most", off <= numerics().check_two_level, off);
    }
}  // namespace

int main() {
    const Real round = numerics().check_two_level;
    for (const bool metal : {false, true}) {
        std::printf(metal ? "a rough metal sheet\n" : "a matt sheet\n");
        const std::shared_ptr<Scene> scene = sheet(metal);
        const UnifiedScene made = unified_scene(scene, 8, 4, {}, {});
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : made.cells) {
            cells.push_back(&c);
        }
        const Carrier bare(cells);
        gaze::AssetStore store;
        gaze::World world(bare, {4, 4, 16, 1}, 1, store);
        const gaze::Asset& asset = world.asset(0);
        const UnifiedCell& cell = asset.bound;
        cells[0] = &cell;
        const Carrier carrier(cells);
        // How many states the cell has.
        std::vector<Piece> pieces = own_scene(*scene).cells[0];
        for (Piece& p : pieces) {
            for (Vec3& v : p.p) {
                v = v - cell.placement.origin;
            }
        }
        const detail::PatchSet set(*scene, pieces, cell.placement.origin, cell.geometry, asset.entries, nullptr, false);
        const auto arriving = static_cast<std::size_t>(set.arriving_count()), leaving = static_cast<std::size_t>(set.leaving_count());
        // The events on a lattice of points, seen aslant, with what the cell writes for each.
        std::vector<Notes> events(SIDE * SIDE);
        std::vector<Vec3> points;
        std::size_t asked = 0;
        const std::vector<std::string> names = cell.callbacks.product_names();
        const auto named = [&](const Unknown& u, const char* name) {
            return u.set.kind == SetKind::PRODUCT && names[static_cast<std::size_t>(u.set.index)] == name;
        };
        bool squares = false;
        for (int i = 0; i < SIDE * SIDE; ++i) {
            Line line;
            line.start = Line::Start::INSIDE;
            line.carries = Line::Carries::RADIANCE;
            line.weight = {1, 1, 1};
            line.direction = normalize(cell.placement.to_local_direction({0.3, -1, 0.1}));
            const Vec3 on{Real(1.6) * (i % SIDE) / (SIDE - 1) - Real(0.8), 0, Real(1.6) * (i / SIDE) / (SIDE - 1) - Real(0.8)};
            line.origin = cell.placement.to_local(on) - Real(0.05) * line.direction;
            const Answer a = cell.rays.answer(line, events[static_cast<std::size_t>(i)]);
            points.push_back(a.point);
            squares = a.flight_directional_row;
            asked += events[static_cast<std::size_t>(i)].law.empty() ? 0 : 1;
        }
        hold("the case: a side of squares, or not", squares == metal, squares);
        hold("events that put a question", asked == (metal ? events.size() : 0), static_cast<Real>(asked));
        // Every state of the cell holds the same light.
        const auto record = [&](Real light) {
            front::Complement c;
            c.cells.resize(static_cast<std::size_t>(carrier.count()));
            c.cells[0].given = true;
            c.cells[0].arriving.assign(arriving, {light, light, light});
            c.cells[0].slopes.assign(2 * arriving, {});
            c.cells[0].leaving.assign(leaving, {light, light, light});
            return c;
        };
        const front::Complement once = record(LIGHT), twice = record(2 * LIGHT);
        const front::Scattered c(carrier, once), more(carrier, twice);
        ReadStats stats;
        const auto ask = [&](const front::Scattered& of, std::size_t i) {
            front::Scattered::Question q = events[i].question;
            q.law = events[i].law;
            Colour light{};
            return of.answer(q, &light, stats) ? std::optional(light.x) : std::nullopt;
        };
        const auto read = [&](const front::Scattered& of, std::size_t i) {
            Colour light{};
            return of.read(0, events[i].row, points[i], squares, &light, stats) ? std::optional(light.x) : std::nullopt;
        };
        long none = 0;
        Real off = 0, apart = 0, doubled = 0;
        for (std::size_t i = 0; i < events.size(); ++i) {
            const auto row = read(c, i), row2 = read(more, i);
            const auto put = metal ? ask(c, i) : row;
            if (!row || !row2 || !put) {
                ++none;
                continue;
            }
            off = std::max(off, metal ? Real(0) : std::abs(*row / (ALBEDO / PI * LIGHT) - 1));
            apart = std::max(apart, std::abs(*put / *row - 1));
            doubled = std::max(doubled, std::abs(*row2 / *row - 2));
        }
        hold("events without an answer", none == 0, static_cast<Real>(none));
        hold(metal ? "the question's answer over the row's, less 1, at the most" : "over the albedo over pi of the light, less 1, at the most",
             metal ? apart <= round : off <= round, metal ? apart : off);
        hold("twice the light over once, less 2, at the most", doubled <= round, doubled);

        // A law that asks for a direction behind the sheet too.
        if (metal) {
            front::Scattered::Question q = events[0].question;
            std::vector<WideTerm> behind = events[0].law;
            behind.push_back({-1.0 * behind.front().direction, {LIGHT, LIGHT, LIGHT}});
            q.law = behind;
            Colour light{};
            bool unfaced = false;
            const bool answered = c.answer(q, &light, stats, &unfaced);
            hold("a direction no patch faces: no answer, and counted", !answered && unfaced && stats.projection_unfaced == 1,
                 static_cast<Real>(stats.projection_unfaced));
        }

        // One event's own states open.
        const std::size_t middle = events.size() / 2;
        front::Complement holed = record(LIGHT);
        holed.cells[0].open.assign(holed.cells[0].arriving.size(), 0);
        for (const front::Weight& w : events[middle].row) {
            if (named(w.unknown(), "arrival_field")) {
                holed.cells[0].open[static_cast<std::size_t>(w.unknown().index)] = 1;
                holed.cells[0].arriving[static_cast<std::size_t>(w.unknown().index)] = {1000, 1000, 1000};
            }
        }
        const front::Scattered open(carrier, holed);
        hold("its row is refused where its states are open", !read(open, middle), 0);
        Real most = 0;
        for (std::size_t i = 0; i < events.size(); ++i) {
            const auto there = metal ? ask(open, i) : read(open, i), before = metal ? ask(c, i) : read(c, i);
            most = there ? std::max(most, std::abs(*there / *before - 1)) : most;
        }
        hold("what an answer beside it moves by, at the most", most <= 10 * round, most);
        front::Complement nothing = record(LIGHT);
        nothing.cells[0].given = false;
        const front::Scattered empty(carrier, nothing);
        hold("without a record neither is answered", !ask(empty, 0) && !read(empty, 0) && !empty.takes_questions(0), 0);
    }
    round_body();
    std::printf(failed ? "%d NOT GOOD\n" : "all good\n", failed);
    return failed ? 1 : 0;
}
