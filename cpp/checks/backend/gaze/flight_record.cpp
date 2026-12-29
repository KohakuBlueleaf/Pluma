// What the gaze hands to the Flight read (docs/implementation/readers.md 7.1, "What the solve hands to Flight"): a floor under a
// sun straight above, and a black wall beside it. The floor gets nothing but the sun's light, which the read measures itself; the wall nothing but
// what the floor scatters, which the read takes whole. A patch of the wall that nothing asked for is open, also where the wall
// was wanted and its face was not asked. What an open patch holds
// is in no point, no spacing and no metric of a chart. What the region says before the light: the same cells are given, and every patch
// that is open in the end is named.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/gaze/look.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, K = 4, FLOOR = 0, WALL = 1, MINUS_X = 0, PLUS_Y = 3;

    // The wall's face: asked; with demand and not asked; with none; asked and lit, and said to have had no demand where
    // light came.
    enum class Wall { ASKED, STOPPED, UNWANTED, LIT };

    int failures = 0;

    void hold(const std::string& what, bool good, Real got, const char* how, Real expected) {
        failures += good ? 0 : 1;
        std::printf("%-70s %.6g  %s %.6g%s\n", what.c_str(), double(got), how, double(expected), good ? "" : "  FAILED");
    }

    void sheet(Scene* s, Vec3 at, Vec3 a, Vec3 b, int material) {
        const Vec3 p[4] = {at, at + a, at + a + b, at + b};
        for (const auto& k : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
            Triangle t;
            t.material = material;
            t.two_sided = true;
            t.p = {p[k[0]], p[k[1]], p[k[2]]};
            s->triangles.push_back(t);
        }
    }

    Real sum(const std::vector<Colour>& v) {
        Real all = 0;
        for (const Colour& c : v) {
            all += c.x;
        }
        return all;
    }
}  // namespace

int main() {
    auto scene = std::make_shared<Scene>();
    scene->name = "a floor and a wall";
    scene->camera.width = scene->camera.height = 1;
    scene->materials.resize(2);
    scene->materials[0].rho = {0.5, 0.5, 0.5};
    const auto region = [&](const char* name, Vec3 lo, Vec3 hi) {
        scene->regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)});
    };
    region("floor", {0, -0.5, -3}, {6, 0.1, 3});
    region("wall", {5.9, 0.2, -3}, {6.5, 2.2, 3});
    sheet(scene.get(), {0, 0, -3}, {0, 0, 6}, {6, 0, 0}, 0);
    sheet(scene.get(), {6, 0.2, -3}, {0, 0, 6}, {0, 2, 0}, 1);
    scene->directionals.push_back({{0, -1, 0}, {3, 3, 3}, 0});
    const UnifiedScene unified = unified_scene(scene, N, K, {}, {});
    std::vector<const UnifiedCell*> cells;
    for (const UnifiedCell& c : unified.cells) {
        cells.push_back(&c);
    }
    const Carrier carrier(cells);
    AssetStore store;
    World world(carrier, {4, 4, 16, 1}, 1, store);
    GazeCounts g;
    g.line_price = 0.1;
    g.source_price = 0.01;
    g.look_side = 8;
    g.look_points = 2;
    g.lamp_share = 0.25;
    g.line_steps = 64;
    g.max_tries = 64;
    g.branch_target = 1e-3;
    g.max_waves = 1000;
    g.stream = 1;
    g.history = true;
    for (const Wall case_of : {Wall::ASKED, Wall::STOPPED, Wall::UNWANTED, Wall::LIT}) {
        const bool all_asked = case_of == Wall::ASKED;
        gaze::Frame frame;
        frame.history = true;
        for (const int c : {FLOOR, WALL}) {
            const Asset& a = world.asset(c);
            frame.region.cells.push_back(c);
            frame.region.joined[c] = 0;
            CellDemand& w = frame.region.demand[c];
            w.in.assign(a.entries.in_ref.size(), {1, 1, 1});
            w.out.assign(a.entries.out_ref.size(), {1, 1, 1});
            w.through = w.out;
            w.sets = a.emitted_private;
            for (std::vector<Colour>& set : w.sets) {
                std::fill(set.begin(), set.end(), Colour{1, 1, 1});
            }
        }
        const Face face{WALL, MINUS_X};
        const Asset& wall = world.asset(WALL);
        if (all_asked || case_of == Wall::LIT) {
            // Every face of the wall that has entries, for each of them has demand.
            for (std::size_t f = 0; f < wall.face_in.size(); ++f) {
                std::vector<Port> in;
                for (const int i : wall.face_in[f]) {
                    in.push_back({WALL, i});
                }
                if (in.empty()) {
                    continue;
                }
                frame.region.asked.insert({WALL, static_cast<int>(f)});
                for (Relation& r : look_out(world, {WALL, static_cast<int>(f)}, in, std::vector<Real>(in.size(), 1), g, nullptr)) {
                    frame.region.relations[r.in] = std::move(r);
                }
            }
        } else if (case_of == Wall::STOPPED) {
            frame.region.stopped[face] = 1;
        } else {
            std::fill(frame.region.demand[WALL].in.begin(), frame.region.demand[WALL].in.end(), Colour{});
        }
        frame.sources = find_sources(world, frame.region, g);
        frame.light = drive(world, frame.region, frame.sources, g);
        if (case_of == Wall::LIT) {
            const std::vector<Colour>& light = frame.light.cells.at(WALL).in;
            for (std::size_t i = 0; i < light.size(); ++i) {
                Colour& w = frame.region.demand[WALL].in[i];
                w = light[i].x > 0 ? Colour{} : w;
            }
        }
        const Handed handed = hand_to_read(world, frame);
        const auto& whole = handed.solution.products;
        const front::Complement::Cell &floor_part = handed.complement.cells.at(FLOOR), &wall_part = handed.complement.cells.at(WALL);
        const std::string which = all_asked ? "the wall asked: " : case_of == Wall::STOPPED ? "the wall wanted, not asked: " : case_of == Wall::LIT ? "the wall lit where not wanted: " : "the wall not wanted: ";
        hold(which + "both cells are given", floor_part.given && wall_part.given, floor_part.given + wall_part.given, "expected", 2);
        const Real sun = sum(whole[FLOOR].at("arrival_field"));
        hold(which + "scattered light on the floor, over all of it", !(sum(floor_part.arriving) > 0) && sun > 0,
             sum(floor_part.arriving) / sun, "expected", 0);
        const std::vector<Colour>& arrival = whole[WALL].at("arrival_field");
        Real gap = 0;
        for (std::size_t a = 0; a < arrival.size(); ++a) {
            gap = std::max(gap, std::abs(arrival[a].x - wall_part.arriving[a].x));
        }
        hold(which + "scattered light on the wall less all of it, at the most", gap <= numerics().check_two_level * sun, gap, "expected", 0);
        const auto open = std::count(wall_part.open.begin(), wall_part.open.end(), char(1));
        const front::ScatteredBefore before = scattered_before(world, frame.region);
        long unsaid = 0, more = 0;
        for (const int c : {FLOOR, WALL}) {
            const front::Complement::Cell& part = handed.complement.cells.at(static_cast<std::size_t>(c));
            unsaid += (before.given.at(static_cast<std::size_t>(c)) != 0) != part.given;
            for (std::size_t a = 0; a < part.arriving.size(); ++a) {
                unsaid += part.is_open(a) && !before.may_be_open(c, a);
                more += before.may_be_open(c, a) && !part.is_open(a);
            }
        }
        hold(which + "open patches and records not said before the light", unsaid == 0, static_cast<Real>(unsaid), "expected", 0);
        std::printf("%-70s %ld\n", "  patches said to be open perhaps that are not", more);
        if (case_of == Wall::LIT) {
            hold(which + "patches that the light shuts", more > 0, static_cast<Real>(more), "above", 0);
            hold(which + "open patches", open == 0, static_cast<Real>(open), "expected", 0);
            continue;
        }
        if (all_asked) {
            hold(which + "there is light on it", sum(arrival) > 0, sum(arrival), "above", 0);
            hold(which + "open patches", open == 0, static_cast<Real>(open), "expected", 0);
            // Every third patch taken for open, and two values there.
            std::vector<char> shut(wall_part.arriving.size());
            std::vector<Colour> other = wall_part.arriving;
            for (std::size_t a = 0; a < shut.size(); a += 3) {
                shut[a] = 1;
                other[a] = {1000, 1000, 1000};
            }
            const auto& charts_of = world.asset(WALL).bound.abilities.surface_cubature;
            const auto one = charts_of(wall_part.arriving, wall_part.slopes, {}, shut), two = charts_of(other, wall_part.slopes, {}, shut);
            long points = 0, moved = one.size() == two.size() ? 0 : 1, named = 0;
            for (std::size_t c = 0; moved == 0 && c < one.size(); ++c) {
                moved += one[c].pitch != two[c].pitch || one[c].metric.coordinates != two[c].metric.coordinates ||
                         one[c].points.size() != two[c].points.size();
                for (std::size_t p = 0; moved == 0 && p < one[c].points.size(); ++p) {
                    const Colour x = one[c].points[p].irradiance, y = two[c].points[p].irradiance;
                    moved += x.x != y.x || x.y != y.y || x.z != y.z;
                    ++points;
                }
                named += std::count_if(one[c].arrivals.begin(), one[c].arrivals.end(), [&](int a) { return a >= 0 && shut[static_cast<std::size_t>(a)]; });
            }
            hold("  every third patch open: there are charts of the others", points > 0, static_cast<Real>(points), "above", 0);
            hold("  what moves with the value in the open ones", moved == 0, static_cast<Real>(moved), "expected", 0);
            hold("  open patches that a chart answers for", named == 0, static_cast<Real>(named), "expected", 0);
        } else {
            hold(which + "open patches", open > 0, static_cast<Real>(open), "above", 0);
        }
    }
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
