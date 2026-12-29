// No patch of a round body wraps it (docs/implementation/unified_cell.md 5.5, "States"). A closed tube of many facets, thinner than a
// box of the cell's lattice, matt and of rough metal, upright and leaning. (a) From facet to facet it has no crease, and
// yet every facet of a patch looks the way its normal does; along an axis of the cell none is further than LEANS
// degrees from it, the angle between the middle of a cube's side and its corner. (A leaning tube may pass a side from
// corner to corner, and pieces of it that the lattice cuts have their mean beside the side's middle: a little more.) (b) Light that comes from one side is stored on patches that face
// that side: every line's row is on a patch whose normal looks to where the line came from, wherever the facet that it
// met does within LEANS degrees of the line. (c) The tube with its axes named anew has patches of the same areas. (d) A
// matt tube sends on, away from the light, (2 - pi / 2) / 4 = 0.107 of what it takes from one side; one ring with one
// number would pass half of it through the body. Four strips of 90 degrees, one of them square to the light, pass
// (1 - (sin 45)^2 / (pi / 4)) / 2 = 0.182, and no more than that may come out.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "../../../src/frontend/formula/formula_patches.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int FACETS = 48, LINES = 40;
    constexpr Real RADIUS = 0.06, HALF = 0.7, LEANS = 55;
    int failures = 0;

    void hold(const char* what, bool good, const char* numbers) {
        failures += good ? 0 : 1;
        std::printf("  %-66s %s%s\n", what, numbers, good ? "" : "  FAILED");
    }

    // The tube about `axis` through `at`, with its two ends.
    std::shared_ptr<Scene> tube(Vec3 at, Vec3 axis, bool metal) {
        auto s = std::make_shared<Scene>();
        s->name = "tube";
        s->camera.width = s->camera.height = 1;
        s->materials.resize(1);
        s->materials[0].rho = {0.6, 0.6, 0.6};
        if (metal) {
            s->materials[0].gltf = true;
            s->materials[0].metallic = 1;
            s->materials[0].roughness = 0.6;
        }
        s->regions.push_back({"tube", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, 1, 1}});
        const Vec3 a = normalize(axis);
        const Vec3 u = normalize(cross(a, std::fabs(a.x) < Real(0.5) ? Vec3{1, 0, 0} : Vec3{0, 0, 1})), v = cross(a, u);
        const auto on = [&](int k, Real h) {
            const Real t = 2 * PI * static_cast<Real>(k % FACETS) / FACETS;
            return at + h * a + RADIUS * (std::cos(t) * u + std::sin(t) * v);
        };
        const auto add = [&](Vec3 p, Vec3 q, Vec3 r) {
            Triangle t;
            t.p = {p, q, r};
            t.material = 0;
            s->triangles.push_back(t);
        };
        for (int k = 0; k < FACETS; ++k) {
            add(on(k, -HALF), on(k + 1, -HALF), on(k + 1, HALF));
            add(on(k, -HALF), on(k + 1, HALF), on(k, HALF));
            add(at - HALF * a, on(k + 1, -HALF), on(k, -HALF));
            add(at + HALF * a, on(k, HALF), on(k + 1, HALF));
        }
        return s;
    }

    struct Row : Receiver {
        std::vector<Unknown> unknowns;
        std::vector<Real> weights;
        void add(const Unknown& u, Colour w) override {
            if (std::max({w.x, w.y, w.z}) > 0) {
                unknowns.push_back(u);
                weights.push_back(w.x);
            }
        }
    };

    std::vector<Real> a_tube(const char* what, Vec3 at, Vec3 axis, bool metal, bool along = false) {
        std::printf("%s, %s\n", what, metal ? "rough metal" : "matt");
        const std::shared_ptr<Scene> scene = tube(at, axis, metal);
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
        const std::vector<Piece> pieces = own_scene(*scene).cells[0];
        const detail::PatchSet set(*scene, pieces, cell.placement.origin, cell.geometry, asset.entries, nullptr, false);
        char text[200];
        Real least = 1, all = 0;
        std::vector<Real> areas;
        for (int p = 0; p < set.count(); ++p) {
            const detail::Patch& patch = set.patch(p);
            all += patch.area;
            areas.push_back(patch.area);
            for (const int f : patch.fragments) {
                least = std::min(least, static_cast<Real>(patch.side) * dot(set.fragments()[static_cast<std::size_t>(f)].normal, patch.frame.m));
            }
        }
        const Real tilt = std::acos(std::clamp(least, Real(-1), Real(1))) * 180 / PI;
        std::snprintf(text, sizeof text, "%.1f degrees at the most, %d patches", double(tilt), set.count());
        hold("a facet and the normal of its patch", least > 0 && (!along || tilt <= LEANS), text);

        // Parallel light from one side.
        const Vec3 a = normalize(axis), from = normalize(cross(a, std::fabs(a.y) < Real(0.9) ? Vec3{0, 1, 0} : Vec3{0.3, 0, 1}));
        const Vec3 across = cross(a, from);
        long met = 0, stored = 0, behind = 0;
        for (int i = 0; i < LINES; ++i) {
            for (int j = 0; j < LINES; ++j) {
                Line line;
                line.start = Line::Start::INSIDE;
                line.carries = Line::Carries::LIGHT;
                line.weight = {1, 1, 1};
                line.direction = -1.0 * from;
                line.origin = at + Real(0.2) * from + (HALF * (2 * (i + Real(0.5)) / LINES - 1)) * a +
                              (RADIUS * (2 * (j + Real(0.5)) / LINES - 1)) * across;
                Row row;
                const Answer answer = cell.rays.answer(line, row);
                if (answer.kind != Answer::Kind::EVENT || dot(answer.visibility.geometric_normal, from) < std::cos(LEANS * PI / 180)) {
                    continue;
                }
                ++met;
                for (const Unknown& u : row.unknowns) {
                    if (u.set.kind == SetKind::PRIVATE) {
                        ++stored;
                        behind += dot(set.patch(set.patch_of_leaving(static_cast<int>(u.index))).frame.m, from) > 0 ? 0 : 1;
                    }
                }
            }
        }
        std::snprintf(text, sizeof text, "%ld of %ld states, %ld lines", behind, stored, met);
        hold("light from one side that is stored on a patch facing away", met > LINES * LINES / 4 && stored >= met && behind == 0, text);
        if (!metal) {
            // All of the light, and where the states send it.
            constexpr int LEAVE = 256;
            std::map<int, Real> held;
            for (int i = 0; i < LINES; ++i) {
                for (int j = 0; j < LINES; ++j) {
                    Line line;
                    line.start = Line::Start::INSIDE;
                    line.carries = Line::Carries::LIGHT;
                    line.weight = {1, 1, 1};
                    line.direction = -1.0 * from;
                    line.origin = at + Real(0.2) * from + (HALF * (2 * (i + Real(0.5)) / LINES - 1)) * a +
                                  (RADIUS * (2 * (j + Real(0.5)) / LINES - 1)) * across;
                    Row row;
                    cell.rays.answer(line, row);
                    for (std::size_t k = 0; k < row.unknowns.size(); ++k) {
                        if (row.unknowns[k].set.kind == SetKind::PRIVATE) {
                            held[static_cast<int>(row.unknowns[k].index)] += row.weights[k];
                        }
                    }
                }
            }
            Real sent = 0, through = 0;
            for (const auto& [state, weight] : held) {
                for (int i = 0; i < LEAVE; ++i) {
                    const LeavingDraw d = cell.rays.leaving({{SetKind::PRIVATE, 0}, state}, i, LEAVE, {0.37, 0.61});
                    sent += weight * d.weight.x;
                    through += dot(d.direction, from) < 0 ? weight * d.weight.x : Real(0);
                }
            }
            const Real share = through / sent, exact = (2 - PI / 2) / 4, strips = (1 - 1 / (PI / 2)) / 2;
            std::snprintf(text, sizeof text, "%.3f of it, exactly %.3f, by four strips %.3f", double(share), double(exact), double(strips));
            // (A line of the leaving lattice more or less.)
            hold("light that goes on behind the tube", share < strips + Real(1) / LEAVE, text);
        }
        std::sort(areas.begin(), areas.end());
        return areas;
    }

}  // namespace

int main() {
    for (const bool metal : {false, true}) {
        const std::vector<Real> upright = a_tube("upright", {0.22, 0.1, 0.27}, {0, 1, 0}, metal, true);
        const std::vector<Real> lying = a_tube("lying", {0.27, 0.22, 0.1}, {0, 0, 1}, metal, true);
        Real apart = upright.size() == lying.size() ? Real(0) : Real(1);
        for (std::size_t k = 0; apart < 1 && k < upright.size(); ++k) {
            apart = std::max(apart, std::fabs(upright[k] - lying[k]) / upright.back());
        }
        char text[200];
        std::snprintf(text, sizeof text, "%zu and %zu, areas %.2g apart", upright.size(), lying.size(), double(apart));
        hold("the patches with the axes named anew", apart <= numerics().check_legal_round * 100, text);
        a_tube("leaning", {0.1, 0, 0.1}, {0.3, 1, 0.2}, metal);
        a_tube("through the cube's corners", {0.1, 0.1, 0.1}, {1, -1, 0}, metal);
    }
    std::printf("%s\n", failures == 0 ? "all hold" : "NOT GOOD");
    return failures;
}
