// Check: the light of a sun that a flat mirror turns onto a floor reaches the floor whether the mirror stands in a
// cell of its own or in the floor's (docs/implementation/solve.md 6.5). A sun (irradiance 3 across, 45 degrees down), a
// floor of albedo .1 (2 x 2, facing up), a black sheet that keeps the sun's own light off the floor, and a mirror of
// reflectance .9 (at x = 2, facing the sun, wide enough to send its light over the whole floor): the lamp side's
// right-hand side on the floor is the closed form rho E cos(45) A k, by cells of their own and by one cell that
// holds the floor and the mirror. Arguments: none.
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/frame/frame.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real RHO = 0.1, K = 0.9, E = 3.0, HALF = 1.0;
    // The lamp side draws lines: the sum of its right-hand side is a mean of them.
    constexpr Real ALLOWED = 0.04;

    int failures = 0;

    void quad(Scene* s, Vec3 a, Vec3 b, Vec3 c, Vec3 d, int material, bool two_sided = false) {
        for (const auto& corners : {std::array<Vec3, 3>{a, b, c}, std::array<Vec3, 3>{a, c, d}}) {
            Triangle t;
            t.p = corners;
            t.material = material;
            t.two_sided = two_sided;
            s->triangles.push_back(t);
        }
    }

    Scene scene_of(bool one_cell) {
        Scene s;
        s.name = one_cell ? "sun, mirror and floor in one cell" : "sun, mirror and floor in three cells";
        s.camera.width = s.camera.height = 1;
        Material matt;
        matt.rho = {RHO, RHO, RHO};
        Material mirror;
        mirror.rho = {K, K, K};
        mirror.mirror = true;
        Material black;
        s.materials = {matt, mirror, black};
        // The floor, the sheet over it that takes the sun's own light off it (a black, two-sided quad at 1.2), and the
        // mirror at x = 2, its front looking to -x, the sun's side.
        quad(&s, {-HALF, 0, -HALF}, {-HALF, 0, HALF}, {HALF, 0, HALF}, {HALF, 0, -HALF}, 0, true);
        quad(&s, {-3, Real(1.2), Real(-1.4)}, {-3, Real(1.2), Real(1.4)}, {Real(-0.1), Real(1.2), Real(1.4)},
             {Real(-0.1), Real(1.2), Real(-1.4)}, 2, true);
        quad(&s, {2, Real(0.5), -2}, {2, Real(0.5), 2}, {2, Real(3.5), 2}, {2, Real(3.5), -2}, 1, true);
        const auto box = [&](const char* name, Vec3 lo, Vec3 hi) {
            s.regions.push_back({name, 0.5 * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, 0.5 * (hi - lo)});
        };
        if (one_cell) {
            box("all", {Real(-3.2), Real(-0.05), Real(-2.2)}, {Real(2.1), Real(3.7), Real(2.2)});
        } else {
            box("receiver", {Real(-1.1), Real(-0.05), Real(-1.1)}, {Real(1.1), Real(0.05), Real(1.1)});
            box("mirror", {Real(1.95), Real(0.4), Real(-2.1)}, {Real(2.05), Real(3.6), Real(2.1)});
            box("sheet", {-3, Real(1.15), Real(-1.5)}, {Real(-0.05), Real(1.25), Real(1.5)});
        }
        const Real r = std::sqrt(Real(0.5));
        s.directionals.push_back({{r, -r, 0}, {E, E, E}, 0});
        return s;
    }

    // The sum of the lamp side's right-hand side, a channel's mean.
    Real right_hand_side(const Scene& scene) {
        const UnifiedScene u = unified_scene(std::make_shared<const Scene>(scene), 8, 4);
        LampCounts lamp;
        lamp.direction_side = 16;
        lamp.max_events = 64;
        lamp.max_steps = 4096;
        lamp.stream = 11;
        lamp.event_share = 0;
        FrameCounts fc;
        fc.handover_m = 8;
        fc.table_s = 8;
        fc.cut_side = 1;
        fc.builder.l_p = fc.builder.l_d = 1;
        fc.builder.max_events = 64;
        fc.builder.stream = 11;
        fc.solve.max_rounds = 400;
        FrameResult frame = run_frame(u.cells, fc, standard_stages(lamp));
        Real sum = 0;
        for (const Colour& c : frame.products.get<std::vector<Colour>>(product::S)) {
            sum += (c.x + c.y + c.z) / 3;
        }
        return sum;
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    // rho E cos(45) A k: what the mirror sends to the floor; the sheet shades the floor from the sun itself.
    const Real want = RHO * E * std::sqrt(Real(0.5)) * 4 * HALF * HALF * K;
    for (const bool one_cell : {false, true}) {
        const Real got = right_hand_side(scene_of(one_cell));
        const Real error = std::abs(got / want - 1);
        const bool good = error <= ALLOWED;
        failures += good ? 0 : 1;
        std::printf("  %-40s S sum %.5f, closed form %.5f, error %.2e (allowed %.2e)%s\n",
                    one_cell ? "mirror and floor in one cell" : "mirror and floor in cells of their own", double(got),
                    double(want), double(error), double(ALLOWED), good ? "" : "  FAILED");
    }
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
