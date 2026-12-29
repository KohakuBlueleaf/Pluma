// Check: the light of a sun that a flat mirror turns onto a second flat mirror, and that this turns onto a floor,
// reaches the floor (docs/implementation/read.md 7.2, the image of a mirror and the lattice cells whose lines turn). A sun
// (irradiance 3 across, 45 degrees), a first mirror on the ground (reflectance .9, facing up), a second mirror over
// it (reflectance .9, facing down) that takes the sun's own light off the floor with its back, and a floor of albedo
// .1 (facing up): each in a cell of its own. The lamp side's right-hand side on the floor is the closed form
// rho E cos(45) A k^2, A the floor's area. Arguments: none.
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

    constexpr Real RHO = 0.1, K = 0.9, E = 3.0;
    // The lamp side draws lines: the sum of its right-hand side is a mean of them.
    constexpr Real ALLOWED = 0.04;

    void quad(Scene* s, Vec3 a, Vec3 b, Vec3 c, Vec3 d, int material, bool two_sided = false) {
        for (const auto& corners : {std::array<Vec3, 3>{a, b, c}, std::array<Vec3, 3>{a, c, d}}) {
            Triangle t;
            t.p = corners;
            t.material = material;
            t.two_sided = two_sided;
            s->triangles.push_back(t);
        }
    }

    Scene scene_of() {
        Scene s;
        s.name = "sun, mirror, mirror and floor";
        s.camera.width = s.camera.height = 1;
        Material matt;
        matt.rho = {RHO, RHO, RHO};
        Material mirror;
        mirror.rho = {K, K, K};
        mirror.mirror = true;
        s.materials = {matt, mirror};
        const Real r = std::sqrt(Real(0.5));
        // The floor (x in .2 .. 1.8), the first mirror on the ground (x in -4.2 .. -1.8) and the second over it
        // (x in -2 .. 0, y = 2, its front looking down, its back to the sun): the sun's own light does not reach the
        // floor, the sun that the first mirror turns up meets the second, which turns it down onto the floor.
        quad(&s, {Real(0.2), 0, -1}, {Real(0.2), 0, 1}, {Real(1.8), 0, 1}, {Real(1.8), 0, -1}, 0);
        quad(&s, {Real(-4.2), 0, -3}, {Real(-4.2), 0, 3}, {Real(-1.8), 0, 3}, {Real(-1.8), 0, -3}, 1);
        quad(&s, {-2, 2, -3}, {0, 2, -3}, {0, 2, 3}, {-2, 2, 3}, 1);
        const auto box = [&](const char* name, Vec3 lo, Vec3 hi) {
            s.regions.push_back({name, 0.5 * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, 0.5 * (hi - lo)});
        };
        box("receiver", {Real(0.1), Real(-0.05), Real(-1.1)}, {Real(1.9), Real(0.05), Real(1.1)});
        box("plate", {Real(-2.1), Real(1.95), Real(-3.1)}, {Real(0.1), Real(2.05), Real(3.1)});
        box("flat", {Real(-4.3), Real(-0.05), Real(-3.1)}, {Real(-1.7), Real(0.05), Real(3.1)});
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
    // rho E cos(45) A k^2: the floor's share of what the two mirrors send (the first mirror's lit part covers the second,
    // the second's lit part covers the floor).
    const Real want = RHO * E * std::sqrt(Real(0.5)) * 1.6 * 2 * K * K;
    const Real got = right_hand_side(scene_of());
    const Real error = std::abs(got / want - 1);
    const bool good = error <= ALLOWED;
    std::printf("  sun, mirror, mirror, floor: S sum %.5f, closed form %.5f, error %.2e (allowed %.2e)%s\n", double(got),
                double(want), double(error), double(ALLOWED), good ? "" : "  FAILED");
    std::printf("%s\n", good ? "all checks passed" : "CHECKS FAILED");
    return good ? 0 : 1;
}
