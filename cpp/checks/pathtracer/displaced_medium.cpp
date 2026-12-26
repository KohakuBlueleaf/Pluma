// Check: a closed solid that transmits displaces the medium in the path tracer, a thin sheet does not (docs/
// implementation/materials.md 13). (1) The transmittance of a segment through a fog of extinction s, by the closed form exp(-s x
// what lies outside the solids): through a glass box, a box in a box, two boxes, a sheet, an opaque box; from outside,
// from inside a solid, from each side of a surface the line has just left. (2) The share of free flights that pass the
// same segments. (3) The whole walk, camera to wall, of toy_fog_slab and toy_fog_sheet (glass of index 1).
// Arguments: none.
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/material/medium.hpp"
#include "bolt/pathtracer/control.hpp"
#include "bolt/scene/toy_scenes.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real EXTINCTION = 0.7, LENGTH = 3;
    constexpr int FLIGHTS = 200000;
    constexpr Real STANDARD_ERRORS = 4;

    int failures = 0;

    void hold(const std::string& what, Real got, Real want, Real allowed) {
        const bool good = std::abs(got - want) <= allowed;
        failures += good ? 0 : 1;
        std::printf("  %-66s %.6f, closed form %.6f (allowed %.1e)%s\n", what.c_str(), double(got), double(want),
                    double(allowed), good ? "" : "  FAILED");
    }

    void quad(Scene* s, Vec3 a, Vec3 u, Vec3 v, int material, int mesh) {
        for (const auto& corners : {std::array<Vec3, 3>{a, a + u, a + u + v}, std::array<Vec3, 3>{a, a + u + v, a + v}}) {
            Triangle t;
            t.p = corners;
            t.material = material;
            t.mesh = mesh;
            t.two_sided = mesh < 0;
            s->triangles.push_back(t);
        }
    }

    // A closed box across the line, from x0 to x1, its faces outward.
    void solid(Scene* s, Real x0, Real x1, Real half, int material, int mesh) {
        const Vec3 lo{x0, -half, -half}, X{x1 - x0, 0, 0}, Y{0, 2 * half, 0}, Z{0, 0, 2 * half};
        quad(s, lo, Z, Y, material, mesh);
        quad(s, lo + X, Y, Z, material, mesh);
        quad(s, lo, X, Z, material, mesh);
        quad(s, lo + Y, Z, X, material, mesh);
        quad(s, lo, Y, X, material, mesh);
        quad(s, lo + Z, X, Y, material, mesh);
    }

    enum { GLASS, FROSTED, MATT };

    // A fog from x = 0 to LENGTH.
    Scene fog() {
        Scene s;
        s.name = "fog";
        s.camera.width = s.camera.height = 1;
        s.regions.push_back({"fog",
                             {LENGTH / 2, 0, 0},
                             {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                             {LENGTH / 2, 1, 1}});
        s.media.push_back({0, EXTINCTION, {}, 0, {}});
        Material glass;
        glass.rho = {Real(0.9), Real(0.9), Real(0.9)};
        glass.gltf = true;
        glass.transmission = 1;
        glass.roughness = 0;
        glass.ior = 1.5;
        Material frosted = glass;
        frosted.roughness = 0.5;
        s.materials = {glass, frosted, Material{}};
        return s;
    }

    // The passage from `at` over `over` along `towards` x, of which `clear` lies in solids. `left`: the surface the
    // line has just left, or -1. The line keeps off the diagonals of the faces.
    void passes(const std::string& what, const Scene& s, Real at, Real over, Real clear, Real towards = 1,
                int left = -1) {
        const ControlTracer tracer(s);
        const Vec3 o{at, Real(0.03), Real(0.07)}, d{towards, 0, 0};
        const Resume from = left < 0 ? Resume() : tracer.resume_after(left, d);
        const Real want = std::exp(-EXTINCTION * (over - clear));
        hold(what, tracer.transmittance(o, d, over, from), want, numerics().check_legal_round);
        long passed = 0;
        for (int k = 0; k < FLIGHTS; ++k) {
            Real depth = flight_depth(keyed_uniform(11, 0, static_cast<std::uint64_t>(k), PURPOSE_FLIGHT)), t = 0;
            const int medium = tracer.flight(o, d, over, from, &depth, &t);
            passed += medium < 0 ? 1 : 0;
        }
        hold("    the share of free flights that pass", static_cast<Real>(passed) / FLIGHTS, want,
             STANDARD_ERRORS * std::sqrt(want * (1 - want) / FLIGHTS));
    }

    void segments() {
        for (const int material : {GLASS, FROSTED}) {
            const std::string of = material == GLASS ? "glass" : "frosted glass";
            Scene one = fog();
            solid(&one, 1, Real(1.4), Real(0.3), material, 0);
            passes("a box of " + of, one, 0, LENGTH, Real(0.4));
            passes("  that ends inside it", one, 0, Real(1.25), Real(0.25));
            passes("  that starts inside it", one, Real(1.1), Real(1.9), Real(0.3));
            passes("  that lies inside it", one, Real(1.1), Real(0.2), Real(0.2));
            // Triangles 0, 1: the face at x = 1; 2, 3: the face at x = 1.4.
            passes("  from its front face, inward", one, 1, 2, Real(0.4), 1, 0);
            passes("  from its front face, back out", one, 1, 1, 0, -1, 0);
            passes("  from its far face, out", one, Real(1.4), Real(1.6), 0, 1, 2);
            passes("  from its far face, back in", one, Real(1.4), Real(1.4), Real(0.4), -1, 2);
            Scene two = one;
            solid(&two, 2, Real(2.5), Real(0.3), material, 1);
            passes("two boxes of " + of, two, 0, LENGTH, Real(0.9));
            Scene nested = one;
            solid(&nested, Real(1.1), Real(1.3), Real(0.2), material, 1);
            passes("a box of " + of + " in another", nested, 0, LENGTH, Real(0.4));
            passes("  that starts in the inner one", nested, Real(1.2), Real(1.8), Real(0.2));
        }
        Scene sheet = fog();
        quad(&sheet, {1, Real(-0.3), Real(-0.3)}, {0, Real(0.6), 0}, {0, 0, Real(0.6)}, GLASS, -1);
        passes("a thin sheet of glass", sheet, 0, LENGTH, 0);
        passes("  from it", sheet, 1, 2, 0, 1, 0);
        Scene matt = fog();
        solid(&matt, 1, Real(1.4), Real(0.3), MATT, 0);
        passes("before a box that does not transmit", matt, 0, 1, 0);
    }

    // The radiance the middle of the camera finds: a wall of radiance 1 behind the fog.
    void walks() {
        for (const char* name : {"toy_fog_slab", "toy_fog_sheet"}) {
            const Scene s = toy_scene_by_name(name, 1, 1);
            const ControlTracer tracer(s);
            const bool closed = std::string(name) == "toy_fog_slab";
            const PathEvent e = tracer.trace_camera(s.camera.eye, s.camera.forward);
            const Real tint = s.materials[static_cast<std::size_t>(s.triangles[0].material)].rho.x;
            // A smooth transmission takes the root of the base colour at each surface (13.2).
            const Real clear = closed ? Real(0.4) : Real(0);
            hold(name, e.passage.weight.x * e.surface.emitted.x, std::exp(-EXTINCTION * (LENGTH - clear)) * std::pow(std::sqrt(tint), closed ? 2 : 1),
                 numerics().check_legal_round);
        }
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    segments();
    walks();
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
