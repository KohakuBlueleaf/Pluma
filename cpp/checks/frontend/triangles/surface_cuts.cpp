// The cuts that triangles make in a cell's face (docs/implementation/interface.md 3, cuts): a box and single triangles
// at its upper face. One that crosses the plane, one that stands on it with an edge, and one that reaches out of the
// face give the segment and the side they look to that geometry says; one that lies in the plane, one that touches it
// with a corner, one beside it and a two-sided one give none. In every unit of length.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

#include "bolt/frontend/triangles/pieces/surface_cuts.hpp"
#include "bolt/geometry/plane.hpp"

namespace {
    using namespace bolt;

    // What an end may be off, as a share of the face's side.
    constexpr Real ALLOWED = 1e-5;

    struct Case {
        const char* name;
        std::array<Vec3, 3> p;
        bool two_sided, cuts;
        Vec3 a, b, front;
    };

    int wrong(const Case& c, Real scale) {
        Scene scene;
        Triangle t;
        for (std::size_t k = 0; k < 3; ++k) {
            t.p[k] = scale * c.p[k];
        }
        t.two_sided = c.two_sided;
        scene.triangles = {t};
        const Region box{"box",
                         scale * Vec3{Real(0.5), Real(0.5), Real(-0.5)},
                         {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                         scale * Vec3{Real(0.5), Real(0.5), Real(0.5)}};
        Piece piece;
        piece.triangle = 0;
        const auto found = surface_cuts(scene, {piece}, box);
        int failures = 0;
        for (int f = 0; f < box.face_count(); ++f) {
            const RegionFace face = box.face(f);
            if (face.normal.z < Real(0.5)) {
                continue;
            }
            const std::vector<SurfaceCut>& cuts = found[static_cast<std::size_t>(f)];
            bool good = cuts.size() == (c.cuts ? 1u : 0u);
            Real off = 0;
            if (good && c.cuts) {
                const PlaneCoords plane{face.origin, face.eu, face.ev};
                const Vec3 a = (1 / scale) * plane.point(cuts[0].a), b = (1 / scale) * plane.point(cuts[0].b);
                const Vec3 n = cuts[0].front.x * normalize(face.eu) + cuts[0].front.y * normalize(face.ev);
                off = std::max(length(n - c.front), std::min(std::max(length(a - c.a), length(b - c.b)),
                                                             std::max(length(a - c.b), length(b - c.a))));
                good = off <= ALLOWED;
            }
            std::printf("%-26s unit %-6g: %zu cuts, off by %.2e%s\n", c.name, static_cast<double>(scale), cuts.size(),
                        static_cast<double>(off), good ? "" : "  WRONG");
            failures += good ? 0 : 1;
        }
        return failures;
    }
}  // namespace

int main() {
    const Real h = Real(0.5), low = Real(-0.4);
    const std::vector<Case> cases{
        {"crosses", {Vec3{Real(0.2), h, -h}, {Real(0.8), h, -h}, {h, h, h}}, false, true,
         {Real(0.35), h, 0}, {Real(0.65), h, 0}, {0, -1, 0}},
        {"crosses, the other way", {Vec3{Real(0.8), h, -h}, {Real(0.2), h, -h}, {h, h, h}}, false, true,
         {Real(0.35), h, 0}, {Real(0.65), h, 0}, {0, 1, 0}},
        // It leans: its normal is laid into the plane.
        {"crosses, leaning", {Vec3{Real(0.2), Real(0.2), -h}, {Real(0.8), Real(0.2), -h}, {h, Real(0.8), h}}, false, true,
         {Real(0.35), h, 0}, {Real(0.65), h, 0}, {0, -1, 0}},
        {"stands on an edge", {Vec3{Real(0.2), h, 0}, {Real(0.8), h, 0}, {h, h, h}}, false, true,
         {Real(0.2), h, 0}, {Real(0.8), h, 0}, {0, -1, 0}},
        {"reaches out of the face", {Vec3{h, h, -h}, {Real(1.9), h, -h}, {h, h, h}}, false, true,
         {h, h, 0}, {1, h, 0}, {0, -1, 0}},
        {"lies in the plane", {Vec3{Real(0.2), Real(0.2), 0}, {Real(0.8), Real(0.2), 0}, {h, Real(0.8), 0}}, false, false,
         {}, {}, {}},
        {"touches with a corner", {Vec3{Real(0.2), h, low}, {Real(0.8), h, low}, {h, h, 0}}, false, false, {}, {}, {}},
        {"stays below", {Vec3{Real(0.2), h, -h}, {Real(0.8), h, -h}, {h, h, Real(-0.1)}}, false, false, {}, {}, {}},
        {"two-sided", {Vec3{Real(0.2), h, -h}, {Real(0.8), h, -h}, {h, h, h}}, true, false, {}, {}, {}},
    };
    int failures = 0;
    for (const Case& c : cases) {
        for (const Real scale : {Real(1), Real(1e-3), Real(1e3)}) {
            failures += wrong(c, scale);
        }
    }
    return failures > 0;
}
