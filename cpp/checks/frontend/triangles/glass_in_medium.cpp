// Check: the medium of a triangle region does not exist inside the closed solids that stand in it (docs/
// implementation/unified_cell.md 5.2). (1) The share of lines that cross the region without a collision, through a solid of clear
// glass of index 1, against exp(-s x the way outside it): entering by a face and starting inside the solid; and the
// transmittance of a segment that lies in the solid, 1. (2) The light a medium that emits gives, 4 pi x extinction x
// emission x the volume left, and no point of it in a solid: a solid inside the region, one cut by a face, one cut by
// two, one in another, one that does not transmit. Arguments: none.
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real EXTINCTION = 1.5, HALF = 0.5;
    constexpr int LINES = 200000, EVENTS = 8;
    constexpr Real STANDARD_ERRORS = 4;

    int failures = 0;

    void hold(const std::string& what, Real got, Real want, Real allowed) {
        const bool good = std::abs(got - want) <= allowed;
        failures += good ? 0 : 1;
        std::printf("  %-60s %.6f, closed form %.6f (allowed %.1e)%s\n", what.c_str(), double(got), double(want),
                    double(allowed), good ? "" : "  FAILED");
    }

    struct Box {
        Vec3 lo, hi;
        bool glass = true;
        bool has(Vec3 x) const {
            return x.x > lo.x && x.x < hi.x && x.y > lo.y && x.y < hi.y && x.z > lo.z && x.z < hi.z;
        }
    };

    // The cell of a medium in the cube of side 1 about 0, with the boxes; the empty regions around hold what juts out.
    UnifiedCell cell_of(const std::vector<Box>& boxes) {
        auto s = std::make_shared<Scene>();
        s->name = "medium";
        s->camera.width = s->camera.height = 1;
        const auto region = [&](Vec3 lo, Vec3 hi) {
            s->regions.push_back({"region" + std::to_string(s->regions.size()),
                                  Real(0.5) * (lo + hi),
                                  {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                                  Real(0.5) * (hi - lo)});
        };
        region({-HALF, -HALF, -HALF}, {HALF, HALF, HALF});
        region({HALF, -1, -1}, {1, 1, 1});
        region({-HALF, HALF, -HALF}, {HALF, 1, HALF});
        Medium m;
        m.region = 0;
        m.extinction = EXTINCTION;
        m.emitted = {1, 1, 1};
        s->media.push_back(m);
        Material glass, matt;
        glass.rho = {Real(0.9), Real(0.9), Real(0.9)};
        glass.gltf = true;
        glass.transmission = 1;
        glass.roughness = 0;
        glass.ior = 1;
        s->materials = {glass, matt};
        for (std::size_t b = 0; b < boxes.size(); ++b) {
            const Vec3 lo = boxes[b].lo, e = boxes[b].hi - lo, X{e.x, 0, 0}, Y{0, e.y, 0}, Z{0, 0, e.z};
            const std::array<std::array<Vec3, 3>, 6> faces{{{lo, Z, Y},
                                                            {lo + X, Y, Z},
                                                            {lo, X, Z},
                                                            {lo + Y, Z, X},
                                                            {lo, Y, X},
                                                            {lo + Z, X, Y}}};
            for (const auto& [a, u, v] : faces) {
                for (const auto& corners :
                     {std::array<Vec3, 3>{a, a + u, a + u + v}, std::array<Vec3, 3>{a, a + u + v, a + v}}) {
                    Triangle t;
                    t.p = corners;
                    t.material = boxes[b].glass ? 0 : 1;
                    t.mesh = static_cast<int>(b);
                    s->triangles.push_back(t);
                }
            }
        }
        return unified_scene(s, 4, 4, {}, {}).cells.front();
    }

    class Nothing final : public Receiver {
        void add(const Unknown&, Colour) override {}
    };

    // The share of lines from `first` along x that leave the region with no collision on their way.
    void passes(const std::string& what, const UnifiedCell& cell, Line first, Real outside) {
        Nothing nothing;
        long passed = 0;
        for (int k = 0; k < LINES; ++k) {
            Line line = first;
            for (int event = 0; event < EVENTS; ++event) {
                line.key = mix64((static_cast<std::uint64_t>(k) << 8) + static_cast<std::uint64_t>(event) + 1);
                const Answer a = cell.rays.answer(line, nothing);
                if (a.kind != Answer::Kind::EVENT || a.handle.collision) {
                    passed += a.kind == Answer::Kind::PASS ? 1 : 0;
                    break;
                }
                // The refracted line: the reflected one is line 0, of weight 0 at the index 1.
                const LineDraw d = cell.rays.line(a.handle, 1, {HALF, HALF});
                line.start = Line::Start::LEAVE;
                line.handle = a.handle;
                line.origin = d.origin;
                line.direction = d.direction;
            }
        }
        const Real want = std::exp(-EXTINCTION * outside);
        hold(what, static_cast<Real>(passed) / LINES, want, STANDARD_ERRORS * std::sqrt(want * (1 - want) / LINES));
    }

    void ways() {
        std::printf("the way through a solid of glass, .4 of 1\n");
        const UnifiedCell cell = cell_of({{{Real(-0.1), Real(-0.3), Real(-0.3)}, {Real(0.3), Real(0.3), Real(0.3)}}});
        Line line;
        line.start = Line::Start::INSIDE;
        line.direction = {1, 0, 0};
        line.origin = {-HALF + Real(1e-3), Real(0.03), Real(0.07)};
        passes("from before the solid", cell, line, Real(0.6) - Real(1e-3));
        line.origin.x = Real(0.1);
        passes("from inside it", cell, line, Real(0.2));
        for (std::size_t f = 0; f < cell.geometry.faces.size(); ++f) {
            if (cell.geometry.faces[f].normal().x < -HALF) {
                line.start = Line::Start::ENTER;
                line.face = static_cast<int>(f);
                line.st = cell.geometry.faces[f].coords({-HALF, Real(0.03), Real(0.07)});
                passes("entering by a face", cell, line, Real(0.6));
            }
        }
        LineSegment inside;
        inside.origin = {0, Real(0.03), Real(0.07)};
        inside.direction = {1, 0, 0};
        inside.length = Real(0.2);
        hold("the transmittance of a segment in the solid", cell.rays.transmit(inside).x, 1,
             numerics().check_legal_round);
    }

    void light(const std::string& what, const std::vector<Box>& boxes, Real taken) {
        const UnifiedCell cell = cell_of(boxes);
        const Real want = 4 * PI * EXTINCTION * (1 - taken);
        hold(what + ": the power", cell.source.bounds.power.x, want, numerics().check_legal_round * want);
        Real sum = 0;
        long inside = 0;
        for (int k = 0; k < LINES; ++k) {
            const auto u = [&](std::uint64_t which) {
                return keyed_uniform(11, 0, static_cast<std::uint64_t>(k), which);
            };
            const Line l = cell.source.emit(k, LINES, {u(1), u(2)}, {u(3), u(4)});
            sum += l.weight.x;
            for (const Box& b : boxes) {
                inside += b.has(l.origin) ? 1 : 0;
            }
        }
        hold("  its lines' light", sum, want, std::sqrt(numerics().check_legal_round) * want);
        hold("  its lines that start in a solid", static_cast<Real>(inside), 0, 0);
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    ways();
    std::printf("a medium that emits, in a cube of side 1\n");
    const Real a = 0.2, b = 0.3, c = 0.7;
    light("no solid", {}, 0);
    light("a solid of glass", {{{-a, -a, -a}, {a, a, a}}}, 8 * a * a * a);
    light("a solid that does not transmit", {{{-a, -a, -a}, {a, a, a}, false}}, 8 * a * a * a);
    light("one cut by a face", {{{b, -a, -a}, {c, a, a}}}, (HALF - b) * 4 * a * a);
    light("one cut by two faces", {{{b, b, -a}, {c, c, a}}}, (HALF - b) * (HALF - b) * 2 * a);
    light("one in another", {{{-b, -b, -b}, {b, b, b}}, {{-a, -a, -a}, {a, a, a}}}, 8 * b * b * b);
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
