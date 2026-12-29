// Check: the light that a medium emits reaches a surface once (docs/implementation/unified_cell.md 5.2, "The medium's emission";
// 7.1). A floor of albedo r beside a box of a medium that emits e and scatters nothing: the radiance of each point is
// r / pi x the integral over the hemisphere of cos x e (1 - exp(-s l)), l the way through the box, by quadrature; and
// the same with a lamp inside the medium, in one cell with it, which the reads connect to: a line that ends on the
// lamp brings L exp(-s l) and the medium before it. By Ray, Flight and Field. Arguments: none.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

#include "bolt/backend/frame/frame.hpp"
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/front/complement_of.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/scenes.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real EXTINCTION = 1.2, ALBEDO = 0.5, LAMP = 6, FLOOR = -0.1;
    const Vec3 LO{-1, 0, Real(-0.5)}, HI{1, 2, Real(0.5)};
    // The lamp looks along z: its plane and its sides.
    constexpr Real LAMP_Z = 0.2, LAMP_X = 0.2, LAMP_LOW = 0.5, LAMP_HIGH = 0.9;
    // The camera sees the floor beside the box, and nothing through it.
    const Vec3 EYE{0, 1, 4}, SEEN{0, FLOOR, 2};
    constexpr Real DEGREES = 20;
    constexpr int PIXELS = 16, REPETITIONS = 16, EVENTS = 8, STEPS = 64, STREAM = 11, DIRECTIONS = 192;
    constexpr long LINES = 2000000;
    // The noise of the lines and the bins' own error.
    constexpr Real ALLOWED = 0.03;

    int failures = 0;

    void quad(Scene* s, Vec3 at, Vec3 u, Vec3 v, int material) {
        for (const auto& corners :
             {std::array<Vec3, 3>{at, at + u, at + u + v}, std::array<Vec3, 3>{at, at + u + v, at + v}}) {
            Triangle t;
            t.p = corners;
            t.material = material;
            s->triangles.push_back(t);
        }
    }

    Scene scene_of(bool lamp) {
        Scene s;
        s.name = lamp ? "the medium and a lamp in it" : "the medium alone";
        const auto box = [&](const char* name, Vec3 lo, Vec3 hi) {
            s.regions.push_back(
                {name, 0.5 * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, 0.5 * (hi - lo)});
        };
        box("medium", LO, HI);
        box("floor", {-3, 2 * FLOOR, -3}, {3, FLOOR, 3});
        Medium m;
        m.region = 0;
        m.extinction = EXTINCTION;
        m.emitted = {1, 1, 1};
        s.media.push_back(m);
        Material matt, light;
        matt.rho = {ALBEDO, ALBEDO, ALBEDO};
        light.emitted = {LAMP, LAMP, LAMP};
        s.materials = {matt, light};
        quad(&s, {-3, FLOOR, -3}, {0, 0, 6}, {6, 0, 0}, 0);
        if (lamp) {
            quad(&s, {-LAMP_X, LAMP_LOW, LAMP_Z}, {2 * LAMP_X, 0, 0}, {0, LAMP_HIGH - LAMP_LOW, 0}, 1);
        }
        s.camera = look_at(EYE, SEEN, DEGREES, PIXELS, PIXELS);
        return s;
    }

    // The radiance the floor sends from x, by the cosine law's own grid.
    Real by_quadrature(Vec3 x, bool lamp) {
        Real sum = 0;
        for (int i = 0; i < DIRECTIONS; ++i) {
            for (int j = 0; j < DIRECTIONS; ++j) {
                const Real c = (i + Real(0.5)) / DIRECTIONS, phi = 2 * PI * (j + Real(0.5)) / DIRECTIONS;
                const Vec3 w{std::sqrt(c) * std::cos(phi), std::sqrt(1 - c), std::sqrt(c) * std::sin(phi)};
                Real in = 0, out = std::numeric_limits<Real>::infinity();
                for (int a = 0; a < 3; ++a) {
                    const Real t = (LO[a] - x[a]) / w[a], u = (HI[a] - x[a]) / w[a];
                    in = std::max(in, std::min(t, u));
                    out = std::min(out, std::max(t, u));
                }
                if (!(in < out)) {
                    continue;
                }
                const Real at = (LAMP_Z - x.z) / w.z;
                const Vec3 p = x + at * w;
                const bool ends = lamp && at > 0 && std::abs(p.x) < LAMP_X && p.y > LAMP_LOW && p.y < LAMP_HIGH;
                const Real passes = std::exp(-EXTINCTION * ((ends ? at : out) - in));
                sum += 1 - passes + (ends ? LAMP * passes : Real(0));
            }
        }
        return ALBEDO * sum / (Real(DIRECTIONS) * DIRECTIONS);
    }

    // The mean of the picture, each pixel at its centre.
    Real by_quadrature(const CarryCamera& camera, bool lamp) {
        Real sum = 0;
#pragma omp parallel for reduction(+ : sum)
        for (int j = 0; j < PIXELS; ++j) {
            for (int i = 0; i < PIXELS; ++i) {
                const Vec3 d = camera.direction(i, j);
                sum += by_quadrature(EYE + ((FLOOR - EYE.y) / d.y) * d, lamp);
            }
        }
        return sum / (Real(PIXELS) * PIXELS);
    }

    ReadOptions options_of(ReadStrategy reader) {
        ReadOptions o;
        o.strategy = reader;
        const bool field = reader == ReadStrategy::FIELD;
        o.push = field ? 0 : 1;
        o.gather = field ? GatherMode::RANK : GatherMode::SPLIT;
        o.max_events = EVENTS;
        o.max_steps = STEPS;
        o.stream = STREAM;
        return o;
    }

    void pictures(bool lamp) {
        const Scene scene = scene_of(lamp);
        UnifiedScene u = unified_scene(std::make_shared<const Scene>(scene), 16, 4);
        LampCounts counts;
        counts.lines = LINES;
        counts.direction_side = 16;
        counts.max_events = EVENTS;
        counts.max_steps = STEPS;
        counts.stream = STREAM;
        counts.want_flight = true;
        counts.share = ShareSetting::NEEDED;
        FrameCounts fc;
        fc.want_flight = true;
        fc.handover_m = fc.table_s = 8;
        fc.cut_side = 1;
        fc.builder.l_p = fc.builder.l_d = 1;
        fc.builder.max_events = EVENTS;
        fc.builder.stream = STREAM;
        fc.builder.share = ShareSetting::NEEDED;
        fc.solve.max_rounds = 400;
        fc.order = 2;
        const CarryCamera camera = u.camera;
        const FrameResult frame = run_frame(std::move(u.cells), fc, standard_stages(counts));
        const front::Complement complement =
            front::complement_of(frame.carrier(), frame.scene(), frame.solution(),
                                 frame.products.get<EntryRelation>(product::KEPT_RELATION));
        ReadInputs inputs;
        inputs.scene = &frame.scene();
        inputs.solution = &frame.solution();
        const Real want = by_quadrature(camera, lamp);
        std::printf("%s, by quadrature %.5f\n", scene.name.c_str(), double(want));
        const std::pair<const char*, ReadStrategy> readers[] = {
            {"Ray", ReadStrategy::RAY}, {"Flight", ReadStrategy::FLIGHT}, {"Field", ReadStrategy::FIELD}};
        for (const auto& [name, strategy] : readers) {
            inputs.complement = strategy == ReadStrategy::FLIGHT ? &complement : nullptr;
            Reader reader(frame.carrier(), inputs, options_of(strategy));
            reader.prepare();
            const LookupPicture p = lookup_render(reader, frame.carrier(), camera, 1, REPETITIONS, PencilMode::RASTER);
            Real sum = 0;
            for (const Real v : p.mean) {
                sum += v;
            }
            const Real got = sum / static_cast<Real>(p.mean.size()), error = got / want - 1;
            const bool good = std::abs(error) <= ALLOWED;
            failures += good ? 0 : 1;
            std::printf("  %-7s %.5f, off %+.2f %% (allowed %.2f %%)%s\n", name, double(got), double(100 * error),
                        double(100 * ALLOWED), good ? "" : "  FAILED");
        }
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    pictures(false);
    pictures(true);
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
