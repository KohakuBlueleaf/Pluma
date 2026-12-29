// Check: a surface that shares its cell with a medium is seen through it (docs/implementation/unified_cell.md 5.1, `kernel`; 9.5). A
// plate on the floor of a box of fog that scatters nothing, a sun: the light passes the fog twice, down along the sun's
// way and up to the camera, so each pixel is what it is without the fog times exp(-s x both ways); and without it the
// matt plate is r / pi x E cos. A matt plate and a metal, by Ray, Flight and Field. Arguments: none.
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/frame/frame.hpp"
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/front/complement.hpp"
#include "bolt/backend/read/front/complement_of.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/scenes.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real EXTINCTION = 0.4, ALBEDO = 0.5, IRRADIANCE = 3, ROUGHNESS = 0.35;
    // The box of fog, and its plate at y = 0.
    const Vec3 LO{Real(-1.4), Real(-0.05), Real(-1.4)}, HI{Real(1.4), Real(2.4), Real(1.4)};
    constexpr int PIXELS = 24, EVENTS = 8, STEPS = 64, STREAM = 11;
    // Ray and Flight connect the plate to the sun: rounding alone. Field reads it from the bins.
    constexpr Real FIELD_ALLOWED = 0.05;

    int failures = 0;

    Vec3 sun() {
        return normalize(Vec3{Real(0.25), -1, Real(0.1)});
    }

    Scene scene_of(bool metal, bool fog) {
        Scene s;
        s.name = metal ? "a metal plate" : "a matt plate";
        s.regions.push_back({"box",
                             Real(0.5) * (LO + HI),
                             {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                             Real(0.5) * (HI - LO)});
        if (fog) {
            Medium m;
            m.region = 0;
            m.extinction = EXTINCTION;
            s.media.push_back(m);
        }
        Material plate;
        plate.rho = {ALBEDO, ALBEDO, ALBEDO};
        if (metal) {
            plate.gltf = true;
            plate.metallic = 1;
            plate.roughness = ROUGHNESS;
        }
        s.materials = {plate};
        const Vec3 a{-1, 0, -1}, u{0, 0, 2}, v{2, 0, 0};
        for (const auto& corners : {std::array<Vec3, 3>{a, a + u, a + u + v}, std::array<Vec3, 3>{a, a + u + v, a + v}}) {
            Triangle t;
            t.p = corners;
            t.material = 0;
            s.triangles.push_back(t);
        }
        DirectionalLamp lamp{};
        lamp.direction = sun();
        lamp.irradiance = {IRRADIANCE, IRRADIANCE, IRRADIANCE};
        s.directionals.push_back(lamp);
        // The plate fills the picture.
        s.camera = look_at({0, Real(2.6), Real(3.6)}, {0, 0, 0}, 9, PIXELS, PIXELS);
        return s;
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

    constexpr std::array<std::pair<const char*, ReadStrategy>, 3> READERS{
        {{"Ray", ReadStrategy::RAY}, {"Flight", ReadStrategy::FLIGHT}, {"Field", ReadStrategy::FIELD}}};

    // By reader, a value a pixel.
    std::array<std::vector<Real>, 3> pictures(const Scene& scene, CarryCamera* camera) {
        UnifiedScene u = unified_scene(std::make_shared<const Scene>(scene), 8, 4);
        LampCounts counts;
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
        *camera = u.camera;
        const FrameResult frame = run_frame(std::move(u.cells), fc, standard_stages(counts));
        const front::Complement complement =
            front::complement_of(frame.carrier(), frame.scene(), frame.solution(),
                                 frame.products.get<EntryRelation>(product::KEPT_RELATION));
        ReadInputs inputs;
        inputs.scene = &frame.scene();
        inputs.solution = &frame.solution();
        std::array<std::vector<Real>, 3> out;
        for (std::size_t r = 0; r < READERS.size(); ++r) {
            inputs.complement = READERS[r].second == ReadStrategy::FLIGHT ? &complement : nullptr;
            Reader reader(frame.carrier(), inputs, options_of(READERS[r].second));
            reader.prepare();
            const LookupPicture p = lookup_render(reader, frame.carrier(), *camera, 1, 1, PencilMode::RASTER);
            for (std::size_t k = 0; k < p.mean.size(); k += 3) {
                out[r].push_back(p.mean[k]);
            }
        }
        return out;
    }

    void hold(const char* what, const char* reader, Real error, Real allowed) {
        const bool good = error <= allowed;
        failures += good ? 0 : 1;
        std::printf("  %-28s %-7s off %.2e (allowed %.2e)%s\n", what, reader, double(error), double(allowed),
                    good ? "" : "  FAILED");
    }

    void plate(bool metal) {
        CarryCamera camera;
        const Scene scene = scene_of(metal, false);
        const auto clear = pictures(scene, &camera), fog = pictures(scene_of(metal, true), &camera);
        std::printf("%s\n", scene.name.c_str());
        const Real matt = ALBEDO / PI * IRRADIANCE * -sun().y, down = HI.y / -sun().y;
        for (std::size_t r = 0; r < READERS.size(); ++r) {
            const bool field = READERS[r].second == ReadStrategy::FIELD;
            Real worst_clear = 0, worst_fog = 0, sum = 0, want = 0;
            for (int j = 0; j < PIXELS; ++j) {
                for (int i = 0; i < PIXELS; ++i) {
                    const auto k = static_cast<std::size_t>(j * PIXELS + i);
                    // From the plate back to the camera, until the line leaves the box.
                    const Vec3 d = camera.direction(i, j), x = camera.position + (camera.position.y / -d.y) * d;
                    Real up = camera.position.y / -d.y;
                    for (int a = 0; a < 3; ++a) {
                        if (d[a] != 0) {
                            up = std::min(up, ((d[a] < 0 ? HI[a] : LO[a]) - x[a]) / -d[a]);
                        }
                    }
                    const Real expected = clear[r][k] * std::exp(-EXTINCTION * (down + up));
                    worst_clear = std::max(worst_clear, std::abs(clear[r][k] - matt) / matt);
                    worst_fog = std::max(worst_fog, std::abs(fog[r][k] - expected) / matt);
                    sum += fog[r][k];
                    want += expected;
                }
            }
            const Real round = std::sqrt(numerics().check_legal_round);
            if (!metal && !field) {
                hold("no fog, r / pi E cos", READERS[r].first, worst_clear, round);
            }
            // A pixel each where the sun is connected to; the picture's mean from the bins.
            hold("the fog's passage, both ways", READERS[r].first, field ? std::abs(sum / want - 1) : worst_fog,
                 field ? FIELD_ALLOWED : round);
        }
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    plate(false);
    plate(true);
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
