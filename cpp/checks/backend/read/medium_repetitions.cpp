// Check: the repetitions of a camera line that crosses a medium by a draw (docs/implementation/unified_cell.md 5.1, Answer::drawn;
// 7.1). A slab of extinction s and thickness d is seen straight, with nothing random behind it: it emits e and
// scatters nothing (the picture is e (1 - exp(-s d))), or it is black, not solved for, and stands before a sky of
// radiance 1 (the picture is exp(-s d)). By Ray, Flight and Field, at 1, 4 and 64 repetitions: a line that flew through
// once must not stand for its other repetitions. Arguments: none.
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/frame/frame.hpp"
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/front/complement_of.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/scenes.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real EXTINCTION = 1.2, THICK = 1.0, DISTANCE = 9.0, DEGREES = 2.0;
    constexpr int PIXELS = 48, EVENTS = 8, STEPS = 64, STREAM = 11;
    // The standard errors that are allowed: a pixel's repetition is one draw of a line that collides or does not.
    constexpr Real STANDARD_ERRORS = 4;

    int failures = 0;

    Scene slab(bool emits) {
        Scene s;
        s.name = emits ? "a slab that emits" : "a black slab before a sky";
        s.regions.push_back(
            {"slab", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, 1, Real(0.5) * THICK}});
        Medium m;
        m.region = 0;
        m.extinction = EXTINCTION;
        if (emits) {
            m.emitted = {1, 1, 1};
        } else {
            s.environment = {1, 1, 1};
        }
        s.media.push_back(m);
        s.camera = look_at({0, 0, DISTANCE}, {0, 0, 0}, DEGREES, PIXELS, PIXELS);
        return s;
    }

    ReadOptions options_of(ReadStrategy reader) {
        ReadOptions o;
        o.strategy = reader;
        const bool field = reader == ReadStrategy::FIELD;
        o.push = field ? 0 : 1;
        o.gather = field ? GatherMode::RANK : GatherMode::SPLIT;
        o.g = 2;
        o.g_direct = 1;
        o.max_events = EVENTS;
        o.max_steps = STEPS;
        o.stream = STREAM;
        return o;
    }

    void pictures(bool emits) {
        const Scene scene = slab(emits);
        UnifiedScene u = unified_scene(std::make_shared<const Scene>(scene), 4, 4);
        LampCounts lamp;
        lamp.direction_side = 4;
        lamp.max_events = EVENTS;
        lamp.max_steps = STEPS;
        lamp.stream = STREAM;
        lamp.want_flight = true;
        FrameCounts fc;
        fc.want_flight = true;
        fc.handover_m = fc.table_s = 8;
        fc.cut_side = 1;
        fc.builder.l_p = fc.builder.l_d = 1;
        fc.builder.max_events = EVENTS;
        fc.builder.stream = STREAM;
        fc.solve.max_rounds = 400;
        const CarryCamera camera = u.camera;
        const FrameResult frame = run_frame(std::move(u.cells), fc, standard_stages(lamp));
        const front::Complement complement =
            front::complement_of(frame.carrier(), frame.scene(), frame.solution(),
                                 frame.products.get<EntryRelation>(product::KEPT_RELATION));
        std::vector<char> known(static_cast<std::size_t>(frame.carrier().count()), ReadInputs::KNOWN);
        known[0] = ReadInputs::NOT_KNOWN;
        ReadInputs inputs;
        inputs.scene = &frame.scene();
        inputs.solution = &frame.solution();
        if (!emits) {
            inputs.known = &known;
        }
        const Real passes = std::exp(-EXTINCTION * THICK), want = emits ? 1 - passes : passes;
        std::printf("%s, closed form %.5f\n", scene.name.c_str(), double(want));
        const std::pair<const char*, ReadStrategy> readers[] = {
            {"Ray", ReadStrategy::RAY}, {"Flight", ReadStrategy::FLIGHT}, {"Field", ReadStrategy::FIELD}};
        for (const auto& [name, strategy] : readers) {
            inputs.complement = strategy == ReadStrategy::FLIGHT ? &complement : nullptr;
            Reader reader(frame.carrier(), inputs, options_of(strategy));
            reader.prepare();
            for (const int reps : {1, 4, 64}) {
                const LookupPicture p = lookup_render(reader, frame.carrier(), camera, 1, reps, PencilMode::RASTER);
                Real sum = 0;
                for (const Real v : p.mean) {
                    sum += v;
                }
                const Real got = sum / static_cast<Real>(p.mean.size());
                const Real error = std::sqrt(passes * (1 - passes) / (Real(PIXELS) * PIXELS * reps));
                const bool good = std::abs(got - want) <= STANDARD_ERRORS * error;
                failures += good ? 0 : 1;
                std::printf("  %-7s %2d repetitions %.5f, off %+.2f %% (allowed %.2f %%)%s\n", name, reps, double(got),
                            double(100 * (got / want - 1)), double(100 * STANDARD_ERRORS * error / want),
                            good ? "" : "  FAILED");
            }
        }
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    pictures(true);
    pictures(false);
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
