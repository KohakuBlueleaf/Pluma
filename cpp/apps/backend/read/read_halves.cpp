// The cut of the Ray read (docs/read_halves.md 7): the record of a whole picture is asked of the world, the world is
// destroyed, the record reads the light, the solution and the record are destroyed, and the answers are weighed into
// the picture. It must be read_scene's own, bit by bit; the times of the three parts and the record's size are printed.
// Usage: read_halves [--numerics=FILE] SCENE WIDTH HEIGHT [key=value ...], the keys of read_scene with reader=ray.
// Status 0: the two pictures are equal.
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/read/camera/picture.hpp"
#include "bolt/backend/read/ray_read.hpp"
#include "bolt/core/numerics.hpp"

#include "../../common/arguments.hpp"
#include "../../common/entry.hpp"
#include "../../common/read_frame.hpp"

using namespace bolt;
using namespace bolt::setup;

namespace {

    Real since(std::chrono::steady_clock::time_point t) {
        return std::chrono::duration<Real>(std::chrono::steady_clock::now() - t).count();
    }

    template <class T> bool same(const char* name, const std::vector<T>& a, const std::vector<T>& b) {
        const bool equal = a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0;
        std::size_t differ = 0;
        for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
            differ += std::memcmp(&a[i], &b[i], sizeof(T)) != 0;
        }
        std::printf("  %-8s %s (%zu of %zu differ)\n", name, equal ? "equal" : "DIFFERENT", differ, a.size());
        return equal;
    }

    // The size and the empty arrays of a picture like `other`.
    LookupPicture blank(const LookupPicture& other) {
        LookupPicture p;
        p.width = other.width;
        p.height = other.height;
        p.lattice = other.lattice;
        p.reps = other.reps;
        for (std::vector<Real>* v :
             {&p.mean, &p.error, &p.delta, &p.span, &p.value, &p.carried, &p.row_sum, &p.unknown}) {
            v->assign(other.mean.size(), 0.0);
        }
        p.path.assign(other.path.size(), 0);
        p.cell.assign(other.cell.size(), -1);
        return p;
    }

    int program_main(int argc, char** argv) {
        numerics_from_args(argc, argv);
        Arguments taken;
        if (!take_arguments(argc, argv, {"SCENE WIDTH HEIGHT reader=ray [key=value ...]", 3, key_names()}, &taken)) {
            return 2;
        }
        const ReadKeys rk = make_read_keys(taken.keys);
        long width = 0, height = 0;
        if (taken.positional.size() != 3 || !parse_integer(taken.positional[1], &width) ||
            !parse_integer(taken.positional[2], &height) || width < 1 || height < 1 ||
            !check_read_keys(rk, stderr, argv[0], "SCENE WIDTH HEIGHT")) {
            print_usage(stderr, argv[0], "SCENE WIDTH HEIGHT reader=ray", rk.table);
            return 2;
        }
        const auto frame = std::make_unique<ReadFrame>();
        build_read_frame(*frame, taken.positional[0], static_cast<int>(width), static_cast<int>(height), rk);
        const int lattice = static_cast<int>(rk.key("lat")), reps = static_cast<int>(rk.key("reps"));
        const PencilMode mode = rk.word("cammap") == "lines" ? PencilMode::LINES : PencilMode::RASTER;
        const ReadOptions options = make_read_options(*frame, rk);
        const ReadInputs inputs = make_read_inputs(*frame, rk, false);
        LookupPicture whole;
        {
            Reader reader(frame->carrier(), inputs, options);
            if (!reader.parted()) {
                std::fprintf(stderr, "read_halves: only reader=ray is read by halves\n");
                return 2;
            }
            whole = lookup_render(reader, frame->carrier(), frame->camera, lattice, reps, mode);
        }

        // What the light half keeps: the entries and the solution, apart from the frame that made them.
        auto scene = std::make_unique<const AssembledScene>(*inputs.scene);
        auto solution = std::make_unique<const FieldSolution>(*inputs.solution);
        auto unfound = inputs.unfound != nullptr ? std::make_unique<const Unfound>(*inputs.unfound) : nullptr;
        auto light = std::make_unique<const front::Light>(
            frame->carrier(), front::LightInputs{scene.get(), solution.get(), nullptr, nullptr, unfound.get()},
            options);
        const front::Control control(*scene, *solution, options.shell);

        LookupPicture out = blank(whole);
        const int n = out.width * out.height, threads = omp_get_max_threads();
        constexpr int BLOCK = 1024;
        const int blocks = (n + BLOCK - 1) / BLOCK;
        const auto end_of = [&](int b) { return std::min(n, (b + 1) * BLOCK); };
        std::vector<front::Record> records(static_cast<std::size_t>(blocks));
        RayCounts counts;
        Real map_seconds = 0.0, ask_seconds = 0.0, light_seconds = 0.0, weigh_seconds = 0.0;
        {
            const Carrier& carrier = frame->carrier();
            Reader reader(carrier, inputs, options);
            auto t = std::chrono::steady_clock::now();
            CameraLines camera(carrier, frame->camera, lattice, mode, out.map, out.map_counts);
            camera.prove_sky(reader, &counts.first);
            map_seconds = since(t);
            const front::World world(carrier,
                                     {inputs.scene, &reader.light_maps(), inputs.channels, nullptr, inputs.lamps,
                                      inputs.unfound != nullptr,
                                      inputs.unfound != nullptr ? &inputs.unfound->arrivals : nullptr},
                                     options);
            t = std::chrono::steady_clock::now();
            std::vector<front::Landing> landings(records.size());
            const auto by_block = [&](const auto& each) {
#pragma omp parallel
                {
                    RayCounts local;
#pragma omp for schedule(dynamic, 1)
                    for (int b = 0; b < blocks; ++b) {
                        each(b, landings[static_cast<std::size_t>(b)], local);
                    }
#pragma omp critical
                    {
                        counts.first.add(local.first);
                        counts.repeated.add(local.repeated);
                        counts.lines += local.lines;
                        counts.repeats += local.repeats;
                    }
                }
            };
            by_block([&](int b, front::Landing& landed, RayCounts& local) {
                land_pixels(world, camera, b * BLOCK, end_of(b), out, landed, local);
            });
            const auto lamps = known_lamps(carrier, options, inputs.lamps, out, BLOCK, landings);
            by_block([&](int b, front::Landing& landed, RayCounts& local) {
                serve_pixels(world, camera, b * BLOCK, end_of(b), out, landed, records[static_cast<std::size_t>(b)],
                             local, nullptr, nullptr, lamps.get());
                landed = {};
            });
            ask_seconds = since(t);
        }
        // The world goes: the cells, the carrier, the lamps' maps, the channels, the scene.
        out.map = PencilMap{};
        frame->frame.reset();
        frame->bare_carrier.reset();
        frame->assembled.reset();
        frame->cells.clear();
        frame->scene.reset();

        std::size_t bytes = 0, runs = 0, rows = 0, weights = 0, crossings = 0;
        for (const front::Record& r : records) {
            bytes += r.bytes();
            runs += r.runs.size();
            rows += r.rows.size();
            weights += r.weights.size();
            crossings += r.crossings.size();
        }
        std::vector<std::vector<LineAnswer>> answers(records.size());
        auto t = std::chrono::steady_clock::now();
#pragma omp parallel
        {
            RayCounts local;
#pragma omp for schedule(dynamic, 1)
            for (int b = 0; b < blocks; ++b) {
                const auto i = static_cast<std::size_t>(b);
                read_record(*light, options.shell > 1 ? &control : nullptr, records[i], answers[i], local);
            }
#pragma omp critical
            {
                counts.first.add(local.first);
                counts.repeated.add(local.repeated);
            }
        }
        light_seconds = since(t);
        // The light goes, and the record.
        light.reset();
        solution.reset();
        unfound.reset();
        scene.reset();
        std::vector<front::Record>().swap(records);

        t = std::chrono::steady_clock::now();
#pragma omp parallel for schedule(dynamic, 1)
        for (int b = 0; b < blocks; ++b) {
            weigh_pixels(answers[static_cast<std::size_t>(b)], b * BLOCK, end_of(b), out);
        }
        weigh_seconds = since(t);

        const Real asked = static_cast<Real>(counts.lines + counts.repeats);
        std::printf("camera lines %.0f, threads %d; seconds: the camera's map and the sky's proofs %.3f, asking the "
                    "world %.3f, reading the light %.3f, the instrument %.4f\n",
                    asked, threads, map_seconds, ask_seconds, light_seconds, weigh_seconds);
        std::printf("the record: %.0f bytes a line, %.4f GB; a line: runs %.2f, rows %.2f, weights %.2f, crossings "
                    "%.2f\n",
                    static_cast<Real>(bytes) / asked, static_cast<Real>(bytes) / 1e9, static_cast<Real>(runs) / asked,
                    static_cast<Real>(rows) / asked, static_cast<Real>(weights) / asked,
                    static_cast<Real>(crossings) / asked);
        counts.first.add(counts.repeated);
        const auto& s = counts.first;
        std::printf("continued lines %ld, stopped by the control %lld; answers of cells %ld, rows read %ld\n",
                    s.lattice_lines, s.shell_in.skipped + s.shell_out.skipped, s.steps, s.lookup_events);
        std::printf("with the world and the light gone, against read_scene's picture:\n");
        bool equal = same("mean", out.mean, whole.mean);
        equal = same("error", out.error, whole.error) && equal;
        equal = same("delta", out.delta, whole.delta) && equal;
        equal = same("span", out.span, whole.span) && equal;
        equal = same("value", out.value, whole.value) && equal;
        equal = same("carried", out.carried, whole.carried) && equal;
        equal = same("row_sum", out.row_sum, whole.row_sum) && equal;
        equal = same("path", out.path, whole.path) && equal;
        equal = same("cell", out.cell, whole.cell) && equal;
        return equal ? 0 : 1;
    }

}  // namespace

int main(int argc, char** argv) {
    return bolt::setup::run_program(program_main, argc, argv);
}
