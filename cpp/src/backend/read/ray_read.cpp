#include "bolt/backend/read/ray_read.hpp"

#include <algorithm>
#include <chrono>

#include "bolt/backend/read/picture.hpp"

namespace bolt {

    namespace {

        // Line k of pixel p, by its number among the camera's.
        int line_of(const CameraLines& camera, const LookupPicture& out, int p, int k) {
            const int i = (p % out.width) * out.lattice + k % out.lattice,
                      j = (p / out.width) * out.lattice + k / out.lattice;
            return j * camera.fine.width + i;
        }

    }  // namespace

    void land_pixels(const front::World& world, const CameraLines& camera, int begin, int end, LookupPicture& out,
                     front::Landing& landed, RayCounts& counts) {
        for (int p = begin; p < end; ++p) {
            for (int k = 0; k < out.lattice * out.lattice; ++k) {
                const int q = line_of(camera, out, p, k);
                const FirstMeeting m = camera.first_meeting(q, world.cells());
                if (k == 0) {
                    out.cell[static_cast<std::size_t>(p)] = m.cell;
                }
                world.land(m, static_cast<std::uint64_t>(q), 0, landed, counts.first);
                ++counts.lines;
            }
        }
    }

    void serve_pixels(const front::World& world, const CameraLines& camera, int begin, int end,
                      const LookupPicture& out, const front::Landing& landed, front::Record& record, RayCounts& counts,
                      front::OpenSky* first_sky, front::OpenSky* other_sky) {
        front::Landing again;
        std::size_t line = 0;
        for (int p = begin; p < end; ++p) {
            for (int k = 0; k < out.lattice * out.lattice; ++k) {
                world.serve(landed, line++, record, counts.first, first_sky);
                // A line that drew no number has one answer for all repetitions.
                for (int r = 1; r < out.reps && record.lines.back().random; ++r) {
                    const int q = line_of(camera, out, p, k);
                    again.clear();
                    world.land(camera.first_meeting(q, world.cells()), static_cast<std::uint64_t>(q), r, again,
                               counts.repeated);
                    world.serve(again, 0, record, counts.repeated, other_sky);
                    ++counts.repeats;
                }
            }
        }
    }

    void ask_pixels(const front::World& world, const CameraLines& camera, int begin, int end, LookupPicture& out,
                    front::Record& record, RayCounts& counts, LookupPicture::Halves* spent) {
        using Clock = std::chrono::steady_clock;
        const auto seconds = [](Clock::time_point from, Clock::time_point to) {
            return std::chrono::duration<Real>(to - from).count();
        };
        front::Landing landed;
        const auto start = Clock::now();
        land_pixels(world, camera, begin, end, out, landed, counts);
        const auto all_landed = Clock::now();
        serve_pixels(world, camera, begin, end, out, landed, record, counts);
        if (spent != nullptr) {
            spent->land += seconds(start, all_landed);
            spent->ask += seconds(start, Clock::now());
            spent->landing += landed.bytes();
            spent->landing_block = std::max(spent->landing_block, landed.bytes());
        }
    }

    void read_record(const front::Light& light, const front::Control* control, const front::Record& record,
                     std::vector<LineAnswer>& answers, RayCounts& counts) {
        for (std::size_t l = 0; l < record.lines.size(); ++l) {
            answers.push_back(
                light.read(record, l, control, record.lines[l].repetition == 0 ? counts.first : counts.repeated));
        }
    }

    void ray_render(const Reader& reader, const Carrier& carrier, const CameraLines& camera, LookupPicture& out) {
        constexpr int BLOCK = 64;
        const ReadInputs& in = reader.inputs();
        const ReadOptions& options = reader.options();
        const front::World world(carrier,
                                 {in.scene, &reader.light_maps(), in.channels, in.known, in.lamps,
                                  in.unfound != nullptr, in.unfound != nullptr ? &in.unfound->arrivals : nullptr},
                                 options);
        const front::Light light(carrier, {in.scene, in.solution, in.known, in.unanswered, in.unfound}, options);
        const front::Control control(*in.scene, *in.solution, options.shell);
        const front::Control* const controlled = options.shell > 1 ? &control : nullptr;
        const int n = out.width * out.height, blocks = (n + BLOCK - 1) / BLOCK;
        using Clock = std::chrono::steady_clock;
        const auto seconds = [](Clock::time_point from, Clock::time_point to) {
            return std::chrono::duration<Real>(to - from).count();
        };
#pragma omp parallel
        {
            RayCounts counts;
            LookupPicture::Halves spent;
            front::Record record;
            std::vector<LineAnswer> answers;
#pragma omp for schedule(dynamic, 1)
            for (int block = 0; block < blocks; ++block) {
                const int begin = block * BLOCK, end = std::min(n, begin + BLOCK);
                record.clear();
                answers.clear();
                ask_pixels(world, camera, begin, end, out, record, counts, &spent);
                const auto asked = Clock::now();
                read_record(light, controlled, record, answers, counts);
                const auto read = Clock::now();
                weigh_pixels(answers, begin, end, out);
                spent.instrument += seconds(read, Clock::now());
                spent.light += seconds(asked, read);
                spent.record += record.bytes();
                spent.block = std::max(spent.block, record.bytes());
            }
#pragma omp critical
            {
                out.stats.add(counts.first);
                out.repeated_stats.add(counts.repeated);
                out.lines += counts.lines;
                out.repeated_lines += counts.repeats;
                out.halves.ask += spent.ask;
                out.halves.land += spent.land;
                out.halves.landing += spent.landing;
                out.halves.landing_block = std::max(out.halves.landing_block, spent.landing_block);
                out.halves.light += spent.light;
                out.halves.instrument += spent.instrument;
                out.halves.record += spent.record;
                out.halves.block = std::max(out.halves.block, spent.block);
            }
        }
    }

}  // namespace bolt
