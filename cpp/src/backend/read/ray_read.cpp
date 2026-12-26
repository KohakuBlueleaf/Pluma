#include "bolt/backend/read/ray_read.hpp"

#include <algorithm>
#include <chrono>
#include <memory>

#include <omp.h>

#include "bolt/backend/read/camera/picture.hpp"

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
                      front::OpenSky* first_sky, front::OpenSky* other_sky, const front::KnownLamps* lamps,
                      front::OpenPlaces* places) {
        const auto serve = [&](const front::Landing& from, std::size_t line, ReadStats& stats, front::OpenSky* sky,
                               int p, bool first) {
            if (places == nullptr) {
                world.serve(from, line, record, stats, sky);
                return;
            }
            const std::size_t before = places->events.size();
            world.serve_quill(from, line, record, stats, sky, places);
            for (std::size_t k = before; k < places->events.size(); ++k) {
                places->events[k].pixel = p;
                places->events[k].first = first;
            }
        };
        front::Landing again;
        std::size_t line = 0;
        for (int p = begin; p < end; ++p) {
            for (int k = 0; k < out.lattice * out.lattice; ++k) {
                serve(landed, line++, counts.first, first_sky, p, true);
                // A line that drew no number has one answer for all repetitions.
                for (int r = 1; r < out.reps && record.lines.back().random; ++r) {
                    const int q = line_of(camera, out, p, k);
                    again.clear();
                    world.land(camera.first_meeting(q, world.cells()), static_cast<std::uint64_t>(q), r, again,
                               counts.repeated);
                    if (lamps != nullptr) {
                        lamps->recognise(p, again);
                    }
                    serve(again, 0, counts.repeated, other_sky, p, false);
                    ++counts.repeats;
                }
            }
        }
    }

    std::unique_ptr<const front::KnownLamps> known_lamps(const Carrier& carrier, const ReadOptions& options,
                                                         const front::LampIndex* index, const LookupPicture& out,
                                                         int block, std::vector<front::Landing>& landings) {
        if (options.lamp_tile <= 0) {
            return nullptr;
        }
        auto lamps = std::make_unique<front::KnownLamps>(
            carrier, index == nullptr ? nullptr : index->index, options.lamp_tile, options.lamp_draws, options.sky_side,
            options.sky_draws, options.mirror_images,
            front::GroupTrials{options.part_draws, front::takes_each_lamp(carrier, options, index), options.sky_look});
        lamps->learn(landings, out.width, out.lattice * out.lattice, block, index == nullptr ? nullptr : &index->seen);
        return lamps;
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
        std::vector<front::Landing> landings(static_cast<std::size_t>(blocks));
        using Clock = std::chrono::steady_clock;
        const auto seconds = [](Clock::time_point from, Clock::time_point to) {
            return std::chrono::duration<Real>(to - from).count();
        };
        const auto start = Clock::now();
#pragma omp parallel
        {
            RayCounts counts;
            std::size_t held = 0, most = 0;
#pragma omp for schedule(dynamic, 1)
            for (int block = 0; block < blocks; ++block) {
                front::Landing& landed = landings[static_cast<std::size_t>(block)];
                land_pixels(world, camera, block * BLOCK, std::min(n, (block + 1) * BLOCK), out, landed, counts);
                held += landed.bytes();
                most = std::max(most, landed.bytes());
            }
#pragma omp critical
            {
                out.stats.add(counts.first);
                out.lines += counts.lines;
                out.halves.landing += held;
                out.halves.landing_block = std::max(out.halves.landing_block, most);
            }
        }
        const std::unique_ptr<const front::KnownLamps> lamps =
            known_lamps(carrier, options, in.lamps, out, BLOCK, landings);
        // (Its seconds are those of all threads.)
        out.halves.land = seconds(start, Clock::now()) * static_cast<Real>(omp_get_max_threads());
        out.halves.ask = out.halves.land;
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
                const auto begun = Clock::now();
                front::Landing& landed = landings[static_cast<std::size_t>(block)];
                serve_pixels(world, camera, begin, end, out, landed, record, counts, nullptr, nullptr, lamps.get());
                landed = {};
                const auto asked = Clock::now();
                spent.ask += seconds(begun, asked);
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
                out.halves.light += spent.light;
                out.halves.instrument += spent.instrument;
                out.halves.record += spent.record;
                out.halves.block = std::max(out.halves.block, spent.block);
            }
        }
    }

}  // namespace bolt
