#include "bolt/backend/read/flight_read.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <memory>
#include <stdexcept>

#include <omp.h>

#include "repetition.hpp"
#include "spatial/calibration.hpp"
#include "spatial/transport.hpp"

namespace bolt {

    namespace {

        using Clock = std::chrono::steady_clock;
        Real seconds(Clock::time_point from, Clock::time_point to) {
            return std::chrono::duration<Real>(to - from).count();
        }

    }  // namespace

    FlightLines::FlightLines(const CameraLines& camera, LookupPicture& out) : camera_(camera), out_(out) {
        const auto lines = static_cast<std::size_t>(camera.fine.width) * static_cast<std::size_t>(camera.fine.height);
        answers_.resize(lines);
        receivers_.resize(lines);
        if (out.reps > 1) {
            events_.resize(lines);
            lights_.resize(lines);
        }
    }

    FlightLines::~FlightLines() = default;

    void FlightLines::take_nodes(const Carrier& cells, const std::vector<char>* known) {
        layout_ = std::make_unique<const BroadLayout>(cells, known);
    }

    int FlightLines::line_of(int p, int k) const {
        const int i = (p % out_.width) * out_.lattice + k % out_.lattice,
                  j = (p / out_.width) * out_.lattice + k / out_.lattice;
        return j * camera_.fine.width + i;
    }

    std::size_t FlightLines::bytes() const {
        return answers_.size() * sizeof(LineAnswer) + receivers_.size() * sizeof(BroadReceiver) +
               events_.size() * sizeof(front::KeptEvent) + lights_.size() * sizeof(front::KeptLight);
    }

    void FlightLines::land(const front::World& world, int begin, int end, front::Landing& landed, ReadStats& stats) {
        for (int p = begin; p < end; ++p) {
            for (int k = 0; k < out_.lattice * out_.lattice; ++k) {
                const int q = line_of(p, k);
                const FirstMeeting meeting = camera_.first_meeting(q, world.cells());
                if (k == 0) {
                    out_.cell[static_cast<std::size_t>(p)] = meeting.cell;
                }
                world.land(meeting, static_cast<std::uint64_t>(q), 0, landed, stats);
            }
        }
    }

    void FlightLines::serve(const front::World& world, int rep, int begin, int end, const front::Landing& landed,
                            front::Record& record, ReadStats& stats, front::OpenSky* later,
                            const front::KnownLamps* lamps) {
        front::Landing anew;
        std::size_t next = 0;
        for (int p = begin; p < end; ++p) {
            for (int k = 0; k < out_.lattice * out_.lattice; ++k) {
                const int q = line_of(p, k);
                const auto key = static_cast<std::uint64_t>(q);
                front::KeptEvent* const kept = events_.empty() ? nullptr : &events_[static_cast<std::size_t>(q)];
                if (rep == 0) {
                    world.serve(landed, next++, record, stats, later, kept);
                } else if (kept->cell >= 0) {
                    const SkyEvent sky = camera_.sky.event(q);
                    world.serve_again(*kept, key, rep, sky.present() ? &sky : nullptr, record, stats, later);
                } else {
                    anew.clear();
                    world.land(camera_.first_meeting(q, world.cells()), key, rep, anew, stats);
                    if (lamps != nullptr) {
                        lamps->recognise(p, anew);
                    }
                    world.serve(anew, 0, record, stats, later);
                }
            }
        }
    }

    void FlightLines::read(const front::FlightLight& light, int rep, int begin, int end, const front::Record& record,
                           ReadStats& stats) {
        const int lines = out_.lattice * out_.lattice;
        const Vec3 forward = normalize(camera_.fine.forward);
        std::size_t l = 0;
        for (int p = begin; p < end; ++p) {
            for (int k = 0; k < lines; ++k, ++l) {
                const auto q = static_cast<std::size_t>(line_of(p, k));
                // (What was kept of a line that lands anew is not looked at.)
                front::KeptLight* const kept = lights_.empty() ? nullptr : &lights_[q];
                front::KeptLight own;
                front::FlightAnswer a =
                    light.read(record, l, rep == 0 || (kept != nullptr && events_[q].cell >= 0) ? kept : &own, stats);
                BroadReceiver& to = receivers_[q];
                to = {};
                if (a.receives) {
                    const front::FlightReceiver& at = record.receivers[l];
                    to.cell = at.cell;
                    to.chart = at.chart;
                    to.local = at.local;
                    to.mass = surface_of_line(at.position, at.normal, camera_.fine.position, forward);
                    to.open = at.open;
                    to.field = a.field;
                    to.continuation = a.continuation;
                }
                to.light = a.line.value;
                out_.path[static_cast<std::size_t>(p)] |= a.line.path;
                answers_[q] = a.line;
            }
        }
    }

    void FlightLines::finish(int rep, ReadStats& stats, KeptCalibration* kept) {
        if (!layout_) {
            throw std::logic_error("flight: the calibration has no nodes (take_nodes)");
        }
        BroadNodes nodes(*layout_);
        nodes.fill(receivers_, stats);
        if (kept != nullptr) {
            kept->pitch = layout_->pitch;
            kept->stretched = layout_->barriers;
            for (const BroadReceiver& r : receivers_) {
                kept->receivers.push_back(
                    {r.cell, r.chart, r.open, r.local, r.mass, r.field, r.continuation, r.light, {}});
            }
            nodes.each([&](const std::array<int, 5>& key, const BroadNode& n) {
                kept->nodes.push_back(
                    {key[0], key[1], {key[2], key[3], key[4]}, {n.response(0), n.response(1), n.response(2)}});
            });
        }
        nodes.apply(receivers_, stats);
        for (std::size_t k = 0; kept != nullptr && k < receivers_.size(); ++k) {
            kept->receivers[k].after = receivers_[k].light;
        }
        struct OfLine {
            const Colour& value;
            const LookupTally& tally;
        };
        add_repetition(out_, rep, [&](int q) {
            const auto k = static_cast<std::size_t>(q);
            return OfLine{receivers_[k].light, answers_[k].tally};
        });
        (rep == 0 ? out_.lines : out_.repeated_lines) += static_cast<long>(answers_.size());
    }

    void flight_render(const Reader& reader, const Carrier& carrier, const CameraLines& camera, LookupPicture& out) {
        constexpr int BLOCK = 64;
        const ReadInputs& in = reader.inputs();
        const ReadOptions& options = reader.options();
        static const front::Complement none;
        const front::Complement& complement = in.complement != nullptr ? *in.complement : none;
        front::WorldInputs world_in;
        world_in.scene = in.scene;
        world_in.maps = &reader.light_maps();
        world_in.channels = in.channels;
        world_in.known = in.known;
        world_in.lamps = in.lamps;
        world_in.unfound = in.unfound != nullptr;
        world_in.arrivals = in.unfound != nullptr ? &in.unfound->arrivals : nullptr;
        const front::ScatteredBefore before = front::said_of(complement);
        world_in.scattered = &before;
        world_in.nothing_turns = complement.nothing_turns;
        const front::World world(carrier, world_in, options);
        const front::Scattered scattered(carrier, complement);
        const front::FlightLight light(carrier, {in.scene, in.solution, in.known, in.unanswered, in.unfound}, scattered,
                                       options);
        FlightLines lines(camera, out);
        lines.take_nodes(carrier, in.known);
        const int n = out.width * out.height, blocks = (n + BLOCK - 1) / BLOCK;
        std::vector<front::Landing> landings(static_cast<std::size_t>(blocks));
        const auto begun = Clock::now();
#pragma omp parallel
        {
            ReadStats local;
            std::size_t held = 0, most = 0;
#pragma omp for schedule(dynamic, 1)
            for (int block = 0; block < blocks; ++block) {
                front::Landing& landed = landings[static_cast<std::size_t>(block)];
                lines.land(world, block * BLOCK, std::min(n, (block + 1) * BLOCK), landed, local);
                held += landed.bytes();
                most = std::max(most, landed.bytes());
            }
#pragma omp critical
            {
                out.stats.add(local);
                out.halves.landing += held;
                out.halves.landing_block = std::max(out.halves.landing_block, most);
            }
        }
        const std::unique_ptr<const front::KnownLamps> lamps =
            known_lamps(carrier, options, in.lamps, out, BLOCK, landings);
        // (Its seconds are those of all threads.)
        out.halves.land = seconds(begun, Clock::now()) * static_cast<Real>(omp_get_max_threads());
        out.halves.ask = out.halves.land;
        const front::Landing no_landing;
        for (int rep = 0; rep < out.reps; ++rep) {
            ReadStats& stats = rep == 0 ? out.stats : out.repeated_stats;
#pragma omp parallel
            {
                ReadStats local;
                LookupPicture::Halves spent;
                front::Record record;
#pragma omp for schedule(dynamic, 1)
                for (int block = 0; block < blocks; ++block) {
                    const int begin = block * BLOCK, end = std::min(n, begin + BLOCK);
                    record.clear();
                    const auto start = Clock::now();
                    front::Landing& landed = landings[static_cast<std::size_t>(block)];
                    lines.serve(world, rep, begin, end, rep == 0 ? landed : no_landing, record, local, nullptr,
                                lamps.get());
                    landed = {};
                    const auto asked = Clock::now();
                    spent.ask += seconds(start, asked);
                    lines.read(light, rep, begin, end, record, local);
                    spent.light += seconds(asked, Clock::now());
                    spent.record += record.bytes();
                    spent.block = std::max(spent.block, record.bytes());
                }
#pragma omp critical
                {
                    stats.add(local);
                    out.halves.ask += spent.ask;
                    out.halves.light += spent.light;
                    out.halves.record += spent.record;
                    out.halves.block = std::max(out.halves.block, spent.block);
                }
            }
            const auto start = Clock::now();
            lines.finish(rep, stats);
            out.halves.instrument += seconds(start, Clock::now());
        }
    }

}  // namespace bolt
