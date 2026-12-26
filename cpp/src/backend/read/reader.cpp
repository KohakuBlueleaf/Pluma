#include "bolt/backend/read/reader.hpp"
#include "run/walk.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "bolt/backend/channels/channels.hpp"
#include "bolt/backend/read/angular.hpp"
#include "bolt/backend/read/entry_light.hpp"
#include "bolt/backend/read/front/complement.hpp"
#include "bolt/backend/read/front/lamps/lamps.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"

namespace bolt {

    using namespace line_keys;

    Reader::Reader(const Carrier& carrier, const ReadInputs& inputs, const ReadOptions& options)
        : carrier_(carrier), in_(inputs), options_(options),
          connector_(carrier, inputs.lamps == nullptr ? nullptr : inputs.lamps->sky),
          lights_(carrier, inputs.light_maps, inputs.edge, inputs.patch_split, options.direct) {
        if (options.strategy == ReadStrategy::QUILL) {
            throw std::invalid_argument("quill reads the scattered light from places that look out on it once it is "
                                        "driven: only the frame that "
                                        "solves and reads at once has them (render_gaze by=fused)");
        }
        if (((hybrid() || flight()) && (options.push != 1 || options.gather != GatherMode::SPLIT || inputs.split)) ||
            (options.strategy == ReadStrategy::FIELD && options.push != 0)) {
            throw std::invalid_argument("hybrid/flight need an unprojected one-push split; field needs push=0");
        }
        if (flight() && !options.chart_read) {
            throw std::invalid_argument(
                "flight reads its complement on the surface charts: chart_read=false is refused");
        }
        lights_.index_cost(prepared_);
        surface_sources_ = front::surface_sources(carrier);
        if (options.lamp_draws > 0) {
            lamps_by_place_ = std::make_shared<const front::Lamps>(carrier_, lights_, options_, inputs.lamps);
            if (!lamps_by_place_->by_place()) {
                lamps_by_place_.reset();
            }
        }
        if (!in_.scene || !in_.solution) {
            throw std::invalid_argument("read: the scene and the solution are given");
        }
        if (options.g < 1 || options.g_direct < 1 || options.g_direct_surface < 1 || options.max_events < 1 ||
            options.max_steps < 1) {
            throw std::invalid_argument("read: g, g_direct, g_direct_surface, max_events and max_steps are counts of 1 "
                                        "or more (the last two are the scene's: the cut of its largest albedo, not a "
                                        "default of the reader)");
        }
        if (options.max_read_events < 0) {
            throw std::invalid_argument("read: the cap of a path's events (me) is 0 (none) or a count");
        }
        if (options.sky_draws < 4 || options.sky_draws > 256 || (options.sky_draws & (options.sky_draws - 1)) != 0) {
            throw std::invalid_argument(
                "read: skyn, the draws of the broad part of a source, is a power of two from 4 to 256");
        }
        if (options.sky_look < 0) {
            throw std::invalid_argument(
                "read: skylook, the draws of the sky for one line that looks for it, is a count");
        }
        if (options.part_draws < 1) {
            throw std::invalid_argument("read: partdraws, the draws of a source seen in part, is a count of 1 or more");
        }
        if (options.gather == GatherMode::ANGULAR &&
            (!inputs.angular || inputs.angular->carrier != &carrier || !inputs.solution ||
             inputs.angular->solution != inputs.solution || options.push < 1 ||
             (inputs.projection && !inputs.projection->matches(*inputs.solution)))) {
            throw std::invalid_argument("angular read requires matching frame and positive push");
        }
        // A cell the solution does not hold is met by the readers whose events are read one by one; those that share
        // or tabulate what several events read have no place for a weight that was not answered.
        if (inputs.known != nullptr) {
            if (inputs.known->size() != static_cast<std::size_t>(carrier.count())) {
                throw std::invalid_argument("read: `known` is by cell of the carrier");
            }
            const bool tabulated = options.push > 0 && options.gather == GatherMode::ANGULAR;
            const auto lacks = [](char held) { return held != ReadInputs::KNOWN; };
            if (inputs.unanswered == nullptr && std::find(inputs.known->begin(), inputs.known->end(),
                                                          char(ReadInputs::PARTLY_KNOWN)) != inputs.known->end()) {
                throw std::invalid_argument("read: a partly known cell needs `unanswered`");
            }
            if (std::any_of(inputs.known->begin(), inputs.known->end(), lacks) &&
                (hybrid() || tabulated || inputs.split)) {
                throw std::invalid_argument("read: a solution of only some cells is read by ray, flight, field, "
                                            "rank or lines");
            }
        }
        if (options.shell < 1 || options.shell > 16 || (options.shell != 1 && options.gather != GatherMode::SPLIT)) {
            throw std::invalid_argument("shell requires split and a weight bound from 1 to 16");
        }
        if (options.gather == GatherMode::SPLIT && options.g > (std::numeric_limits<int>::max() - 16) / 4 / options.g) {
            throw std::invalid_argument("split proposal count exceeds int");
        }
        if (options.gather == GatherMode::SPLIT &&
            (options.push != 1 || options.lobes < 0 || (inputs.split && inputs.split->owner != inputs.solution))) {
            throw std::invalid_argument("split requires one push, nonnegative lobes and a matching field");
        }
        if ((options.gather == GatherMode::RANK || options.gather == GatherMode::ANGULAR) &&
            options.g > std::numeric_limits<int>::max() / options.g) {
            throw std::invalid_argument("read: the rank lattice needs g squared to fit in int");
        }
        if (options.gather == GatherMode::ANGULAR && options.push == 2 &&
            options.g > std::numeric_limits<int>::max() / 4 / options.g) {
            throw std::invalid_argument("read: the paired angular budget needs 4*g*g to fit in int");
        }
        const AssembledScene& scene = *in_.scene;
        if (scene.cell_entries.size() != static_cast<std::size_t>(carrier.count())) {
            throw std::invalid_argument("read: the assembly is not of the carrier's cells");
        }
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            const std::size_t i = static_cast<std::size_t>(c);
            locators_.push_back(cell.geometry.has_region()
                                    ? std::make_unique<EntryLocator>(cell.geometry, scene.cell_entries[i])
                                    : nullptr);
            recon_.push_back(cell.geometry.has_region()
                                 ? std::make_unique<Reconstruction>(cell.geometry, scene.cell_entries[i])
                                 : nullptr);
            product_names_.push_back(cell.callbacks.product_names());
            if (cell.abilities.has(Ability::EMPTY)) {
                empty_ = c;
            }
            if (cell.source.present() && (!cell.source.toward || cell.source.volume)) {
                connectable_ = false;
            }
        }
        // The reconstruction joins across the border of a part where the light is continuous, that is,
        // unless one side can never be lit: a piece is dark when all its entries are structurally dark
        // (the frame's pass over the operators; FieldSolution::dark).
        for (int c = 0; c < carrier.count(); ++c) {
            const std::size_t i = static_cast<std::size_t>(c);
            if (recon_[i]) {
                recon_[i]->join_lit(*in_.solution, scene.numbering, i);
            }
        }
    }

    // Whether the emission a cell gives a line is counted by the line: not when the line is connected,
    // that is, when the event it left took the sources' emission term itself (a map or a connection:
    // formulation 9.3.1) and nothing has turned it since; a source with no `toward` is never taken by
    // the event, so the line counts it where it meets it. Nor is what a medium emits (Source::volume): the
    // value of a collision is counted without this question.
    bool Reader::counted(const Packet& p, int cell) const {
        return !(p.connected && static_cast<bool>(carrier_.cell(cell).source.toward));
    }


    Colour Reader::run(Packet p, Run& r, bool bare) const {
        return Walk(*this, std::move(p), r, bare).run();
    }

    void Reader::prepare() {
        prepared_ = ReadStats{};
        if (chart_read())
            prepare_surface();
        lights_.index_cost(prepared_);
    }

    Colour Reader::sample(const CarryCamera& camera, int i, int j, int s, ReadStats* stats, LookupTally* tally) const {
        Run r;
        r.stats = stats;
        r.tally = tally;
        const std::uint64_t pixel =
            static_cast<std::uint64_t>(j) * static_cast<std::uint64_t>(camera.width) + static_cast<std::uint64_t>(i);
        r.stream = mix64(pixel ^ mix64(options_.stream));
        r.sample = static_cast<std::uint64_t>(s);
        Packet p;
        ++stats->primary_walks;
        p.point = camera.position;
        p.direction = camera.direction(i, j);
        p.key = mix64(r.stream ^ mix64(r.sample + 1));
        const int inside = carrier_.inside(camera.position);
        if (inside >= 0) {
            p.at = Packet::At::INSIDE;
            p.cell = inside;
        }
        r.stack.push_back(p);
        Colour L{};
        while (!r.stack.empty()) {
            Packet next = r.stack.back();
            r.stack.pop_back();
            L = L + run(next, r, false);
        }
        return L;
    }

    Colour Reader::sample_meeting(const FirstMeeting& meeting, std::uint64_t line, int rep, ReadStats* stats,
                                  LookupTally* tally, SpatialSample* sample) const {
        if (sample) {
            *sample = {};
        }
        const Colour result = trace_meeting(meeting, line, rep, stats, tally, sample, options_.stream);
        if (sample && hybrid() && !chart_read() && sample->cell >= 0 &&
            (mix64(line ^ 0x8d50479fe139211dULL) & 31) == 0) {
            SpatialSample pilot;
            ++stats->spatial_pilots;
            trace_meeting(meeting, line, rep, stats, nullptr, &pilot, options_.stream + 0x6ef2b402fb3eda11ULL);
            sample->decide(pilot);
        }
        return result;
    }

    // The packet of a camera line that starts at its first meeting, and the run's entry hint.
    Reader::Packet Reader::meeting_packet(const FirstMeeting& meeting, Run& r, ReadStats* stats) const {
        Packet p;
        p.point = meeting.origin;
        p.direction = meeting.direction;
        p.key = mix64(r.stream ^ mix64(r.sample + 1));
        if (meeting.cell < 0) {
            // Nothing is met: the line is the empty space's.
            p.at = Packet::At::EMPTY;
            p.leaves = true;
        } else if (meeting.entered) {
            r.entry_hint = meeting.visibility_hint;
            p.at = Packet::At::ENTER;
            p.cell = meeting.cell;
            p.face = meeting.face;
            p.st = meeting.st;
            p.point = meeting.point;
            p.since = meeting.distance;
        } else if (meeting.inside == meeting.cell) {
            p.at = Packet::At::INSIDE;
            p.cell = meeting.cell;
        } else {
            // The pencil gave no entry: the line is walked from the camera.
            stats->walked_from_camera += 1;
            ++stats->primary_walks;
            if (meeting.inside >= 0) {
                p.at = Packet::At::INSIDE;
                p.cell = meeting.inside;
            }
        }
        return p;
    }

    Colour Reader::trace_meeting(const FirstMeeting& meeting, std::uint64_t line, int rep, ReadStats* stats,
                                 LookupTally* tally, SpatialSample* sample, std::uint64_t stream) const {
        if (parted() || flight()) {
            throw std::logic_error("read: Ray and Flight go by their halves (ray_read.hpp, flight_read.hpp)");
        }
        Run r;
        r.receiver = sample;
        r.stats = stats;
        r.lookup = true;
        r.sky = meeting.sky.present() ? &meeting.sky : nullptr;
        r.tally = tally;
        r.stream = mix64(line ^ mix64(stream));
        r.sample = static_cast<std::uint64_t>(rep);
        const auto draws_before = stats->area_draws;
        r.stack.push_back(meeting_packet(meeting, r, stats));
        Colour L{};
        while (!r.stack.empty()) {
            Packet next = r.stack.back();
            r.stack.pop_back();
            const Colour part = run(next, r, false);
            if (r.probe && next.reader) {
                sample->continuation = sample->continuation + part;
            }
            L = L + part;
        }
        if (tally && stats->area_draws != draws_before) {
            tally->random = true;
        }
        return L;
    }

    ReadPicture read_render(const Reader& reader, const CarryCamera& camera, int samples) {
        ReadPicture out;
        out.width = camera.width;
        out.height = camera.height;
        out.samples = samples;
        const int n = camera.width * camera.height;
        out.mean.assign(static_cast<std::size_t>(3 * n), 0.0);
        out.error.assign(static_cast<std::size_t>(3 * n), 0.0);
        out.sumsq.assign(static_cast<std::size_t>(3 * n), 0.0);
        out.value.assign(static_cast<std::size_t>(3 * n), 0.0);
        out.carried.assign(static_cast<std::size_t>(3 * n), 0.0);
#pragma omp parallel
        {
            ReadStats local;
#pragma omp for schedule(dynamic, 16)
            for (int p = 0; p < n; ++p) {
                const int i = p % camera.width, j = p / camera.width;
                Colour sum{}, sq{};
                LookupTally tally;
                for (int s = 0; s < samples; ++s) {
                    const Colour c = reader.sample(camera, i, j, s, &local, &tally);
                    sum = sum + c;
                    sq = sq + c * c;
                }
                for (int ch = 0; ch < 3; ++ch) {
                    const Real m = sum[ch] / samples;
                    const Real var =
                        samples > 1 ? std::max<Real>(0.0, sq[ch] / samples - m * m) * samples / (samples - 1) : 0.0;
                    out.mean[static_cast<std::size_t>(3 * p + ch)] = m;
                    out.sumsq[static_cast<std::size_t>(3 * p + ch)] = sq[ch];
                    out.value[static_cast<std::size_t>(3 * p + ch)] = tally.value[ch] / samples;
                    out.carried[static_cast<std::size_t>(3 * p + ch)] = tally.carried[ch] / samples;
                    out.error[static_cast<std::size_t>(3 * p + ch)] = std::sqrt(var / samples);
                }
            }
#pragma omp critical
            out.stats.add(local);
        }
        return out;
    }

}  // namespace bolt
