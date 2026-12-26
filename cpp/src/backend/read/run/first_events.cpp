#include "packet.hpp"

#include <chrono>

#include "bolt/core/keyed.hpp"

namespace bolt {

    Reader::SkyFirstEvents Reader::certify_first_events(int lines, const std::function<FirstMeeting(int)>& meeting,
                                                        ReadStats* stats) const {
        SkyFirstEvents out;
        const std::vector<SkyBeam>& beams = lights_.sky_beams();
        if (beams.empty() || options_.arrival != ArrivalMode::MAP || lines <= 0) {
            return out;
        }
        const auto clock = [] { return std::chrono::steady_clock::now(); };
        const auto nanoseconds = [](auto from, auto to) {
            return static_cast<long long>(std::chrono::duration_cast<std::chrono::nanoseconds>(to - from).count());
        };
        const auto start = clock();
        const std::size_t words = (beams.size() + 63) / 64, count = static_cast<std::size_t>(lines);
        std::vector<std::uint64_t> entered(count * words, 0);
        std::vector<Run::FirstEvent> found(count);
        ReadStats walked;
#pragma omp parallel
        {
            ReadStats local;
#pragma omp for schedule(dynamic, 16)
            for (int q = 0; q < lines; ++q) {
                const FirstMeeting m = meeting(q);
                if (m.cell < 0) {
                    continue;
                }
                // The run the read makes of this line (the keys of replicate 0), to the first event.
                Run r;
                r.lookup = true;
                r.stats = &local;
                r.stream = mix64(static_cast<std::uint64_t>(q) ^ mix64(options_.stream));
                r.sample = 0;
                r.walk = &found[static_cast<std::size_t>(q)];
                r.walk->entered = &entered[static_cast<std::size_t>(q) * words];
                run(meeting_packet(m, r, &local), r, false);
            }
#pragma omp critical
            {
                // What the walk did for the read at large (the per-patch list's probes and their look-ups, the
                // edge ramp's reads) is the read's; the walk's own steps are the stage's.
                walked.map_asked += local.map_asked;
                walked.map_seen += local.map_seen;
                walked.map_hidden += local.map_hidden;
                walked.map_unsure += local.map_unsure;
                walked.patch_probes += local.patch_probes;
                walked.patch_unsure += local.patch_unsure;
                walked.edge_search_reads += local.edge_search_reads;
                walked.edge_area_reads += local.edge_area_reads;
                if (walked.map_reasons.size() < local.map_reasons.size()) {
                    walked.map_reasons.resize(local.map_reasons.size(), 0);
                }
                for (std::size_t k = 0; k < local.map_reasons.size(); ++k) {
                    walked.map_reasons[k] += local.map_reasons[k];
                }
            }
        }
        // The events that have a beam entered, in the order of the lines.
        std::vector<SkyEventIn> events;
        std::vector<std::uint64_t> kept;
        out.of_line.assign(count, -1);
        for (std::size_t q = 0; q < count; ++q) {
            const Run::FirstEvent& f = found[q];
            bool any = false;
            for (std::size_t w = 0; w < words && f.found; ++w) {
                any = any || entered[q * words + w] != 0;
            }
            if (!any) {
                continue;
            }
            out.of_line[q] = static_cast<int>(events.size());
            events.push_back({f.cell, f.point, f.normal});
            out.cell.push_back(f.cell);
            out.point.push_back(f.point);
            out.key.push_back(f.key);
            kept.insert(kept.end(), entered.begin() + static_cast<std::ptrdiff_t>(q * words),
                        entered.begin() + static_cast<std::ptrdiff_t>((q + 1) * words));
        }
        const auto walk_end = clock();
        SkyCounts counts;
        out.bits = certify_sky(beams, events, kept, &counts);
        counts.walk_nanoseconds = nanoseconds(start, walk_end);
        counts.stage_nanoseconds = nanoseconds(walk_end, clock());
        if (stats != nullptr) {
            stats->add(walked);
            stats->sky.add(counts);
        }
        return out;
    }

    SkyEvent Reader::SkyFirstEvents::event(int line) const {
        SkyEvent e;
        if (line < 0 || static_cast<std::size_t>(line) >= of_line.size() ||
            of_line[static_cast<std::size_t>(line)] < 0) {
            return e;
        }
        const std::size_t k = static_cast<std::size_t>(of_line[static_cast<std::size_t>(line)]),
                          at = k * static_cast<std::size_t>(bits.words);
        e.cell = cell[k];
        e.point = point[k];
        e.key = key[k];
        e.lit = &bits.lit[at];
        e.dark = &bits.dark[at];
        e.clear = &bits.clear[at];
        return e;
    }

}  // namespace bolt
