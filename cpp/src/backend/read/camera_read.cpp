#include "bolt/backend/read/camera_read.hpp"
#include "bolt/backend/read/camera_lines.hpp"
#include "bolt/backend/read/flight_read.hpp"
#include "bolt/backend/read/picture.hpp"
#include "bolt/backend/read/ray_read.hpp"
#include "repetition.hpp"
#include "site_batch.hpp"
#include "spatial/transport.hpp"
#include <cstdio>
#include "bolt/core/query_counts.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

#include "bolt/backend/pencil/regions.hpp"

namespace bolt {

    namespace {

        // A repetition is one spatial observation. Complete it before averaging subpixels or
        // updating the variance; a second repetition must never contribute to the first fit.
        void spatial_pass(const Reader& reader, const Carrier& carrier, const CarryCamera& fine,
                          const std::vector<int>& field_only, const std::vector<RegionEntry>& entries,
                          const Reader::SkyFirstEvents& sky, LookupPicture& out) {
            const int n = out.width * out.height, lat = out.lattice;
            std::vector<SpatialSample> samples(static_cast<std::size_t>(fine.width) * fine.height);
            const auto index = [&](int p, int u, int v) {
                return ((p / out.width) * lat + v) * fine.width + (p % out.width) * lat + u;
            };
            for (int rep = 0; rep < out.reps; ++rep) {
                ReadStats& stats = rep == 0 ? out.stats : out.repeated_stats;
#pragma omp parallel
                {
                    ReadStats local;
#pragma omp for schedule(dynamic, 8)
                    for (int p = 0; p < n; ++p) {
                        const long lookups = local.lookup_events, fallbacks = local.fallback_events,
                                   faces = local.table_reads, walked = local.walked_from_camera;
                        auto& bits = out.path[p];
                        for (int v = 0; v < lat; ++v) {
                            for (int u = 0; u < lat; ++u) {
                                const int q = index(p, u, v);
                                auto& sample = samples[q];
                                FirstMeeting m = meeting_of(carrier, out.map, field_only, entries, q, fine.position,
                                                            fine.direction(q % fine.width, q / fine.width));
                                m.sky = sky.event(q);
                                if (u == 0 && v == 0) {
                                    out.cell[p] = m.cell;
                                }
                                sample.result =
                                    reader.sample_meeting(m, q, rep, &local, &sample.tally, nullptr, &sample);
                            }
                        }
                        bits |= local.lookup_events > lookups ? LookupPicture::LOOKUP : 0;
                        bits |= local.fallback_events > fallbacks ? LookupPicture::LINES : 0;
                        bits |= local.table_reads > faces ? LookupPicture::FACES : 0;
                        bits |= local.walked_from_camera > walked ? LookupPicture::WALKED : 0;
                    }
#pragma omp critical
                    {
                        stats.add(local);
                    }
                }
                (rep == 0 ? out.lines : out.repeated_lines) += static_cast<long>(samples.size());
                const auto rejected = stats.spatial_rejected;
                if (reader.chart_read() && reader.hybrid())
                    compose_mixed(reader, carrier, fine, samples, stats);
                else
                    compose_spatial(carrier, fine, reader.hybrid(), samples, stats);
                // A failed group cannot publish the reduced one-direction probe. Reuse the
                // primary map and key, not the probe's tally. Charge both walks.
                if (reader.hybrid() && stats.spatial_rejected > rejected) {
#pragma omp parallel
                    {
                        ReadStats local;
#pragma omp for schedule(dynamic, 64)
                        for (int q = 0; q < static_cast<int>(samples.size()); ++q) {
                            auto& sample = samples[q];
                            if (!sample.retry) {
                                continue;
                            }
                            FirstMeeting m = meeting_of(carrier, out.map, field_only, entries, q, fine.position,
                                                        fine.direction(q % fine.width, q / fine.width));
                            m.sky = sky.event(q);
                            sample.tally = {};
                            sample.result = reader.sample_meeting(m, q, rep, &local, &sample.tally);
                        }
#pragma omp critical
                        {
                            stats.add(local);
                        }
                    }
                }
                struct OfLine {
                    const Colour& value;
                    const LookupTally& tally;
                };
                add_repetition(out, rep, [&](int q) {
                    const SpatialSample& of = samples[static_cast<std::size_t>(q)];
                    return OfLine{of.result, of.tally};
                });
            }
        }

        // Keep at most one repetition's requests. Complete every indirect term before
        // updating the pixel's statistics; averaging sites across repetitions biases the SE.
        void shared_pass(const Reader& reader, const Carrier& carrier, const CarryCamera& fine,
                         const std::vector<int>& field_only, const std::vector<RegionEntry>& entries,
                         const Reader::SkyFirstEvents& sky, LookupPicture& out) {
            const int n = out.width * out.height, lat = out.lattice;
            const Real inv = Real(1) / (lat * lat);
            const int spacing = reader.spacing();
            std::vector<SitePixel> batches(n);
            std::vector<Colour> pixels(n);
            for (int rep = 0; rep < out.reps; ++rep) {
#pragma omp parallel
                {
                    ReadStats local;
#pragma omp for schedule(dynamic, 16)
                    for (int p = 0; p < n; ++p) {
                        SiteBatch batch{batches[p]};
                        batch.pixel.requests.clear();
                        batch.pixel.sites.clear();
                        if (batch.pixel.draws) {
                            batch.pixel.draws->clear();
                        }
                        pixels[p] = {};
                        auto& bits = out.path[p];
                        const long lookups = local.lookup_events, fallbacks = local.fallback_events,
                                   faces = local.table_reads, walked = local.walked_from_camera;
                        for (int b = 0; b < lat; ++b) {
                            for (int a = 0; a < lat; ++a) {
                                const int i = (p % out.width) * lat + a, j = (p / out.width) * lat + b,
                                          q = j * fine.width + i;
                                FirstMeeting hit = meeting_of(carrier, out.map, field_only, entries, q, fine.position,
                                                              fine.direction(i, j));
                                hit.sky = sky.event(q);
                                if (!a && !b) {
                                    out.cell[p] = hit.cell;
                                }
                                const int dx = std::min(spacing, fine.width - (i - i % spacing));
                                const int dy = std::min(spacing, fine.height - (j - j % spacing));
                                batch.primary_site = (i % spacing == dx / 2 && j % spacing == dy / 2);
                                LookupTally t;
                                pixels[p] = pixels[p] + reader.sample_meeting(hit, static_cast<std::uint64_t>(q), rep,
                                                                              &local, &t, &batch);
                                if (t.random) {
                                    bits |= LookupPicture::RANDOM;
                                }
                                for (int c = 0; c < 3; ++c) {
                                    const std::size_t k = 3 * p + c;
                                    out.delta[k] += t.delta[c] * inv / out.reps;
                                    out.span[k] += t.span[c] * inv / out.reps;
                                    out.value[k] += t.value[c] * inv / out.reps;
                                    out.carried[k] += t.carried[c] * inv / out.reps;
                                    out.row_sum[k] += t.row_sum[c] * inv / out.reps;
                                }
                            }
                        }
                        bits |= local.lookup_events > lookups ? LookupPicture::LOOKUP : 0;
                        bits |= local.fallback_events > fallbacks ? LookupPicture::LINES : 0;
                        bits |= local.table_reads > faces ? LookupPicture::FACES : 0;
                        bits |= local.walked_from_camera > walked ? LookupPicture::WALKED : 0;
                    }
#pragma omp critical
                    {
                        (rep == 0 ? out.stats : out.repeated_stats).add(local);
                    }
                }
                (rep == 0 ? out.lines : out.repeated_lines) += static_cast<long>(n) * lat * lat;
                std::vector<SharedSite> sites;
                std::vector<std::span<const SiteDraw>> samples;
                std::size_t allocated = 0;
                for (const auto& b : batches) {
                    sites.insert(sites.end(), b.sites.begin(), b.sites.end());
                    if (b.draws) {
                        allocated += sizeof(*b.draws) + b.draws->capacity() * sizeof(SiteDraw);
                        if (!b.sites.empty()) {
                            const auto count = b.draws->size() / b.sites.size();
                            for (std::size_t i = 0; i < b.sites.size(); ++i) {
                                samples.emplace_back(std::span<const SiteDraw>(*b.draws).subspan(i * count, count));
                            }
                        }
                    }
                }
                const auto size = sites.size();
                SiteTree tree(std::move(sites));
                if (reader.exchange() && size) {
                    const auto counts = tree.exchange(samples);
                    if (query_counts()) {
                        std::fprintf(stderr,
                                     "EXCHANGE_COUNTS rep=%d draws=%zu visited=%ld used=%ld edges=%zu passes=8 "
                                     "draw_bytes=%zu scratch_bytes=%zu\n",
                                     rep, counts.draws, counts.visited, counts.used, counts.edges, allocated,
                                     counts.scratch_bytes + samples.capacity() * sizeof(samples[0]));
                    }
                }
                long visited = 0, used = 0, primary = 0, secondary = 0, miss = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : visited, used, primary, secondary, miss)
                for (int p = 0; p < n; ++p) {
                    auto& b = batches[p];
                    Colour value = pixels[p];
                    std::size_t index = 0;
                    for (const auto& term : b.requests) {
                        if (term.secondary) {
                            ++secondary;
                        } else {
                            ++primary;
                        }
                        const auto estimate = spacing == 1 ? std::optional<Colour>(b.sites[index++].value)
                                                           : tree.estimate(term.key, visited, used);
                        if (estimate) {
                            value = value + term.direct + term.weight * (*estimate);
                            for (int c = 0; c < 3; ++c) {
                                out.carried[3 * p + c] += term.direct[c] * inv / out.reps;
                            }
                        } else {
                            value = value + term.fallback;
                            ++miss;
                        }
                    }
                    for (int c = 0; c < 3; ++c) {
                        const auto k = 3 * p + c;
                        const Real v = value[c] * inv, step = v - out.mean[k];
                        out.mean[k] += step / (rep + 1);
                        out.error[k] += step * (v - out.mean[k]);
                        if (rep + 1 == out.reps && rep > 0) {
                            out.error[k] = std::sqrt(std::max(Real(0), out.error[k]) / rep / out.reps);
                        }
                    }
                }
                if (query_counts()) {
                    std::printf(
                        "SHARED_COUNTS rep=%d sites=%zu primary=%ld secondary=%ld fallback=%ld visited=%ld used=%ld\n",
                        rep, size, primary, secondary, miss, visited, used);
                }
            }
        }
    }  // namespace

    LookupPicture lookup_render(const Reader& reader, const Carrier& carrier, const CarryCamera& camera, int lattice,
                                int reps, PencilMode mode) {
        LookupPicture out = blank_picture(camera.width, camera.height, lattice, reps);
        CameraLines camera_lines(carrier, camera, lattice, mode, out.map, out.map_counts);
        report_queries("camera");
        out.stats.primary_walks += out.map_counts.traced_points + out.map_counts.merged_lines;
        const int n = camera.width * camera.height;
        camera_lines.prove_sky(reader, &out.stats);
        const CarryCamera& fine = camera_lines.fine;
        const std::vector<RegionEntry>& entries = camera_lines.entries;
        const std::vector<int>& field_only = camera_lines.field_only;
        const Reader::SkyFirstEvents& sky = camera_lines.sky;
        if (reader.flight()) {
            flight_render(reader, carrier, camera_lines, out);
            return out;
        }
        if ((reader.spatial() && (!reader.chart_read() || reader.hybrid()))) {
            spatial_pass(reader, carrier, fine, field_only, entries, sky, out);
            return out;
        }
        if (reader.shared()) {
            shared_pass(reader, carrier, fine, field_only, entries, sky, out);
            return out;
        }
        if (reader.parted()) {
            ray_render(reader, carrier, camera_lines, out);
            return out;
        }
        const int sub = lattice * lattice;
#pragma omp parallel
        {
            ReadStats local, repeated;
            long lines = 0, repeats = 0;
#pragma omp for schedule(dynamic, 8)
            for (int p = 0; p < n; ++p) {
                const int i = p % camera.width, j = p / camera.width;
                PixelSum pixel(reps);
                for (int b = 0; b < lattice; ++b) {
                    for (int a = 0; a < lattice; ++a) {
                        const int I = i * lattice + a, J = j * lattice + b;
                        const int q = J * fine.width + I;
                        const Vec3 d = fine.direction(I, J);
                        FirstMeeting m = meeting_of(carrier, out.map, field_only, entries, q, fine.position, d);
                        m.sky = sky.event(q);
                        if (a == 0 && b == 0) {
                            out.cell[static_cast<std::size_t>(p)] = m.cell;
                        }
                        const long used = local.observation_used, lookups = local.lookup_events,
                                   fallbacks = local.fallback_events, faces = local.table_reads,
                                   walked = local.walked_from_camera;
                        LineAnswer first;
                        first.value = reader.sample_meeting(m, static_cast<std::uint64_t>(q), 0, &local, &first.tally);
                        first.path |= local.lookup_events > lookups ? LineAnswer::LOOKUP : 0;
                        first.path |= local.fallback_events > fallbacks ? LineAnswer::LINES : 0;
                        first.path |= local.table_reads > faces ? LineAnswer::FACES : 0;
                        first.path |= local.walked_from_camera > walked ? LineAnswer::WALKED : 0;
                        first.path |= local.observation_used > used ? LineAnswer::PREDICTED : 0;
                        lines += 1;
                        pixel.add(first);
                        for (int r = 1; r < reps && first.tally.random; ++r) {
                            LineAnswer again;
                            again.value =
                                reader.sample_meeting(m, static_cast<std::uint64_t>(q), r, &repeated, &again.tally);
                            again.repetition = r;
                            pixel.add(again);
                            repeats += 1;
                        }
                    }
                }
                pixel.write(out, p, sub);
            }
#pragma omp critical
            {
                out.stats.add(local);
                out.repeated_stats.add(repeated);
                out.lines += lines;
                out.repeated_lines += repeats;
            }
        }
        return out;
    }

}  // namespace bolt
