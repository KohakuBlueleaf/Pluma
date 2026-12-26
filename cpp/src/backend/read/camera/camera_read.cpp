#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/camera/camera_lines.hpp"
#include "bolt/backend/read/flight_read.hpp"
#include "bolt/backend/read/camera/picture.hpp"
#include "bolt/backend/read/ray_read.hpp"
#include "../repetition.hpp"
#include "../spatial/transport.hpp"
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
                                sample.result = reader.sample_meeting(m, q, rep, &local, &sample.tally, &sample);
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
                        const long lookups = local.lookup_events, fallbacks = local.fallback_events,
                                   faces = local.table_reads, walked = local.walked_from_camera;
                        LineAnswer first;
                        first.value = reader.sample_meeting(m, static_cast<std::uint64_t>(q), 0, &local, &first.tally);
                        first.path |= local.lookup_events > lookups ? LineAnswer::LOOKUP : 0;
                        first.path |= local.fallback_events > fallbacks ? LineAnswer::LINES : 0;
                        first.path |= local.table_reads > faces ? LineAnswer::FACES : 0;
                        first.path |= local.walked_from_camera > walked ? LineAnswer::WALKED : 0;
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
