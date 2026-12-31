// The sky of a scene, and what a Flight read knew of it and asked of it: `sky.*`, `frame.sky_*` and `frame.group_sky_*`
// (docs/implementation/cell_files.md).
#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "bolt/backend/fused/fused_read.hpp"
#include "bolt/scene/types.hpp"
#include "rows.hpp"

namespace bolt::written {

    // The radiance by direction (an even sky is one pixel), and the lamps without a place.
    inline void write_sky(const std::string& folder, const Scene& scene) {
        const bool even = scene.sky.empty();
        Ints size(2);
        Reals pixel(3), sun(7);
        size.add(even ? 1 : scene.sky.width);
        size.add(even ? 1 : scene.sky.height);
        if (even) {
            pixel.add(scene.environment);
        }
        for (std::size_t k = 0; k + 2 < scene.sky.rgb.size(); k += 3) {
            pixel.add(Vec3{scene.sky.rgb[k], scene.sky.rgb[k + 1], scene.sky.rgb[k + 2]});
        }
        for (const DirectionalLamp& l : scene.directionals) {
            sun.add(l.direction);
            sun.add(l.irradiance);
            sun.add(l.half_angle);
        }
        size.write(folder + "/sky.size.npy");
        pixel.write(folder + "/sky.pixel.npy");
        sun.write(folder + "/sky.sun.npy");
    }

    // A grid of the sky's parts.
    inline void write_parts(const std::string& name, const BroadParts& parts) {
        Ints size(2);
        Reals part(14);
        size.add(parts.rows);
        size.add(parts.columns);
        for (std::size_t k = 0; k < parts.share.size(); ++k) {
            part.add(parts.share[k]);
            part.add(parts.solid_angle[k]);
            part.add(parts.middle[k]);
            for (const Vec3 m : parts.moment[k]) {
                part.add(m);
            }
        }
        size.write(name + "_size.npy");
        part.write(name + ".npy");
    }

    // What the groups were told of the sky, and the squares they were asked about.
    inline void write_group_sky(const std::string& at, const front::KnownLamps& known) {
        const front::KnownSky* const sky = known.sky();
        Ints group(8), whole(1), open(1), found(1), looked(3), trial(1);
        Reals in_front(1), found_share(1);
        for (const std::vector<front::LampGroup>& tile : known.groups()) {
            for (const front::LampGroup& g : tile) {
                for (const front::LampGroup::Rest& r : g.rest) {
                    trial.add(static_cast<int>(r.trial));
                }
                for (const std::size_t v : {static_cast<std::size_t>(g.sky.asked), static_cast<std::size_t>(g.sky.sun),
                                            static_cast<std::size_t>(g.sky.sun_trial), whole.count(), open.count(),
                                            found.count(), looked.count(), static_cast<std::size_t>(g.events)}) {
                    group.add(static_cast<int>(v));
                }
                in_front.add(g.sky.in_front);
                for (const int k : g.sky.whole) {
                    whole.add(k);
                }
                for (const int k : g.sky.open) {
                    open.add(k);
                }
                for (const front::SkyOfGroup::Found& f : g.sky.found) {
                    found.add(f.part);
                    found_share.add(f.share);
                }
                for (const front::SkyOfGroup::Looked& l : g.sky.looked) {
                    looked.add(l.part);
                    looked.add(l.lines);
                    looked.add(l.through);
                }
            }
        }
        trial.write(at + "group_rest_trial.npy");
        if (sky == nullptr || sky->source() < 0) {
            return;
        }
        Ints source(3), square(8), edge_first(1);
        Reals square_reals(14), edge(3);
        source.add(sky->source());
        source.add(sky->sun());
        source.add(sky->sun_has_disc() ? 1 : 0);
        for (std::size_t k = 0; k < sky->squares(); ++k) {
            const front::KnownSky::Square& s = sky->square(static_cast<int>(k));
            for (const int v : {s.rows[0], s.rows[1], s.columns[0], s.columns[1]}) {
                square.add(v);
            }
            for (const int v : s.inner) {
                square.add(v);
            }
            square_reals.add(s.middle);
            square_reals.add(s.reach);
            square_reals.add(s.share);
            for (const Vec3 m : s.moment) {
                square_reals.add(m);
            }
            edge_first.add(static_cast<int>(edge.count()));
            for (const Vec3 d : s.edges) {
                edge.add(d);
            }
        }
        edge_first.add(static_cast<int>(edge.count()));
        source.write(at + "sky_source.npy");
        square.write(at + "sky_square.npy");
        square_reals.write(at + "sky_square_reals.npy");
        edge_first.write(at + "sky_square_edge_first.npy");
        edge.write(at + "sky_square_edge.npy");
        write_parts(at + "sky_part", sky->parts());
        write_parts(at + "sky_fine", sky->fine());
        group.write(at + "group_sky.npy");
        in_front.write(at + "group_sky_reals.npy");
        whole.write(at + "group_sky_whole.npy");
        open.write(at + "group_sky_open.npy");
        found.write(at + "group_sky_found.npy");
        found_share.write(at + "group_sky_found_share.npy");
        looked.write(at + "group_sky_looked.npy");
    }

    // Where the sky stands open to the cells of the events: by place of a cell's lattice the parts, and what comes.
    inline void write_sky_seen(const std::string& at, const fused::KeptRead& read) {
        Ints cell(5), first(1), part(1);
        Reals cell_reals(7), light(1);
        for (const front::SkySeen::Told& of : read.sky_seen) {
            for (const int v : {of.cell, of.count[0], of.count[1], of.count[2], static_cast<int>(first.count())}) {
                cell.add(v);
            }
            cell_reals.add(of.lo);
            cell_reals.add(Vec3{of.per_length[0], of.per_length[1], of.per_length[2]});
            cell_reals.add(of.least_open);
            for (const std::vector<std::pair<int, Real>>& place : of.light) {
                first.add(static_cast<int>(part.count()));
                for (const auto& [k, comes] : place) {
                    part.add(k);
                    light.add(comes);
                }
            }
            first.add(static_cast<int>(part.count()));
        }
        cell.write(at + "sky_seen_cell.npy");
        cell_reals.write(at + "sky_seen_cell_reals.npy");
        first.write(at + "sky_seen_first.npy");
        part.write(at + "sky_seen_part.npy");
        light.write(at + "sky_seen_light.npy");
        if (!read.sky_seen_parts.share.empty()) {
            write_parts(at + "sky_seen_grid", read.sky_seen_parts);
        }
    }

    // The directions that events took toward the sky.
    struct SkyDraws {
        Ints draw{4}, square{4};
        Reals draw_reals{7}, square_reals{6};

        void add(const front::Heard& heard, int first_event) {
            for (const front::HeardSky& d : heard.sky) {
                for (const int v : {first_event + static_cast<int>(d.event), static_cast<int>(d.kind), d.asked ? 1 : 0,
                                    d.blocked ? 1 : 0}) {
                    draw.add(v);
                }
                draw_reals.add(d.direction);
                draw_reals.add(d.expected);
                draw_reals.add(d.light);
            }
            for (const front::HeardSquares& s : heard.squares) {
                for (const int v : {first_event + static_cast<int>(s.event), s.open, s.rest, s.own}) {
                    square.add(v);
                }
                square_reals.add(s.closed);
                square_reals.add(s.all);
            }
        }
        void write(const std::string& at) {
            draw.write(at + "sky_draw.npy");
            draw_reals.write(at + "sky_draw_reals.npy");
            square.write(at + "sky_event.npy");
            square_reals.write(at + "sky_event_reals.npy");
        }
    };

}  // namespace bolt::written
