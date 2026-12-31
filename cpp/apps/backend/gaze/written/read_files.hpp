// What the Flight read of a frame did, step by step, as flat arrays: `frame.event_*`, `.group_*`, `.lamp_*`,
// `.mirror_*`,
// `.t_*`, `.d_*` and `.value_*` (docs/implementation/cell_files.md).
#pragma once

#include <algorithm>
#include <array>
#include <cstdio>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "bolt/backend/fused/fused_read.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "rows.hpp"
#include "sky_files.hpp"

namespace bolt::written {

    // Polygons of any number of corners: `name`_first and `name`_corner.
    struct Polygons {
        Ints first{1};
        Reals corner{3};
        void add(std::span<const Vec3> corners) {
            first.add(static_cast<int>(corner.count()));
            for (const Vec3 p : corners) {
                corner.add(p);
            }
        }
        void write(const std::string& name) {
            first.add(static_cast<int>(corner.count()));
            first.write(name + "_first.npy");
            corner.write(name + "_corner.npy");
        }
    };

    // The weights of a row, as `name`_first, `name` (16 x the set's kind + its number, index) and `name`_weight.
    struct WeightRows {
        Ints first{1}, item{2};
        Reals weight{3};
        void add(std::span<const front::Weight> row) {
            first.add(static_cast<int>(item.count()));
            for (const front::Weight& w : row) {
                const Unknown u = w.unknown();
                item.add(16 * static_cast<int>(u.set.kind) + u.set.index);
                item.add(u.index);
                weight.add(w.weight);
            }
        }
        void write(const std::string& name) {
            first.add(static_cast<int>(item.count()));
            first.write(name + "_first.npy");
            item.write(name + ".npy");
            weight.write(name + "_weight.npy");
        }
    };

    inline std::span<const front::Weight> weights_of(const front::Record& record, std::uint32_t first,
                                                     std::int32_t count) {
        return {record.weights.data() + first, static_cast<std::size_t>(count)};
    }

    // `frame.group_*` and what its lists name: the index of the lamps, their polygons, the mirrors. Gives back by tile
    // the number of its first group.
    inline std::vector<int> write_groups(const std::string& at, const fused::KeptRead& read) {
        const front::KnownLamps& known = *read.known;
        Ints group(6), whole(1), rest(3), image(2), seen(2);
        Reals group_reals(16);
        std::vector<int> first_of_tile;
        for (std::size_t t = 0; t < known.groups().size(); ++t) {
            first_of_tile.push_back(static_cast<int>(group.count()));
            for (const front::LampGroup& g : known.groups()[t]) {
                for (const std::size_t v : {static_cast<std::size_t>(g.cell), t, static_cast<std::size_t>(g.events),
                                            whole.count(), rest.count(), image.count()}) {
                    group.add(static_cast<int>(v));
                }
                for (const Vec3 v : {g.point, g.normal, g.u, g.v}) {
                    group_reals.add(v);
                }
                group_reals.add(g.lo);
                group_reals.add(g.hi);
                for (const front::LampGroup::Whole& w : g.whole) {
                    whole.add(w.cell);
                }
                for (const front::LampGroup::Rest& r : g.rest) {
                    rest.add(r.node);
                    rest.add(r.cell);
                    rest.add(r.seen ? 1 : 0);
                }
                for (const front::LampImage& i : g.images) {
                    image.add(i.mirror);
                    image.add(i.lamp);
                }
            }
        }
        group.write(at + "group.npy");
        group_reals.write(at + "group_reals.npy");
        whole.write(at + "group_whole.npy");
        rest.write(at + "group_rest.npy");
        image.write(at + "group_image.npy");
        const SourceIndex& index = known.index();
        Ints root(1), branch(4), flat(1), mirror(1);
        Reals branch_reals(15), flat_reals(6), mirror_reals(6);
        root.add(index.root());
        for (std::size_t k = 0; k < index.branches(); ++k) {
            const SourceIndex::Branch b = index.branch(static_cast<int>(k));
            for (const int v : {b.left, b.right, b.cell, b.lamps}) {
                branch.add(v);
            }
            for (const Vec3 v : {b.lo, b.hi, b.lamp_lo, b.lamp_hi, Vec3{b.own_power, b.radiance, b.sent_on}}) {
                branch_reals.add(v);
            }
        }
        Polygons flats, faces;
        for (std::size_t c = 0; c < known.flats().size(); ++c) {
            for (const front::EvenFlat& f : known.flats()[c]) {
                flat.add(static_cast<int>(c));
                flat_reals.add(f.normal);
                flat_reals.add(f.radiance);
                flats.add(f.corners);
            }
        }
        for (std::size_t m = 0; known.mirrored() != nullptr && m < known.mirrored()->mirrors(); ++m) {
            const front::EvenFlat& f = known.mirrored()->face(m);
            mirror.add(known.mirrored()->cell_of(m));
            mirror_reals.add(f.normal);
            mirror_reals.add(f.radiance);
            faces.add(f.corners);
        }
        for (const auto& [cell, lamps] :
             std::map<int, std::vector<int>>(read.lamps_seen.begin(), read.lamps_seen.end())) {
            for (const int lamp : lamps) {
                seen.add(cell);
                seen.add(lamp);
            }
        }
        root.write(at + "lamp_root.npy");
        branch.write(at + "lamp_branch.npy");
        branch_reals.write(at + "lamp_branch_reals.npy");
        flat.write(at + "lamp_flat.npy");
        flat_reals.write(at + "lamp_flat_reals.npy");
        flats.write(at + "lamp_flat");
        seen.write(at + "lamp_seen.npy");
        mirror.write(at + "mirror.npy");
        mirror_reals.write(at + "mirror_reals.npy");
        faces.write(at + "mirror");
        return first_of_tile;
    }

    // `world.emitter`: by region's cell its emitters in the order its `toward` lists them.
    inline void write_emitters(const std::string& folder, gaze::World& world, std::size_t regions) {
        Ints emitter(2);
        Reals reals(15);
        for (std::size_t c = 0; c < regions; ++c) {
            for (const AnalyticEmitter& e : world.cell(static_cast<int>(c)).abilities.emitters) {
                if (e.vertices.size() != 3) {
                    throw std::invalid_argument("cell files: an emitter that is no triangle");
                }
                emitter.add(static_cast<int>(c));
                emitter.add(e.covered ? 1 : 0);
                for (const Vec3 p : e.vertices) {
                    reals.add(p);
                }
                reals.add(e.normal);
                reals.add(e.radiance);
            }
        }
        emitter.write(folder + "/world.emitter.npy");
        reals.write(folder + "/world.emitter_reals.npy");
    }

    // `asset.chart_*`: what the charts of an asset's surfaces are cut from.
    inline void write_chart_patches(const std::string& folder, const std::map<const gaze::Asset*, int>& number) {
        std::vector<const gaze::Asset*> assets(number.size());
        for (const auto& [asset, k] : number) {
            assets[static_cast<std::size_t>(k)] = asset;
        }
        Ints first(1), patch(3), beside_first(1), beside(1);
        for (const gaze::Asset* const a : assets) {
            first.add(static_cast<int>(patch.count()));
            if (!a->bound.abilities.chart_patches) {
                continue;
            }
            const ChartPatches of = a->bound.abilities.chart_patches();
            const int before = static_cast<int>(beside.count());
            for (std::size_t p = 0; p < of.chart.size(); ++p) {
                patch.add(of.chart[p]);
                patch.add(of.surface[p]);
                patch.add(of.dark[p] != 0 ? 1 : 0);
                beside_first.add(before + of.first[p]);
            }
            beside.items.insert(beside.items.end(), of.beside.begin(), of.beside.end());
        }
        first.add(static_cast<int>(patch.count()));
        beside_first.add(static_cast<int>(beside.count()));
        first.write(folder + "/asset.chart_patch_first.npy");
        patch.write(folder + "/asset.chart_patch.npy");
        beside_first.write(folder + "/asset.chart_beside_first.npy");
        beside.write(folder + "/asset.chart_beside.npy");
    }

    // A metric: its knots, axis by axis.
    inline void add_knots(const SurfaceMetric& metric, int of, Ints* knot, Reals* knot_reals) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            for (const auto& [x, at] : metric.coordinates[axis]) {
                knot->add(of);
                knot->add(static_cast<int>(axis));
                knot_reals->add(Vec2{x, at});
            }
        }
    }

    // The light that no line of an event finds: by state beside `value_arriving` and `value_leaving`, and by place.
    inline void write_unfound(const std::string& at, const fused::KeptRead& read) {
        Reals arriving(3), leaving(3), place_reals(19);
        Ints first(1), first_of_cell(1), place(2);
        const auto beside = [&](std::size_t c, const char* product, std::size_t states, Reals* to) {
            const std::vector<Colour>* light = nullptr;
            if (read.unfound != nullptr) {
                const auto& products = read.unfound->field.products[c];
                const auto of = products.find(product);
                light = of == products.end() || of->second.empty() ? nullptr : &of->second;
            }
            for (std::size_t j = 0; j < states; ++j) {
                to->add(light != nullptr ? (*light)[j] : Colour{});
            }
        };
        for (std::size_t c = 0; c < read.scattered.cells.size(); ++c) {
            const front::Complement::Cell& of = read.scattered.cells[c];
            beside(c, "arrival_field", std::max(of.arriving.size(), read.arriving[c].size()), &arriving);
            beside(c, "leaving_landed", std::max(of.leaving.size(), read.leaving[c].size()), &leaving);
            first_of_cell.add(static_cast<int>(first.count()));
            if (read.unfound != nullptr) {
                for (const int k : read.unfound->arrivals.first[c]) {
                    first.add(k);
                }
            }
        }
        first_of_cell.add(static_cast<int>(first.count()));
        if (read.unfound != nullptr) {
            const ArrivalPlaces& places = read.unfound->arrivals;
            for (std::size_t k = 0; k < places.places.size(); ++k) {
                const ArrivalPlace& p = places.places[k];
                place.add(p.far ? 1 : 0);
                place.add(p.bent ? 1 : 0);
                for (const Vec3 v : {p.from, p.at, p.turn[0], p.turn[1], p.turn[2]}) {
                    place_reals.add(v);
                }
                place_reals.add(places.up_to[k]);
                place_reals.add(read.unfound->strength[k]);
            }
        }
        arriving.write(at + "unfound_arriving.npy");
        leaving.write(at + "unfound_leaving.npy");
        first_of_cell.write(at + "unfound_first_of_cell.npy");
        first.write(at + "unfound_first.npy");
        place.write(at + "unfound_place.npy");
        place_reals.write(at + "unfound_place_reals.npy");
    }

    inline void write_values(const std::string& at, const fused::KeptRead& read) {
        Ints leaving_first(1), arriving_first(1), open(1), chart(9), knot(2), state(2), receiver(3), node(5),
            stretched(2), bar(2);
        Reals leaving(6), arriving(6), chart_reals(4), knot_reals(2), node_of_chart(19), receiver_reals(16),
            response(3), pitch(1), bar_reals(2);
        for (std::size_t c = 0; c < read.scattered.cells.size(); ++c) {
            const front::Complement::Cell& of = read.scattered.cells[c];
            arriving_first.add(static_cast<int>(arriving.count()));
            const std::vector<Colour>& all = read.arriving[c];
            leaving_first.add(static_cast<int>(leaving.count()));
            const std::vector<Colour>& laid = read.leaving[c];
            for (std::size_t j = 0; j < std::max(of.leaving.size(), laid.size()); ++j) {
                leaving.add(j < of.leaving.size() ? of.leaving[j] : Colour{});
                leaving.add(j < laid.size() ? laid[j] : Colour{});
            }
            for (std::size_t j = 0; j < std::max(of.arriving.size(), all.size()); ++j) {
                arriving.add(j < of.arriving.size() ? of.arriving[j] : Colour{});
                arriving.add(j < all.size() ? all[j] : Colour{});
                open.add(of.is_open(j) ? 1 : 0);
            }
        }
        arriving_first.add(static_cast<int>(arriving.count()));
        leaving_first.add(static_cast<int>(leaving.count()));
        for (const KeptChart& k : read.charts) {
            for (const int v : {k.cell, k.id, static_cast<int>(node_of_chart.count()), k.low[0], k.low[1], k.low[2],
                                k.size[0], k.size[1], k.size[2]}) {
                chart.add(v);
            }
            const int number = static_cast<int>(chart.count()) - 1;
            chart_reals.add(k.pitch);
            chart_reals.add(k.origin);
            add_knots(k.metric, number, &knot, &knot_reals);
            for (const int s : k.states) {
                state.add(number);
                state.add(s);
            }
            for (const KeptChart::Node& n : k.nodes) {
                node_of_chart.add(n.mass);
                for (const std::array<Real, 3>& v :
                     {n.centre, n.mean, n.limit, n.gradient[0], n.gradient[1], n.gradient[2]}) {
                    for (const Real r : v) {
                        node_of_chart.add(r);
                    }
                }
            }
        }
        for (const KeptCalibration::Receiver& r : read.calibration.receivers) {
            receiver.add(r.cell);
            receiver.add(r.chart);
            receiver.add(r.open ? 1 : 0);
            receiver_reals.add(r.local);
            receiver_reals.add(r.mass);
            for (const Colour c : {r.field, r.continuation, r.before, r.after}) {
                receiver_reals.add(c);
            }
        }
        for (const KeptCalibration::Node& n : read.calibration.nodes) {
            for (const int v : {n.cell, n.chart, n.at[0], n.at[1], n.at[2]}) {
                node.add(v);
            }
            response.add(n.response);
        }
        for (std::size_t c = 0; c < read.calibration.pitch.size(); ++c) {
            pitch.add(read.calibration.pitch[c]);
            for (const auto& [id, metric] : read.calibration.stretched[c]) {
                stretched.add(static_cast<int>(c));
                stretched.add(id);
                add_knots(metric, static_cast<int>(stretched.count()) - 1, &bar, &bar_reals);
            }
        }
        arriving_first.write(at + "value_arriving_first.npy");
        leaving_first.write(at + "value_leaving_first.npy");
        leaving.write(at + "value_leaving.npy");
        arriving.write(at + "value_arriving.npy");
        open.write(at + "value_open.npy");
        chart.write(at + "value_chart.npy");
        chart_reals.write(at + "value_chart_reals.npy");
        knot.write(at + "value_chart_knot.npy");
        knot_reals.write(at + "value_chart_knot_reals.npy");
        state.write(at + "value_chart_state.npy");
        node_of_chart.write(at + "value_chart_node.npy");
        receiver.write(at + "value_receiver.npy");
        receiver_reals.write(at + "value_receiver_reals.npy");
        node.write(at + "value_node.npy");
        response.write(at + "value_node_response.npy");
        pitch.write(at + "value_pitch.npy");
        stretched.write(at + "value_stretched.npy");
        bar.write(at + "value_stretched_knot.npy");
        bar_reals.write(at + "value_stretched_knot_reals.npy");
    }

    inline void write_read(const std::string& folder, const fused::KeptRead& read) {
        constexpr int BLOCK = 64;
        const std::string at = folder + "/frame.";
        const std::vector<int> first_of_tile = write_groups(at, read);
        const auto group_of = [&](const front::Landed& e) {
            if (e.group == nullptr) {
                return -1;
            }
            const auto& tiles = read.known->groups();
            const auto tile = std::find_if(tiles.begin(), tiles.end(), [&](const std::vector<front::LampGroup>& t) {
                return !t.empty() && e.group >= t.data() && e.group < t.data() + t.size();
            });
            return first_of_tile[static_cast<std::size_t>(tile - tiles.begin())] +
                   static_cast<int>(e.group - tile->data());
        };
        write_group_sky(at, *read.known);
        write_sky_seen(at, read);
        std::map<const front::LampGroup*, int> group;
        Ints event(28), met(1), line(11), draw(4), lamps(3);
        Reals event_reals(22), met_reals(3), line_reals(13), line_light(3), draw_reals(6), lamps_reals(9),
            event_light(6);
        WeightRows event_row, line_row;
        SkyDraws sky;
        for (std::size_t b = 0; b < read.landings.size(); ++b) {
            const front::Landing& landing = read.landings[b];
            const front::Record& path = landing.path;
            const front::Record& record = read.records[b];
            const front::Heard& heard = read.heard[b];
            const int first_event = static_cast<int>(event.count()), first_line = static_cast<int>(line.count());
            // The share of a run of the camera line, and the light met on the way.
            std::vector<Real> share(path.runs.size(), 1);
            std::size_t e = 0;
            for (std::size_t l = 0; l < path.lines.size(); ++l) {
                const int pixel = static_cast<int>(b) * BLOCK + static_cast<int>(l);
                for (auto r = static_cast<std::size_t>(path.lines[l].first_run);
                     r < static_cast<std::size_t>(path.runs_end(l)); ++r) {
                    const front::Run& run = path.runs[r];
                    share[r] = (run.from < 0 ? Real(1) : share[static_cast<std::size_t>(run.from)]) / run.divisor;
                    for (std::uint32_t s = run.first_step; s < path.steps_end(r); ++s) {
                        if (path.steps[s].kind == front::Step::Kind::LIGHT) {
                            met.add(pixel);
                            met_reals.add(share[r] * path.light[path.steps[s].at]);
                        }
                    }
                }
                for (; e < landing.events_end(l); ++e) {
                    const front::Landed& of = landing.events[e];
                    const auto [known, anew] = group.try_emplace(of.group, -1);
                    if (anew) {
                        known->second = group_of(of);
                    }
                    const Visibility& v = of.answer.visibility;
                    for (const int k :
                         {pixel, of.cell, v.side, of.answer.patch, of.answer.lines, of.answer.flight_chart,
                          (of.clean ? 1 : 0) | (of.scattered >= 0 ? 2 : 0) | (of.answer.front_side_only ? 4 : 0) |
                              (of.answer.flight_directional_row ? 8 : 0),
                          of.steps, of.events, of.beside, known->second, of.slot_count}) {
                        event.add(k);
                    }
                    event.add_word(v.key);
                    add_handle(of.answer.handle, &event, &event_reals);
                    event.add_word(of.key);
                    for (const Vec3 p : {of.point, of.answer.point}) {
                        event_reals.add(p);
                    }
                    event_reals.add(of.weight);
                    event_reals.add(share[static_cast<std::size_t>(of.run)]);
                    event_reals.add(of.floor);
                    for (const Vec3 n : {v.geometric_normal, v.shading_normal}) {
                        event_reals.add(n);
                    }
                    event_reals.add(of.travelled);
                    event_reals.add(of.branch_gain);
                    event_row.add(weights_of(path, of.first_weight, of.weight_count));
                }
            }
            // By run of the record: the line it is, and its light by kind.
            std::map<int, int> line_of;
            for (std::size_t k = 0; k < heard.lines.size(); ++k) {
                line_of[heard.lines[k].run] = first_line + static_cast<int>(k);
            }
            for (const front::HeardLine& l : heard.lines) {
                const auto from = line_of.find(l.from);
                for (const int k : {first_event + static_cast<int>(l.event), from == line_of.end() ? -1 : from->second,
                                    static_cast<int>(l.marks), l.cell, static_cast<int>(l.end), l.end_cell, l.side}) {
                    line.add(k);
                }
                line.add_word(l.key);
                line.add(l.row);
                Colour light{};
                std::span<const front::Weight> row;
                const auto r = static_cast<std::size_t>(l.run);
                for (std::uint32_t s = record.runs[r].first_step; s < record.steps_end(r); ++s) {
                    const front::Step& step = record.steps[s];
                    if (step.kind == front::Step::Kind::LIGHT) {
                        light = light + record.light[step.at];
                    } else if (step.kind == front::Step::Kind::ROW) {
                        const front::Row& of = record.rows[step.at];
                        row = weights_of(record, of.first, of.count);
                    }
                }
                line.add(static_cast<int>(row.size()));
                for (const Vec3 v : {l.origin, l.direction, l.weight, l.point}) {
                    line_reals.add(v);
                }
                line_reals.add(l.divisor);
                line_light.add(light);
                line_row.add(row);
            }
            sky.add(heard, first_event);
            for (const front::HeardDraw& d : heard.draws) {
                for (const int k :
                     {first_event + static_cast<int>(d.event), static_cast<int>(d.kind), d.lamp, d.blocked ? 1 : 0}) {
                    draw.add(k);
                }
                draw_reals.add(d.point);
                draw_reals.add(d.probability);
                draw_reals.add(d.light);
            }
            for (const front::HeardLamps& k : heard.lamps) {
                for (const int v : {first_event + static_cast<int>(k.event), k.draws, k.near}) {
                    lamps.add(v);
                }
                lamps_reals.add(k.whole);
                lamps_reals.add(k.all);
                lamps_reals.add(Vec3{k.irradiance, k.bound, k.seen});
            }
            // By event the scattered light, and the weight it is taken with.
            std::size_t taken = 0;
            for (const front::Landed& of : landing.events) {
                Colour c{};
                if (of.scattered >= 0 && taken < heard.scattered.size()) {
                    c = heard.scattered[taken++];
                }
                event_light.add(c);
                event_light.add(of.scattered >= 0 ? path.scattered[static_cast<std::size_t>(of.scattered)].weight
                                                  : Colour{});
            }
        }
        event.write(at + "event.npy");
        event_reals.write(at + "event_reals.npy");
        event_row.write(at + "event_row");
        event_light.write(at + "event_scattered.npy");
        met.write(at + "event_met.npy");
        met_reals.write(at + "event_met_light.npy");
        line.write(at + "t_line.npy");
        line_reals.write(at + "t_line_reals.npy");
        line_light.write(at + "t_line_light.npy");
        line_row.write(at + "t_row");
        draw.write(at + "d_draw.npy");
        draw_reals.write(at + "d_draw_reals.npy");
        lamps.write(at + "d_lamps.npy");
        lamps_reals.write(at + "d_lamps_reals.npy");
        sky.write(at);
        write_values(at, read);
        write_unfound(at, read);
        std::printf("cells: a read of %zu events in %zu groups, %zu lines, %zu draws, %zu charts\n", event.count(),
                    group.size(), line.count(), draw.count(), read.charts.size());
    }

}  // namespace bolt::written
