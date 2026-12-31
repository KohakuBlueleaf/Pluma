// The region of a frame, what its sources laid, its demand and its light, as flat arrays
// (docs/implementation/cell_files.md).
#pragma once

#include <algorithm>
#include <array>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../../../src/backend/gaze/demand/operator_levels.hpp"
#include "asset_files.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/numerics.hpp"
#include "level_files.hpp"

namespace bolt::written {

    // The unknowns of the region's cells in one run: cell after cell in the order they joined, each as its asset's.
    class FrameUnknowns {
    public:
        FrameUnknowns(gaze::World& world, const gaze::Region& region) {
            for (const int c : region.cells) {
                const gaze::Asset& a = world.asset(c);
                place_[c] = static_cast<int>(assets_.size());
                assets_.push_back(&a);
                numbering_.emplace_back(a);
                first_.push_back(count_);
                count_ += static_cast<std::size_t>(numbering_.back().in() + numbering_.back().hidden() +
                                                   a.entries.out_count());
            }
        }
        std::size_t cells() const { return assets_.size(); }
        std::size_t count() const { return count_; }
        std::size_t first(std::size_t k) const { return first_[k]; }
        const gaze::Asset& asset(std::size_t k) const { return *assets_[k]; }
        const Numbering& numbering(std::size_t k) const { return numbering_[k]; }
        // The place of a cell in the region, or -1.
        int place(int cell) const {
            const auto found = place_.find(cell);
            return found == place_.end() ? -1 : found->second;
        }

    private:
        std::map<int, int> place_;
        std::vector<const gaze::Asset*> assets_;
        std::vector<Numbering> numbering_;
        std::vector<std::size_t> first_;
        std::size_t count_ = 0;
    };

    // An array of `width` colours an unknown of the region, zero where nothing is put.
    struct ByUnknown {
        ByUnknown(const FrameUnknowns& of, std::size_t colours) : unknowns(of), values(3 * colours) {
            values.items.resize(of.count() * values.width);
        }
        void put(std::size_t cell, const SetId& set, const std::vector<Colour>& from, std::size_t column) {
            for (std::size_t i = 0; i < from.size(); ++i) {
                const std::size_t row = unknowns.first(cell) +
                                        static_cast<std::size_t>(unknowns.numbering(cell).of(set, static_cast<int>(i)));
                for (int h = 0; h < 3; ++h) {
                    values.items[row * values.width + 3 * column + static_cast<std::size_t>(h)] = from[i][h];
                }
            }
        }
        // What has a value on every kind of unknown (CellLight, CellDemand), and what goes through in the next column.
        template <class Whole> void put_whole(std::size_t cell, const Whole& w, std::size_t column) {
            put(cell, {SetKind::IN, 0}, w.in, column);
            put_sets(cell, w.sets, column);
            put(cell, {SetKind::OUT, 0}, w.out, column);
            put(cell, {SetKind::OUT, 0}, w.through, column + 1);
        }
        void put_sets(std::size_t cell, const std::vector<std::vector<Colour>>& sets, std::size_t column) {
            for (std::size_t s = 0; s < sets.size(); ++s) {
                put(cell, {SetKind::PRIVATE, static_cast<int>(s)}, sets[s], column);
            }
        }

        const FrameUnknowns& unknowns;
        Reals values;
    };

    // How an item of a row is read: a look that takes what is reflected, one that takes what passes as well, the row of
    // a line's end, the same of an in-entry that reads what crossed it, and what sources laid before the response.
    enum class Reads { REFLECTED, ALL, END, END_CROSSED, LAID };

    // `frame.region_*`: the cells, what stands of them, the faces asked and the rows; of the cells that are not in the
    // solve what of their demand (D of the whole) a row's demand brings.
    inline void write_region(const std::string& folder, gaze::World& world, const gaze::Frame& frame,
                             const std::map<const gaze::Asset*, int>& number, const FrameUnknowns& unknowns) {
        const gaze::Region& region = frame.region;
        const std::string at = folder + "/frame.region_";
        Ints cell(8), cut(3), asked(2), held(3), row(3), row_first(1), item(3);
        Reals held_reals(7), weight(3);
        for (std::size_t k = 0; k < unknowns.cells(); ++k) {
            const int c = region.cells[k];
            const auto stands = region.cuts.find(c);
            const auto laid = frame.sources.laid.find(c);
            const bool has = laid != frame.sources.laid.end();
            for (const int v :
                 {c, number.at(&unknowns.asset(k)), static_cast<int>(unknowns.first(k)), region.joined.at(c),
                  stands == region.cuts.end() || stands->second->by_unknown ? 1 : 0, has ? 1 : 0,
                  has && (!laid->second.met.empty() || !laid->second.incident.empty()) ? 1 : 0,
                  frame.light.cells.count(c) > 0 ? 1 : 0}) {
                cell.add(v);
            }
            if (stands == region.cuts.end()) {
                continue;
            }
            const auto add_cut = [&](int tree, const std::vector<int>& nodes) {
                for (const int n : nodes) {
                    cut.add(static_cast<int>(k));
                    cut.add(tree);
                    cut.add(n);
                }
            };
            add_cut(IN_TREE, stands->second->cut.in);
            for (std::size_t s = 0; s < stands->second->cut.sets.size(); ++s) {
                add_cut(static_cast<int>(s), stands->second->cut.sets[s]);
            }
            add_cut(OUT_TREE, stands->second->cut.out);
        }
        for (const gaze::Face& f : region.asked) {
            asked.add(unknowns.place(f.cell));
            asked.add(f.face);
        }
        std::map<int, int> held_place;
        if (region.from != nullptr) {
            for (const auto& [c, of] : region.from->cells) {
                if (of.joined) {
                    continue;
                }
                held_place[c] = static_cast<int>(held.count());
                held.add(c);
                held.add(of.opens ? 1 : 0);
                held.add(world.tree() != nullptr && world.tree()->is_node(c) ? 1 : 0);
                held_reals.add(of.brought);
                held_reals.add(of.whole);
                held_reals.add(of.in_part);
            }
        }
        // (A cell that is not in the solve: -2 - its place among those held.)
        const auto add_item = [&](int c, const Unknown& u, Reads reads, Colour w) {
            const int place = unknowns.place(c);
            if (place >= 0) {
                item.add(place);
                item.add(unknowns.numbering(static_cast<std::size_t>(place)).of(u.set, u.index));
                item.add(static_cast<int>(reads));
                weight.add(w);
                return;
            }
            const auto found = held_place.find(c);
            if (found == held_place.end() || reads == Reads::LAID) {
                return;
            }
            const gaze::Asset& a = world.asset(c);
            const auto i = static_cast<std::size_t>(u.index);
            const Colour one{1, 1, 1};
            Colour measure = u.set.kind == SetKind::IN    ? a.entries.in_measure[i] * one
                             : u.set.kind == SetKind::OUT ? a.entries.out_measure[i] * a.reflected_share[i]
                                                          : a.private_measure[static_cast<std::size_t>(u.set.index)][i];
            if (reads == Reads::ALL) {
                measure = measure + (a.entries.out_measure[i] * a.through_share[i]) * one;
            }
            item.add(-2 - found->second);
            item.add(-1);
            item.add(static_cast<int>(reads));
            weight.add(measure * w);
        };
        for (const auto& [in, relation] : region.relations) {
            row.add(unknowns.place(in.cell));
            row.add(relation.in.entry);
            row.add(static_cast<int>(relation.by));
            row_first.add(static_cast<int>(item.count()));
            for (const gaze::Seen& s : relation.seen) {
                const Real w =
                    s.measure / world.asset(s.out.cell).entries.out_measure[static_cast<std::size_t>(s.out.entry)];
                add_item(s.out.cell, {{SetKind::OUT, 0}, s.out.entry},
                         relation.by == gaze::Through::FIELD ? Reads::ALL : Reads::REFLECTED, {w, w, w});
            }
            for (const gaze::LineEnd& end : relation.ends) {
                for (const auto& [u, w] : end.row) {
                    add_item(end.cell, u,
                             u.set.kind == SetKind::IN && end.laid.empty() ? Reads::END_CROSSED : Reads::END, w);
                }
                for (const auto& [u, w] : end.laid) {
                    add_item(end.cell, u, Reads::LAID, w);
                }
            }
        }
        row_first.add(static_cast<int>(item.count()));
        cell.write(at + "cell.npy");
        cut.write(at + "cut.npy");
        asked.write(at + "asked.npy");
        held.write(at + "held.npy");
        held_reals.write(at + "held_reals.npy");
        row.write(at + "row.npy");
        row_first.write(at + "row_first.npy");
        item.write(at + "item.npy");
        weight.write(at + "item_weight.npy");
        std::printf("cells: a region of %zu cells, %zu unknowns, %zu rows with %zu items\n", unknowns.cells(),
                    unknowns.count(), row.count(), item.count());
    }

    // `frame.laid`: what the light waves begin with, whole and by its history. What passes on in the field is given
    // even where it is all of the light that arrives.
    inline void write_laid(const std::string& folder, const gaze::Frame& frame, const FrameUnknowns& unknowns) {
        ByUnknown laid(unknowns, 3), apart(unknowns, 2 * gaze::SOLVED);
        const SetId in{SetKind::IN, 0};
        for (std::size_t k = 0; k < unknowns.cells(); ++k) {
            const int c = frame.region.cells[k];
            const auto onward = [](const gaze::CellSource& s) -> const std::vector<Colour>& {
                return s.onward.empty() ? s.in : s.onward;
            };
            if (const auto of = frame.sources.laid.find(c); of != frame.sources.laid.end()) {
                laid.put(k, in, of->second.in, 0);
                laid.put_sets(k, of->second.sets, 0);
                laid.put(k, {SetKind::OUT, 0}, of->second.out, 0);
                laid.put(k, in, onward(of->second), 1);
                laid.put(k, in, of->second.met, 2);
                laid.put_sets(k, of->second.incident, 2);
            }
            for (std::size_t h = 0; h < gaze::SOLVED; ++h) {
                if (const auto of = frame.sources.apart[h].find(c); of != frame.sources.apart[h].end()) {
                    apart.put(k, in, of->second.in, 2 * h);
                    apart.put(k, in, onward(of->second), 2 * h + 1);
                }
            }
        }
        laid.values.write(folder + "/frame.laid.npy");
        apart.values.write(folder + "/frame.laid_apart.npy");
    }

    // `frame.wave_*`: the waves of demand, what the last of them began with, the measurement's own, and the demand at
    // the end.
    inline void write_waves(const std::string& folder, const gaze::Frame& frame, const FrameUnknowns& unknowns) {
        const gaze::Region& region = frame.region;
        Ints wave(8);
        Reals reals(3);
        for (const gaze::DemandWave& w : region.by_wave) {
            for (const long v :
                 {long(w.moved), long(w.joined), long(w.asked), w.begun_again, long(w.changed), long(w.window)}) {
                wave.add(static_cast<int>(v));
            }
            wave.add_word(static_cast<std::uint64_t>(w.multiply_adds));
            for (const Real v : {w.price, w.ratio, w.held}) {
                reals.add(v);
            }
        }
        wave.write(folder + "/frame.wave.npy");
        reals.write(folder + "/frame.wave_reals.npy");
        ByUnknown from(unknowns, 4), demand(unknowns, 2);
        for (std::size_t k = 0; k < unknowns.cells(); ++k) {
            if (region.from != nullptr) {
                const gaze::WavesFrom::OfCell& of = region.from->cells.at(region.cells[k]);
                from.put_whole(k, of.coming, 0);
                from.put_whole(k, of.demand, 2);
            }
            demand.put_whole(k, region.demand.at(region.cells[k]), 0);
        }
        ByUnknown own(unknowns, 1);
        for (const gaze::FirstEvent& event : frame.measurement.events) {
            const int place = unknowns.place(event.cell);
            for (const auto& [u, weight] : event.row) {
                const auto k = static_cast<std::size_t>(place);
                const std::size_t at =
                    unknowns.first(k) + static_cast<std::size_t>(unknowns.numbering(k).of(u.set, u.index));
                for (int h = 0; h < 3; ++h) {
                    own.values.items[3 * at + static_cast<std::size_t>(h)] += weight[h];
                }
            }
        }
        own.values.write(folder + "/frame.wave_own.npy");
        from.values.write(folder + "/frame.wave_from.npy");
        demand.values.write(folder + "/frame.wave_demand.npy");
    }

    // `frame.light_*`: the waves of light, and the light at the end, whole and by its history.
    inline void write_light(const std::string& folder, const gaze::Frame& frame, const FrameUnknowns& unknowns) {
        Ints wave(7);
        Reals reals(2);
        for (const gaze::WaveCount& w : frame.light.by_wave) {
            for (const long v : {long(w.cells), w.unknowns, w.changing, long(w.window), w.closed}) {
                wave.add(static_cast<int>(v));
            }
            wave.add_word(static_cast<std::uint64_t>(w.multiply_adds));
            reals.add(w.ratio);
            reals.add(w.rest);
        }
        wave.write(folder + "/frame.light_wave.npy");
        reals.write(folder + "/frame.light_wave_reals.npy");
        ByUnknown light(unknowns, 2), apart(unknowns, gaze::SOLVED);
        for (std::size_t k = 0; k < unknowns.cells(); ++k) {
            const gaze::CellLight of = gaze::light_on(unknowns.asset(k), frame.light, frame.region.cells[k]);
            light.put_whole(k, of, 0);
            for (std::size_t h = 0; h < gaze::SOLVED; ++h) {
                apart.put(k, {SetKind::IN, 0}, of.apart[h], h);
            }
        }
        light.values.write(folder + "/frame.light.npy");
        apart.values.write(folder + "/frame.light_apart.npy");
    }

    // `asset.level_*` and `frame.*`. `number`: of write_assets. `events`: how many a line may have.
    inline void write_frame(const std::string& folder, gaze::World& world, const gaze::Frame& frame,
                            const gaze::GazeCounts& counts, const CarryCamera& camera,
                            const std::map<const gaze::Asset*, int>& number, int events) {
        const gaze::Region& region = frame.region;
        const FrameUnknowns unknowns(world, region);
        Ints header(11), open(1);
        Reals reals(23);
        for (const int v :
             {static_cast<int>(unknowns.cells()), region.waves, region.from == nullptr ? 0 : region.from->wave,
              frame.light.waves, counts.max_waves, counts.history ? 1 : 0, camera.width, camera.height}) {
            header.add(v);
        }
        header.add_word(counts.stream);
        header.add(events);
        for (const Real v : {counts.price, region.price, region.from == nullptr ? region.price : region.from->price,
                             counts.held_most, region.reads, region.held, region.rest, frame.light.rest,
                             numerics().solve_stop, counts.pixel, camera.fov_x_degrees}) {
            reals.add(v);
        }
        for (const Vec3 v : {counts.eye, camera.position, camera.forward, camera.up}) {
            reals.add(v);
        }
        if (world.tree() != nullptr) {
            const std::vector<char>& opened = world.open_nodes();
            for (std::size_t c = 0; c < opened.size(); ++c) {
                if (opened[c] != 0) {
                    open.add(static_cast<int>(c));
                }
            }
        }
        header.write(folder + "/frame.header.npy");
        reals.write(folder + "/frame.header_reals.npy");
        open.write(folder + "/frame.open_node.npy");
        write_levels(folder, world, region, number);
        write_region(folder, world, frame, number, unknowns);
        write_laid(folder, frame, unknowns);
        write_waves(folder, frame, unknowns);
        write_light(folder, frame, unknowns);
    }

}  // namespace bolt::written
