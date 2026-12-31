// What the assets' operators are made of, step by step, as flat arrays: `formula.*`
// (docs/implementation/cell_files.md).
#pragma once

#include <cstdio>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "bolt/backend/gaze/world.hpp"
#include "bolt/frontend/formula/formula_tables.hpp"
#include "rows.hpp"

namespace bolt::written {

    // A list of lists of which every asset brings its own.
    struct Lists {
        Ints first{1}, to{1};
        void add(const std::vector<int>& of_first, const std::vector<int>& of_to) {
            const int before = static_cast<int>(to.count());
            for (std::size_t k = 0; k + 1 < of_first.size(); ++k) {
                first.add(before + of_first[k]);
            }
            to.items.insert(to.items.end(), of_to.begin(), of_to.end());
        }
        void write(const std::string& name, const std::string& what) {
            first.add(static_cast<int>(to.count()));
            first.write(name + "_first.npy");
            to.write(name + what);
        }
    };

    struct FormulaRows {
        Ints header{8}, element{3}, part{2}, pair{4}, arrival{7}, state{2};
        Reals element_reals{3}, slot{2}, pair_weight{1}, arrival_reals{8}, state_reals{5}, share[2]{Reals(3), Reals(3)};
        Lists slots, matrix[2];

        // `made_by`: the cell the asset was made from.
        void begin(int entries, int states, int made_by) {
            for (const int v : {entries, states, static_cast<int>(element.count()), static_cast<int>(part.count()),
                                static_cast<int>(pair.count()), static_cast<int>(arrival.count()),
                                static_cast<int>(state.count()), made_by}) {
                header.add(v);
            }
        }
        void add(const FormulaTables& t, int number, int made_by) {
            begin(t.entries, t.states, made_by);
            for (std::size_t e = 0; e < t.measure.size(); ++e) {
                element.add(t.places[e]);
                element.add(t.directions[e]);
                element.add(t.part_of[e]);
                element_reals.add(Vec3{t.measure[e], t.sink[e], t.loss[e]});
            }
            for (const int rounds : t.part_rounds) {
                part.add(number);
                part.add(rounds);
            }
            slots.add(t.slot_first, t.slot_to);
            for (std::size_t k = 0; k < t.slot_to.size(); ++k) {
                slot.add(Vec2{t.slot_weight[k], t.slot_share[k]});
            }
            for (std::size_t k = 0; k < t.pairs.size(); ++k) {
                for (const int v : {t.pairs[k].found_by, t.pairs[k].line, t.pairs[k].from, t.pairs[k].to}) {
                    pair.add(v);
                }
                pair_weight.add(t.pair_weight[k]);
            }
            for (const FormulaTables::Arrival& a : t.arrivals) {
                for (const int v : {a.found_by, a.state, a.piece, a.side, a.patch, a.left, a.from_entry ? 1 : 0}) {
                    arrival.add(v);
                }
                arrival_reals.add(a.point);
                arrival_reals.add(a.travel);
                arrival_reals.add(Vec2{a.length, a.weight});
            }
            for (std::size_t a = 0; a < t.patch_of.size(); ++a) {
                state.add(t.patch_of[a]);
                state.add(t.reverse_of[a]);
                state_reals.add(Vec2{t.arrived_entries[a], t.arrived_inside[a]});
                state_reals.add(t.goes_on[a]);
            }
            for (int k = 0; k < 2; ++k) {
                const FormulaTables::Matrix& m = k == 0 ? t.of_entries : t.of_inside;
                matrix[k].add(m.first, m.to);
                for (const Colour c : m.share) {
                    share[k].add(c);
                }
            }
        }
        void write(const std::string& folder) {
            const std::string at = folder + "/formula.";
            begin(0, 0, -1);
            header.write(at + "header.npy");
            element.write(at + "element.npy");
            element_reals.write(at + "element_reals.npy");
            part.write(at + "part.npy");
            slots.write(at + "slot", "_to.npy");
            slot.write(at + "slot_reals.npy");
            pair.write(at + "pair.npy");
            pair_weight.write(at + "pair_weight.npy");
            arrival.write(at + "arrival.npy");
            arrival_reals.write(at + "arrival_reals.npy");
            state.write(at + "state.npy");
            state_reals.write(at + "state_reals.npy");
            for (int k = 0; k < 2; ++k) {
                const std::string name = at + (k == 0 ? "matrix_entries" : "matrix_inside");
                matrix[k].write(name, "_to.npy");
                share[k].write(name + "_share.npy");
            }
        }
    };

    // Of alike cells the one that made the asset, which stands where the asset's cell does: another's tables agree only
    // to the rounding of its place.
    inline int maker_of(const gaze::World& world, const std::vector<UnifiedCell>& cells, const gaze::Asset& asset,
                        int c) {
        const Vec3 at = asset.bound.placement.origin;
        for (std::size_t k = 0; k < cells.size(); ++k) {
            const Vec3 o = cells[k].placement.origin;
            if (o.x == at.x && o.y == at.y && o.z == at.z && cells[k].geometry.has_region() &&
                cells[k].declaration.form == cells[static_cast<std::size_t>(c)].declaration.form &&
                world.stands(static_cast<int>(k))) {
                return static_cast<int>(k);
            }
        }
        throw std::runtime_error("cell files: no cell stands where the asset of cell " + std::to_string(c) +
                                 " was made");
    }

    // By asset, in the order of `asset.header`: its cell is expressed once more on the same entries and leaves its
    // tables in `kept`. (The last of all that is written: the cell holds the new making from here on.)
    inline void write_formula(const std::string& folder, gaze::World& world, const std::vector<UnifiedCell>& cells,
                              std::size_t regions, const std::shared_ptr<FormulaTables>& kept) {
        FormulaRows rows;
        std::set<const gaze::Asset*> written;
        for (const int c : world.held()) {
            const auto at = static_cast<std::size_t>(c);
            if (at >= regions) {
                continue;
            }
            const gaze::Asset& asset = world.asset(c);
            if (!written.insert(&asset).second) {
                continue;
            }
            *kept = FormulaTables{};
            kept->wanted = true;
            const int maker = maker_of(world, cells, asset, c);
            cells[static_cast<std::size_t>(maker)].callbacks.express(asset.entries);
            if (kept->entries != asset.entries.in_count()) {
                throw std::runtime_error("cell files: cell " + std::to_string(c) + " leaves no tables (kind=formula)");
            }
            rows.add(*kept, static_cast<int>(written.size()) - 1, maker);
            kept->wanted = false;
        }
        rows.write(folder);
        std::printf("cells: the tables of %zu assets, %zu pairs, %zu arrivals\n", written.size(), rows.pair.count(),
                    rows.arrival.count());
    }

}  // namespace bolt::written
