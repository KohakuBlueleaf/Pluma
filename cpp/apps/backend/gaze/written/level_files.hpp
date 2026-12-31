// The blocks of the assets' unknowns and the operators between them, as far as a frame's region stands on them
// (docs/implementation/cell_files.md).
#pragma once

#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "../../../../src/backend/gaze/demand/operator_levels.hpp"
#include "asset_files.hpp"
#include "bolt/backend/gaze/demand.hpp"

namespace bolt::written {

    // A tree by its number: the in-entries, the out-entries, a private set.
    constexpr int IN_TREE = -1, OUT_TREE = -2;
    inline int tree_number(const SetId& set) {
        return set.kind == SetKind::IN ? IN_TREE : set.kind == SetKind::OUT ? OUT_TREE : set.index;
    }

    // `asset.level_*`: the trees of every asset of the region, and between two levels of them the tables that its cells
    // by blocks are put together from. `number`: of write_assets.
    inline void write_levels(const std::string& folder, gaze::World& world, const gaze::Region& region,
                             const std::map<const gaze::Asset*, int>& number) {
        using Levels = gaze::OperatorLevels;
        std::map<int, const gaze::Asset*> assets;
        std::map<int, std::set<std::tuple<std::size_t, int, int>>>
            asked;  // by asset: block, level of its rows, columns
        for (const int c : region.cells) {
            const gaze::Asset& a = world.asset(c);
            const int n = number.at(&a);
            assets[n] = &a;
            const auto found = region.cuts.find(c);
            if (found == region.cuts.end() || found->second->by_unknown) {
                continue;
            }
            const Levels& levels = gaze::levels_of(a);
            const gaze::CellCut& cut = found->second->cut;
            const auto levels_in = [&](const SetId& set) {
                std::set<int> of;
                const std::vector<int>& standing = set.kind == SetKind::IN ? cut.in
                                                   : set.kind == SetKind::OUT
                                                       ? cut.out
                                                       : cut.sets[static_cast<std::size_t>(set.index)];
                for (const int k : standing) {
                    of.insert(levels.tree(set).nodes[static_cast<std::size_t>(k)].level);
                }
                return of;
            };
            for (std::size_t b = 0; b < levels.blocks.size(); ++b) {
                for (const int to : levels_in(levels.blocks[b].to)) {
                    for (const int from : levels_in(levels.blocks[b].from)) {
                        asked[n].insert({b, to, from});
                    }
                }
            }
        }
        Ints tree(5), node(6), place(3), table(7), first(1), row(1);
        Reals square(12), value(3);
        for (const auto& [n, asset] : assets) {
            const Levels& levels = gaze::levels_of(*asset);
            const auto add_tree = [&](int which, const gaze::PlaceTree& t) {
                for (const int v : {n, which, static_cast<int>(node.count()), static_cast<int>(square.count()),
                                    static_cast<int>(place.count())}) {
                    tree.add(v);
                }
                for (const gaze::PlaceTree::Node& k : t.nodes) {
                    for (const int v : {k.level, k.parent, k.label, k.first, k.squares, k.in_level}) {
                        node.add(v);
                    }
                }
                for (std::size_t s = 0; s < t.measure.size(); ++s) {
                    square.add(t.measure[s]);
                    square.add(t.same[s]);
                    square.add(which == OUT_TREE ? levels.reflected[s] : Colour{});
                    square.add(which == OUT_TREE ? levels.passes[s] : Colour{});
                }
                for (std::size_t u = 0; u < t.place_of.size(); ++u) {
                    place.add(static_cast<int>(u));
                    place.add(t.place_of[u]);
                    place.add(t.square_of[u]);
                }
            };
            add_tree(IN_TREE, levels.in);
            for (std::size_t s = 0; s < levels.sets.size(); ++s) {
                add_tree(static_cast<int>(s), levels.sets[s]);
            }
            add_tree(OUT_TREE, levels.out);
            for (const auto& [block, to, from] : asked[n]) {
                const Levels::Between& between = levels.blocks[block];
                const Levels::Table& t = levels.table(*asset, block, to, from);
                for (const int v : {n, tree_number(between.to), tree_number(between.from), to, from,
                                    static_cast<int>(first.count()), between.block < 0 ? 1 : 0}) {
                    table.add(v);
                }
                const auto before = static_cast<int>(row.count());
                for (const std::size_t at : t.start) {
                    first.add(before + static_cast<int>(at));
                }
                for (std::size_t k = 0; k < t.rows.size(); ++k) {
                    row.add(t.rows[k]);
                    value.add(t.vals[k]);
                }
            }
        }
        const std::string at = folder + "/asset.level_";
        tree.write(at + "tree.npy");
        node.write(at + "node.npy");
        square.write(at + "square.npy");
        place.write(at + "unknown.npy");
        table.write(at + "table.npy");
        first.write(at + "column.npy");
        row.write(at + "row.npy");
        value.write(at + "value.npy");
        std::printf("cells: %zu trees of blocks, %zu tables between their levels with %zu items\n", tree.count(),
                    table.count(), row.count());
    }

}  // namespace bolt::written
