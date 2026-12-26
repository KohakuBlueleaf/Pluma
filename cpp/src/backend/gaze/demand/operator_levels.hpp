// A cell's operator for blocks of its unknowns (docs/gaze.md 13), kept with its asset: trees over its unknowns, its
// blocks between every two nodes of them, and the operator of what stands in one cut (private to backend/gaze).
#pragma once

#include <map>
#include <memory>
#include <mutex>
#include <tuple>
#include <vector>

#include "bolt/backend/gaze/transposed.hpp"
#include "bolt/backend/gaze/types.hpp"
#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // A tree over places, each with some direction squares: the pieces of a cell, or the places of a private set. A
    // node is a block of places that hang together; what stands for one of its squares is a node with a square, `first`
    // + square.
    struct PlaceTree {
        struct Node {
            int level = 0, parent = -1;
            int label = -1;  // the face, or the surface
            int first = 0, squares = 1;
            std::vector<int> children, places;
            Vec3 middle{};     // the cell's frame
            Real side = 0;     // the longer side of the block
            int in_level = 0;  // the number of its first square among those of its level
        };
        std::vector<Node> nodes;  // the places themselves first, in their order
        std::vector<int> roots;
        std::vector<int> level_counts;  // by level its nodes with a square
        // By unknown: its place and its square; by node with a square: the measure of its unknowns together.
        std::vector<int> place_of, square_of;
        std::vector<Colour> unknown_measure, measure;
        // By node with a square the share of an unknown in a channel in which none has any measure: the same for all.
        std::vector<Colour> same;

        int count() const { return static_cast<int>(measure.size()); }
        // What an unknown has of a node with a square that holds it: the share by which light is dealt to it, by
        // measure. (A ratio of the two, never by the reciprocal of the node's, which a number may be too small to
        // have.)
        Colour share(int unknown, int at) const {
            const Colour one = unknown_measure[static_cast<std::size_t>(unknown)];
            const Colour all = measure[static_cast<std::size_t>(at)], even = same[static_cast<std::size_t>(at)];
            return {all.x > 0 ? one.x / all.x : even.x, all.y > 0 ? one.y / all.y : even.y,
                    all.z > 0 ? one.z / all.z : even.z};
        }
    };

    struct OperatorLevels {
        PlaceTree in, out;
        std::vector<PlaceTree> sets;
        // R(G, H) of one block of the operator for the nodes G of one level and H of another, by column (the nodes with
        // a square of H's level, in their order); the rows are nodes with a square.
        struct Table {
            std::vector<std::size_t> start;
            std::vector<int> rows;
            std::vector<Colour> vals;
        };
        // The blocks of the operator that light and demand go by: those of `broad`, and what passes behind them.
        struct Between {
            SetId from, to;
            int block = -1;  // of `broad`, or -1
        };
        std::vector<Between> blocks;
        // By node with a square of the out-entries: what leaves reflected and what passes when radiance 1 arrives.
        std::vector<Colour> reflected, passes;

        explicit OperatorLevels(const Asset& asset);
        const PlaceTree& tree(const SetId& set) const;
        // The table of a block for a pair of levels, of the asset the trees are of. Made when a cut first asks for it,
        // by any thread, and kept.
        const Table& table(const Asset& asset, std::size_t block, int to_level, int from_level) const;
        // What the tables made so far hold, in bytes.
        std::size_t bytes() const;

    private:
        mutable std::mutex making_;
        mutable std::map<std::tuple<std::size_t, int, int>, std::unique_ptr<const Table>> tables_;
    };

    struct LazyLevels {
        mutable std::once_flag once;
        mutable std::unique_ptr<const OperatorLevels> made;
        // By state of the record of the scattered light the row on the cell's unknowns that it is (hand_to_read.cpp),
        // made when it is first asked for: items start[k] to start[k + 1] - 1; `set` -1: an in-entry.
        struct Rows {
            std::vector<std::size_t> start;
            std::vector<int> set, index;
            std::vector<Colour> weight;
            std::size_t bytes() const {
                return start.size() * sizeof(std::size_t) + (set.size() + index.size()) * sizeof(int) +
                       weight.size() * sizeof(Colour);
            }
        };
        mutable std::once_flag once_record;
        mutable Rows record;
    };
    // Of an asset, made once; from several threads.
    const OperatorLevels& levels_of(const Asset& asset);
    // The bytes of the operator of an asset as it is, to hold the tables' against.
    std::size_t operator_bytes(const Asset& asset);

    // A cell as it answers in one cut. `small` is its operator with one unknown for each node with a square that
    // stands, in the order of the cut: enough of an asset for the waves of demand and of light.
    // Where that would be hardly less work than the asset's operator as it is, the waves go by unknown, on the latter
    // (`by_unknown`): only `in` is filled, for the rows of the in-entries, which are the blocks' all the same.
    struct AtCut {
        CellCut cut;
        bool by_unknown = false;
        Asset small;
        // Of a tree: by node the first unknown of `small` for it, or -1; and by place that of the node it stands in,
        // and the first square of this node.
        struct Places {
            std::vector<int> of_node, slot, square;

            // The unknown of `small` that stands for an unknown of the cell, and the share.
            int find(const PlaceTree& tree, int unknown, Colour* share) const {
                const auto k = static_cast<std::size_t>(unknown);
                const auto p = static_cast<std::size_t>(tree.place_of[k]);
                *share = tree.share(unknown, square[p] + tree.square_of[k]);
                return slot[p] + tree.square_of[k];
            }
        };
        Places in, out;
        std::vector<Places> sets;
    };
    // The coarsest cut: the roots.
    CellCut whole(const OperatorLevels& levels);
    AtCut at_cut(const Asset& asset, const OperatorLevels& levels, CellCut cut);
    // By unknown again in another cut of the in-entries.
    AtCut by_unknown(const OperatorLevels& levels, CellCut cut);

    // From the unknowns of the cell to those that stand: the sum (light laid); and back: dealt by the shares (light),
    // or the same for all (demand).
    std::vector<Colour> gathered(const PlaceTree& tree, const std::vector<int>& cut, const std::vector<Colour>& from);
    std::vector<Colour> dealt(const PlaceTree& tree, const std::vector<int>& cut, const std::vector<Colour>& from);
    std::vector<Colour> even(const PlaceTree& tree, const std::vector<int>& cut, const std::vector<Colour>& from);
    // (GATHER) of demand: the mean over every block, by the shares.
    std::vector<Colour> mean(const PlaceTree& tree, const std::vector<int>& cut, const std::vector<Colour>& from);

}  // namespace bolt::gaze
