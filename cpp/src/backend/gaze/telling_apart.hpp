// What is told apart (docs/gaze.md 13): the cells of a node, and the blocks of a cell's unknowns, by one rule (private
// to backend/gaze).
#pragma once

#include <functional>
#include <map>
#include <vector>

#include "bolt/backend/gaze/demand.hpp"
#include "look_lines.hpp"

namespace bolt::gaze {

    // A look and the points of it that a node may send on.
    struct KeptLook {
        int level = 0;
        Real measure = 0, demand = 0;
        Relation relation;
        std::vector<Opening> openings;
    };

    // `openings` (null: not wanted), by look and entry: where its lines may start; with the measures of the entries.
    std::vector<std::vector<Relation>> look_out(World& world, const std::vector<Looking>& looks,
                                                const GazeCounts& counts, LookCounts* done,
                                                std::vector<std::vector<std::vector<Opening>>>* openings,
                                                std::vector<std::vector<Real>>* measures);

    // The looks go on where a node that they ended on is open now: every point from its place on the box, to what it
    // meets first; the lines of these entries are drawn anew. `gone`: whether a cell stands no more.
    void look_on(World& world, const std::vector<KeptLook*>& looks, const std::function<bool(int cell)>& gone,
                 const GazeCounts& counts, LookCounts* done);

    // What the waves ask of a world whose nodes open while they go.
    struct ApartTransport {
        std::function<const Asset&(int cell)> asset;
        std::function<bool(int cell)> is_node;
        // Opens these nodes: other cells stand from now on.
        std::function<void(const std::vector<int>& nodes)> open;
        // What the entries see. `before`: the rows of entries that saw a node which is open now; their looks go on.
        std::function<std::vector<std::vector<Relation>>(const std::vector<Looking>& looks,
                                                         std::map<Port, Relation>* before)>
            look_out;
        // Whether something of this size about a place of the cell's frame spans more than one pixel from the eye.
        std::function<bool(int cell, Vec3 middle, Real side)> spans;
        // What stands of every cell, given: nothing is told apart then, and a closed node joins like a cell. Null: the
        // rule.
        const std::map<int, CellCut>* fixed = nullptr;
    };

    // The waves of demand (section 6) on the cells' operators by blocks (operator_levels.hpp). The demand and the
    // relations of the region are by entry, as of any region; `Region::cuts` says what stands.
    Region waves_apart(const ApartTransport& transport, const Measurement& measurement, const GazeCounts& counts);

    // The region of a world with a tree (World::tree): nodes and blocks are told apart while the waves go.
    Region find_region_apart(World& world, const Measurement& measurement, const GazeCounts& counts,
                             const std::map<int, CellCut>* fixed = nullptr);

}  // namespace bolt::gaze
