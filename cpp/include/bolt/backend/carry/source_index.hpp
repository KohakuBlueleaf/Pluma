// The index of the sources of a carrier's cells (docs/gaze.md 1, 7): a tree over the regions of the cells whose
// source has extent, with a bound of the irradiance a branch can give a face, and one over the sources without
// extent, with the cone they light. It knows no light and nothing of what stands in the way.
#pragma once

#include <unordered_map>
#include <functional>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/unified/scale_tree.hpp"

namespace bolt {

    // A source of the index: a cell's field form (`pencil` -1) or one of its sources without extent: the
    // number in Source::pencils and, after those, in Source::unmapped.
    struct SourceItem {
        int cell = -1, pencil = -1;
    };
    // A source drawn from the index in proportion to its bound; `probability` the whole of it. `within`: what is left
    // of the number that chose it, itself even over [0, 1).
    struct SourceDrawn {
        SourceItem source;
        Real bound = 0, probability = 0, within = 0;
    };

    class SourceIndex {
    public:
        explicit SourceIndex(const Carrier& carrier);
        // Of what stands of a world with a tree, whose cells and nodes are `cells`. The index has the shape of that
        // tree, whatever is open: a node with lamps inside has one place in it, a source where the node is closed and
        // the branch of what it holds where it is open, with the same bound (docs/gaze.md 13).
        SourceIndex(const Carrier& carrier, const std::vector<const UnifiedCell*>& cells, const ScaleTree& tree);

        // Each counts the boxes tested. A face is a point x, its reach and its normal n; n = 0: it takes light from
        // every side.
        const std::vector<int>& skies() const { return sky_cells_; }
        // A source with extent; false where the draw found none.
        bool draw_lamp(Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn, long* tested) const;
        // Whether the cell is one of them.
        bool holds(int cell) const { return node_of_.count(cell) > 0; }
        std::size_t lamps() const { return node_of_.size(); }
        // The bound of a source with extent, by one test.
        Real bound_of_lamp(Vec3 x, Real reach, Vec3 n, int cell) const;
        // The same of the place of a node with lamps inside, whether it stands, is open or lies in another.
        Real bound_of_place(Vec3 x, Real reach, Vec3 n, int node) const;
        // The bound of the source of that cell there, and the probability with which `draw_lamp` gives it.
        SourceDrawn chance_of_lamp(Vec3 x, Real reach, Vec3 n, int cell, long* tested) const;
        long near(Vec3 lo, Vec3 hi, Vec3 n, Real span, std::vector<SourceItem>* sources) const;
        // The tree of the sources with extent, by branch: its box, and its two branches or, for one source, its cell.
        // The branch of an open node that holds one thing with light has the left one alone. The root is -1 where there
        // is none. `lamps`, `power`: how many it holds, however deep in nodes and whether these are open, and the power
        // of the largest channel of all of them.
        struct Branch {
            Vec3 lo{}, hi{};
            int left = -1, right = -1, cell = -1, lamps = 0;
            Real power = 0;
            // What its bound is made of (Emitters).
            Vec3 lamp_lo{}, lamp_hi{};
            Real own_power = 0, radiance = 0, sent_on = 0;
        };
        int root() const { return lamps_.root; }
        std::size_t branches() const { return lamps_.nodes.size(); }
        Branch branch(int id) const {
            const Emitters& e = lamps_.nodes[static_cast<std::size_t>(id)];
            return {e.lo,         e.hi,      e.left,    e.right, e.source.cell, e.lamps,
                    e.lamp_power, e.lamp_lo, e.lamp_hi, e.power, e.radiance,    e.sent_on};
        }
        // The branch that a source with extent is (-1: the cell is none), and the one a branch hangs from (-1: the
        // root).
        int branch_of(int cell) const {
            const auto found = node_of_.find(cell);
            return found == node_of_.end() ? -1 : found->second;
        }
        int branch_above(int id) const { return lamps_.parent[static_cast<std::size_t>(id)]; }
        Real bound_of_branch(int id, Vec3 x, Real reach, Vec3 n) const {
            return bound(lamps_.nodes[static_cast<std::size_t>(id)], x, reach, n);
        }
        // `draw_lamp` within a branch.
        bool draw_in(int id, Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn, long* tested) const;
        // Whether `near` gives the source that this branch is, for a point.
        bool is_near(int id, Vec3 x, Vec3 n, Real span) const;
        long narrow_toward(Vec3 lo, Vec3 hi, std::vector<SourceItem>* sources) const;
        bool has_narrow() const { return narrow_.root >= 0 || !everywhere_.empty(); }

    private:
        // A source or a branch of them: its box in the world (the cell's region; the place of a source without
        // extent), the cone of its directions (-1: any, always so for a region, whose surfaces scatter the
        // light), the power and the radiance of the largest channel (0: not stated).
        struct Emitters {
            Vec3 lo{}, hi{}, axis{};
            Real cone_cosine = -1, power = 0, radiance = 0;
            // The box of what shines of itself: of a node the lamps inside. And of the power what may come from
            // anywhere in [lo, hi], sent on by what else is in a node.
            Vec3 lamp_lo{}, lamp_hi{};
            Real sent_on = 0;
            // The sources with extent in it that are no nodes, and their power.
            int lamps = 1;
            Real lamp_power = 0;
            SourceItem source;
            int left = -1, right = -1;
        };
        struct Tree {
            std::vector<Emitters> nodes;
            int root = -1;
            // By node: the branch it hangs from (-1: the root).
            std::vector<int> parent;
        };
        static Emitters joined(const Emitters& a, const Emitters& b);
        // A tree over the leaves, cut at the middle of their number; `place` puts one into it.
        using Place = std::function<int(const Emitters& leaf)>;
        static int build(std::vector<Emitters>& leaves, int begin, int end, const Place& place, Tree* tree);
        // The tree of the lamps, by the world's own.
        void build_lamps(const Carrier& carrier, const std::vector<const UnifiedCell*>& cells, const ScaleTree& tree);
        static Real bound(const Emitters& e, Vec3 x, Real reach, Vec3 n);
        static Real cosine_from(Vec3 lo, Vec3 hi, Vec3 x, Real reach, Vec3 n, Real* distance);
        static Emitters emitters_of(const UnifiedCell& cell, int c);
        // Whether a branch is near the box [lo, hi], or may hold one that is (`near`); `sine`: of the half angle it
        // spans.
        static bool within(const Emitters& e, Vec3 lo, Vec3 hi, Vec3 n, Real sine);
        // Down the lamps' tree from `id`, whose bound is `here`, by u; `probability` is multiplied on.
        bool descend(int id, Vec3 x, Real reach, Vec3 n, Real u, Real here, Real probability, SourceDrawn* drawn,
                     long* tested) const;
        void take_empty_space(const UnifiedCell& cell, int c, std::vector<Emitters>* narrow);
        static void take_pencils(const UnifiedCell& cell, int c, std::vector<Emitters>* narrow,
                                 std::vector<SourceItem>* everywhere);

        Tree lamps_, narrow_;
        // By cell: its node in the tree of the lamps.
        std::unordered_map<int, int> node_of_;
        // By node of the world with lamps inside, its place.
        std::unordered_map<int, Emitters> places_;
        // The cells of the sky; the sources without extent that light everything (a direction).
        std::vector<int> sky_cells_;
        std::vector<SourceItem> everywhere_;
    };

}  // namespace bolt
