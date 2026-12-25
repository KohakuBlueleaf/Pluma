// The index of the sources of a carrier's cells (docs/gaze.md 1, 7): a tree over the regions of the cells whose
// source has extent, with a bound of the irradiance a branch can give a face, and one over the sources without
// extent, with the cone they light. It knows no light and nothing of what stands in the way.
#pragma once

#include <unordered_map>
#include <functional>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"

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

        // Each counts the boxes tested. A face is a point x, its reach and its normal n; n = 0: it takes light from
        // every side.
        const std::vector<int>& skies() const { return sky_cells_; }
        // A source with extent or the sky; false where the draw found none.
        bool draw(Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn, long* tested) const;
        // The same of the sources with extent alone.
        bool draw_lamp(Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn, long* tested) const;
        // Whether the cell is one of them.
        bool holds(int cell) const { return node_of_.count(cell) > 0; }
        std::size_t lamps() const { return node_of_.size(); }
        // The bound of the source of that cell there, and the probability with which `draw` gives it.
        SourceDrawn chance(Vec3 x, Real reach, Vec3 n, int cell, long* tested) const;
        // The bound of a source with extent, by one test.
        Real bound_of_lamp(Vec3 x, Real reach, Vec3 n, int cell) const;
        // The same of a cell that need not be in an index.
        using LampBound = std::function<Real(Vec3 x, Real reach, Vec3 n)>;
        static LampBound bound_of(const UnifiedCell& cell);
        SourceDrawn chance_of_lamp(Vec3 x, Real reach, Vec3 n, int cell, long* tested) const;
        long near(Vec3 lo, Vec3 hi, Vec3 n, Real span, std::vector<SourceItem>* sources) const;
        // The tree of the sources with extent, by branch: its box, and its two branches or, for one source, its cell.
        // The root is -1 where there is none.
        struct Branch {
            Vec3 lo{}, hi{};
            int left = -1, right = -1, cell = -1;
        };
        int root() const { return lamps_.root; }
        std::size_t branches() const { return lamps_.nodes.size(); }
        Branch branch(int id) const {
            const Emitters& e = lamps_.nodes[static_cast<std::size_t>(id)];
            return {e.lo, e.hi, e.left, e.right, e.source.cell};
        }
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
        static int build(std::vector<Emitters>& leaves, int begin, int end, Tree* tree);
        static Real bound(const Emitters& e, Vec3 x, Real reach, Vec3 n);
        static Emitters emitters_of(const UnifiedCell& cell, int c);
        // Whether a branch is near the box [lo, hi], or may hold one that is (`near`); `sine`: of the half angle it
        // spans.
        static bool within(const Emitters& e, Vec3 lo, Vec3 hi, Vec3 n, Real sine);
        // Down the lamps' tree from `id`, whose bound is `here`, by u; `probability` is multiplied on.
        bool descend(int id, Vec3 x, Real reach, Vec3 n, Real u, Real here, Real probability, SourceDrawn* drawn,
                     long* tested) const;
        // From the lamp up; `probability` is that of the root.
        SourceDrawn climb(Vec3 x, Real reach, Vec3 n, int cell, Real probability, long* tested) const;
        void take_empty_space(const UnifiedCell& cell, int c, std::vector<Emitters>* narrow);
        static void take_pencils(const UnifiedCell& cell, int c, std::vector<Emitters>* narrow,
                                 std::vector<SourceItem>* everywhere);

        Tree lamps_, narrow_;
        // By cell: its node in the tree of the lamps.
        std::unordered_map<int, int> node_of_;
        // The sky and its bound; the sources without extent that light everything (a direction).
        std::vector<SourceDrawn> skies_;
        std::vector<int> sky_cells_;
        std::vector<SourceItem> everywhere_;
    };

}  // namespace bolt
