// The surfaces of the lent triangles (docs/implementation/read.md 7.2): the triangles that share an edge, inside a cell
// and between two, and the connected same-facing components a pencil sees. What a cell decides alone is kept with its
// triangles (unified/lent_triangles.hpp); here are the edges that two cells share, and what an origin decides.
#pragma once

#include <cstdint>
#include <memory>
#include <vector>

#include "bolt/backend/pencil/visibility_map.hpp"

namespace bolt {

    // The cells of a carrier that lend their triangles to the maps of one kind, the numbers of those triangles, and the
    // edges two of the cells share. It looks at every cell and at the edges in the regions' faces, at no other
    // triangle.
    class LentCells {
    public:
        // `lamp_end` and `clip` as make_map has them.
        LentCells(const Carrier& carrier, bool lamp_end, const PencilClip* clip, PencilCounts* counts);

        const Carrier& carrier() const { return carrier_; }
        // The triangles of a cell; none where it does not lend.
        const LentTriangles& triangles(int cell) const { return (*lent_)[static_cast<std::size_t>(cell)]; }
        const std::shared_ptr<const std::vector<LentTriangles>>& all() const { return lent_; }
        const LentMesh& mesh(int cell) const;
        // The number of the cell's first triangle, in the order of the cells and of their triangles.
        int first(int cell) const { return first_[static_cast<std::size_t>(cell)]; }
        // The cells that are answered by lines.
        const std::vector<int>& unlent() const { return unlent_; }

        // An edge of a cell that has a triangle of another cell across it (or of its own, where the cell is a copy
        // whose place brings the two together); or, `cell` -1, that has none although the cell alone would say so: more
        // than two triangles share it.
        struct Link {
            int triangle = -1, edge = 0;
            int cell = -1, other = -1;
        };
        const std::vector<Link>& links(int cell) const;
        // The cells that hang together by such edges with this one, itself among them; none where it has no link.
        const std::vector<int>& linked(int cell) const;

    private:
        void find_links(PencilCounts* counts);

        const Carrier& carrier_;
        std::shared_ptr<const std::vector<LentTriangles>> lent_;
        std::vector<int> first_, unlent_;
        // By cell, its place among those with links, or -1; there its links and its group.
        std::vector<int> place_;
        std::vector<std::vector<Link>> links_;
        std::vector<int> group_;
        std::vector<std::vector<int>> groups_;
    };

    // What an origin (or a direction) makes of the triangles: by which side each faces it, which of its edges are a
    // boundary or a silhouette, and its component. Made cell by cell, for the cells that are asked for.
    class SeenSurfaces {
    public:
        SeenSurfaces(const LentCells& lent, const PencilView& view);
        // Whether another view sees the same surfaces.
        bool same_for(const PencilView& view) const;

        // Makes what is not there yet of the cells, on all threads.
        void add(const std::vector<int>& cells);

        // Of triangle t of a cell that was added: -1 or +1, or 0 edge-on; the number of its component, which is that of
        // its least triangle (-1: edge-on); the bits of its edges with no neighbour that faces as it does.
        int facing(int cell, int t) const { return facing_[at(cell, t)]; }
        int component(int cell, int t) const { return numbers_->number[at(cell, t)]; }
        std::uint8_t cut(int cell, int t) const { return cut_[at(cell, t)]; }
        // How many components the cell's triangles begin.
        long count(int cell) const { return count_[static_cast<std::size_t>(cell)]; }
        const std::shared_ptr<PencilComponents>& numbers() const { return numbers_; }

    private:
        std::size_t at(int cell, int t) const {
            return static_cast<std::size_t>(numbers_->first[static_cast<std::size_t>(cell)] + t);
        }
        void make(int cell);
        void join(const std::vector<int>& group);

        const LentCells& lent_;
        const PencilView view_;
        std::shared_ptr<PencilComponents> numbers_;
        std::vector<signed char> facing_;
        std::vector<std::uint8_t> cut_;
        std::vector<long> count_;
    };

}  // namespace bolt
