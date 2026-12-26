// The lines of the in-entries: the regular lattice of each one's places and directions.
#pragma once

#include <cstddef>
#include <vector>

#include "line_walk.hpp"

namespace bolt::detail::tables {

    class EntryLines {
    public:
        EntryLines(const TabledCell& cell, const Elements& elements, const Content& content, const Places& places,
                   const LineWalk& walk);

        // Follows the lines of the in-entry `i`.
        void follow(long i, Collector& c) const;

    private:
        Vec3 direction(int face, int square, int a, int b, int side) const;
        void project();

        const TabledCell& cell_;
        const Elements& elements_;
        const Content& content_;
        const Places& places_;
        const LineWalk& walk_;
        // By face and square the starts of the lines that share one projection, and by in-entry its first in them.
        std::vector<std::vector<TriangleTree::EntrySample>> views_;
        std::vector<std::size_t> offsets_;
    };

}  // namespace bolt::detail::tables
