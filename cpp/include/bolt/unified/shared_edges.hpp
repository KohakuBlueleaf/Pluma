// The edges that triangles share exactly: directed edges brought together by their two corners.
#pragma once

#include <algorithm>
#include <cstddef>
#include <tuple>
#include <vector>

#include "bolt/core/vec.hpp"

namespace bolt {

    // The edge from corner `edge` of a triangle to the next: its corners in order (lo before hi), and whether the
    // triangle runs it from lo to hi. `owner` is whoever's triangle it is.
    struct DirectedEdge {
        Vec3 lo, hi;
        int owner = 0, triangle = 0, edge = 0;
        bool forward = true;

        static bool before(const Vec3& a, const Vec3& b) { return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z); }
        static bool same(const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
        bool same_place(const DirectedEdge& o) const { return same(lo, o.lo) && same(hi, o.hi); }
    };

    // Adds the edge from a to b, unless it is a point.
    inline void add_edge(std::vector<DirectedEdge>* edges, Vec3 a, Vec3 b, int owner, int triangle, int edge) {
        if (DirectedEdge::same(a, b)) {
            return;
        }
        const bool forward = DirectedEdge::before(a, b);
        edges->push_back({forward ? a : b, forward ? b : a, owner, triangle, edge, forward});
    }

    // Calls take(first, last) for every set of edges with the same two corners. The edges are put in order.
    template <class Take> void by_place(std::vector<DirectedEdge>* edges, const Take& take) {
        std::sort(edges->begin(), edges->end(), [](const DirectedEdge& a, const DirectedEdge& b) {
            return DirectedEdge::same(a.lo, b.lo) ? DirectedEdge::before(a.hi, b.hi) : DirectedEdge::before(a.lo, b.lo);
        });
        for (std::size_t i = 0, j; i < edges->size(); i = j) {
            for (j = i + 1; j < edges->size() && (*edges)[j].same_place((*edges)[i]); ++j) {
            }
            take(edges->data() + i, edges->data() + j);
        }
    }

    // Whether the edges are those of two triangles that run them in opposite directions, and no third.
    inline bool joined(const DirectedEdge* first, const DirectedEdge* last) {
        return last - first == 2 && first[0].forward != first[1].forward;
    }

}  // namespace bolt
