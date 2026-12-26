// The parts of a face that something stands on, and the ways over the open surface about them.
#pragma once

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "../geometry/formula_geometry.hpp"

namespace bolt::detail {

    // THE OPEN SURFACE. A covered part of a face is a strip another cell's solid stands on (a wall's foot on a
    // floor): the fragments of the dark patches (see fix_support). Light on the face is discontinuous across
    // it, so a reconstruction joins two points only through OPEN surface (`CoveredPart`, by face).
    struct CoveredPart {
        Poly3 poly;
        Vec3 lo{}, hi{};
        Real tol = 0.0;
    };
    using CoveredParts = std::vector<std::vector<CoveredPart>>;

    // The straight segment from p to q in the plane of face `face` passes through a covered part of the face:
    // a stretch longer than the kind's component tolerance (of the polygon's extent) lies inside a covered
    // polygon. A segment that only touches a covered part's corner or runs along its border does not.
    bool through_covered(const CoveredParts* covered, int face, Vec3 p, Vec3 q);

    // The length of the shortest path from a to b over OPEN surface (never through a covered part), in the
    // metric `norm` of a difference of two points (a Euclidean length, or the norm in a patch's units), or
    // `limit` when there is none shorter: the path is straight where the segment is open, else it bends at
    // the corners of the covered parts (a shortest path over a plane with convex obstacles runs between
    // their corners): the vertices that could lie on a path shorter than the limit, joined where the
    // segment between them is open, the shortest path by Dijkstra's method.
    template <class Norm>
    Real open_length(const CoveredParts* covered, int face, Vec3 a, Vec3 b, const Norm& norm, Real limit) {
        const Real direct = norm(b - a);
        if (!through_covered(covered, face, a, b)) {
            return direct < limit ? direct : limit;
        }
        std::vector<Vec3> node = {a, b};
        for (const CoveredPart& c : (*covered)[static_cast<std::size_t>(face)]) {
            for (const Vec3& v : c.poly) {
                if (norm(v - a) + norm(b - v) < limit) {
                    node.push_back(v);
                }
            }
        }
        const std::size_t n = node.size();
        std::vector<Real> best(n, limit);
        std::vector<char> done(n, 0);
        best[0] = 0.0;
        for (std::size_t round = 0; round < n; ++round) {
            std::size_t u = n;
            for (std::size_t k = 0; k < n; ++k) {
                if (!done[k] && best[k] < limit && (u == n || best[k] < best[u])) {
                    u = k;
                }
            }
            if (u == n || u == 1) {
                break;
            }
            done[u] = 1;
            for (std::size_t k = 0; k < n; ++k) {
                if (done[k]) {
                    continue;
                }
                const Real d = best[u] + norm(node[k] - node[u]);
                if (d < best[k] && !through_covered(covered, face, node[u], node[k])) {
                    best[k] = d;
                }
            }
        }
        return best[1];
    }

}  // namespace bolt::detail
