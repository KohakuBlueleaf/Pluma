// The slope nearest to a fit among those that a set of half-spaces admits.
#pragma once

#include <array>
#include <vector>

#include "bolt/core/real.hpp"

namespace bolt::detail {

    using Vec3a = std::array<Real, 3>;

    // a . g <= c
    struct HalfSpace3 {
        Vec3a a;
        Real c;
    };

    // THE PROJECTION IN THE METRIC OF THE FIT, written at its count. The slope g (a vector of `dim` = 2 or 3
    // components, in the span of the `rank` orthonormal directions u_i, the eigenvectors of A = sum d d^T of
    // the stencil with eigenvalue lambda_i above the floor) nearest to g0 in the metric A, (g - g0)^T A (g -
    // g0) = sum_i lambda_i (u_i . (g - g0))^2, among those with a . g <= c for every half-space of `all`; the
    // set contains 0 (every c is not negative), so it is not empty, and the objective is strictly convex on the
    // span: the minimiser is UNIQUE. It is the point of the intersection of the planes of its ACTIVE
    // half-spaces nearest to g0 (the optimality conditions: A (g0 - g) = sum of mu_k a_k, mu_k >= 0 on the
    // active ones), at most `rank` of them. The method is the CUTTING PLANES: the working set W starts empty;
    // the minimiser over W is found by trying every subset of up to `rank` members of W (the point of the
    // planes' intersection nearest to g0 in the metric: g0 - A+ B^T (B A+ B^T)^-1 (B g0 - c), A+ the
    // pseudo-inverse on the span; the corner itself, B g = c, when the subset has `dim` members, so that no
    // cancellation against g0 enters; the feasible candidate of least residual is the minimiser: it is a
    // feasible point and the true minimiser is among the candidates); then the most violated half-space of the
    // whole set (a scan of `all`, beyond the rounding of its evaluation: 4 eps times the magnitudes of its
    // terms and `scale` the largest coordinate of the points the offsets are made of) joins W, and so on until
    // none is violated. Termination: a half-space in W is satisfied by the minimiser over W, so each pass adds
    // a half-space that is not in W: at most |all| passes, and the last minimiser, feasible for the whole set
    // and optimal over a subset of it, is the minimiser of the whole. The count: a pass is one scan of |all|
    // half-spaces and the subsets of W (|W|^rank); the passes are as many as half-spaces the search has to add
    // (the active ones and a few more), never all pairs of half-spaces times a scan of all of them.
    Vec3a project_slope(const Vec3a& g0, int dim, int rank, const Real lambda[3], const Vec3a u[3],
                        const std::vector<HalfSpace3>& all, Real scale);

}  // namespace bolt::detail
