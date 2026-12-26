#include "stencil_slope.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include "project_slope.hpp"
#include "bolt/frontend/formula/formula_constants.hpp"

namespace bolt::detail {

    using formula_constants::SLOPE_EIGENVALUE_FLOOR;

    namespace {

        // The unit eigenvector of the larger eigenvalue l1 of the symmetric 2 x 2 [[a00, a01], [a01, a11]]: (l1 -
        // a11, a01) and (a01, l1 - a00) are both multiples of it, and each one is the difference of two nearly
        // equal numbers where the other is not (a01 a rounding off zero beside l1 = a11 makes the first a vector of
        // rounding, and the slope along the wrong axis): the one of the larger norm is taken; a stencil with no
        // preferred direction (both zero) has the axis t1.
        Vec2 principal_axis(Real a00, Real a01, Real a11, Real l1) {
            Vec2 e1{l1 - a11, a01};
            const Vec2 alternative{a01, l1 - a00};
            if (alternative.x * alternative.x + alternative.y * alternative.y > e1.x * e1.x + e1.y * e1.y) {
                e1 = alternative;
            }
            const Real n1 = std::sqrt(e1.x * e1.x + e1.y * e1.y);
            if (!(n1 > 0.0)) {
                return Vec2{1.0, 0.0};
            }
            return Vec2{e1.x / n1, e1.y / n1};
        }

        // THE CONSTRAINED SLOPE of one colour channel. The patch's slope g (two numbers along its axes) is the
        // minimiser of the least-squares residual of the fit over its stencil, the sum over the neighbours of
        // (g . d_r - (S_r - S_p))^2 = (g - g0)^T A (g - g0) + const (g0 the unconstrained fit, A the sum of d d^T),
        // SUBJECT TO linear constraints a . g <= b: (C1) for every neighbour r, S_min <= S_p + g . d_r <= S_max
        // (the patch's own piece at each neighbour's centroid stays inside the range of the stencil's means, the
        // patch included), (C2) for every vertex v of the patch's fragments, S_p + g . (v - c_p) >= 0 (the radiance
        // is not negative on the patch). Every b is not negative, so g = 0 is admissible and the admissible set is
        // a convex polygon that contains it; for a stencil of full rank the residual is strictly convex, so the
        // minimiser is unique and is the projection of g0 onto the polygon in the metric A: it is CONTINUOUS in the
        // data (a constraint violated by a rounding amount moves g by a rounding amount, and a constraint that
        // passes from slack to violated moves it from nothing), it is g0 itself whenever g0 is admissible (an
        // affine field that is not negative on the patch is reproduced exactly), and where the light jumps it
        // removes only the component that would carry the patch past the stencil's range. It is found exactly: when
        // g0 is admissible it is g0; otherwise at least one constraint active at the minimiser is violated by g0
        // (the minimiser g* has A (g0 - g*) = sum of l_k a_k with l_k >= 0, and (g0 - g*)^T A (g0 - g*) =
        // sum of l_k a_k . (g0 - g*) > 0), so the candidates are the projections of g0 onto the line of one
        // violated constraint and the intersections of the line of a violated constraint with the line of any
        // other; the admissible one of least residual is the minimiser. A stencil of rank 1 (every neighbour on one
        // line: `full_rank` false) has no slope across it: the unknown is the slope along the axis e1, an interval,
        // and g is g0 clamped into it. Whether a constraint holds is decided with a tolerance that is the rounding
        // of the evaluation: 4 units of the last place of the sum of the magnitudes of the two products, the sum
        // and b (gamma_3 of the three operations, with the rounding of the means that went into b), and of the
        // OFFSETS, which are differences of coordinates of magnitude up to `scale` (the largest coordinate of the
        // centroids and vertices in the cell's frame), each with an absolute rounding of eps scale, so that a . g
        // has an absolute rounding of eps scale (|g_x| + |g_y|) more: a violation below the sum moves g by about
        // that, never by a finite amount.
        std::array<Real, 2> constrained_slope(const std::array<Real, 2>& g0, Real a00, Real a01, Real a11,
                                              bool full_rank, const Vec2& e1, Real scale,
                                              const std::vector<std::array<Real, 3>>& planes) {
            const Real eps = std::numeric_limits<Real>::epsilon();
            const auto excess = [&](const std::array<Real, 3>& c, const std::array<Real, 2>& g) {
                const Real x = c[0] * g[0], y = c[1] * g[1];
                return x + y - c[2] -
                       4.0 * eps *
                           (std::abs(x) + std::abs(y) + std::abs(c[2]) + scale * (std::abs(g[0]) + std::abs(g[1])));
            };
            if (!full_rank) {
                Real low = -std::numeric_limits<Real>::infinity(), high = std::numeric_limits<Real>::infinity();
                for (const auto& c : planes) {
                    const Real along = c[0] * e1.x + c[1] * e1.y;
                    if (along > 0.0) {
                        high = std::min(high, c[2] / along);
                    } else if (along < 0.0) {
                        low = std::max(low, c[2] / along);
                    }
                }
                const Real t = std::min(high, std::max(low, g0[0] * e1.x + g0[1] * e1.y));
                return {t * e1.x, t * e1.y};
            }
            // (the unconstrained fit admissible: it is the answer)
            bool any_violated = false;
            for (const auto& c : planes) {
                if (excess(c, g0) > 0.0) {
                    any_violated = true;
                    break;
                }
            }
            if (!any_violated) {
                return g0;
            }
            const Real trace = a00 + a11, det = a00 * a11 - a01 * a01;
            const Real discriminant = std::sqrt(std::max<Real>(0.0, 0.25 * trace * trace - det));
            const Real lambda[3] = {Real(0.5 * trace + discriminant), Real(0.5 * trace - discriminant), 1.0};
            const Vec3a u[3] = {{e1.x, e1.y, 0.0}, {-e1.y, e1.x, 0.0}, {0.0, 0.0, 1.0}};
            std::vector<HalfSpace3> all;
            all.reserve(planes.size());
            for (const auto& c : planes) {
                all.push_back({{c[0], c[1], 0.0}, c[2]});
            }
            const Vec3a g = project_slope({g0[0], g0[1], 0.0}, 2, 2, lambda, u, all, scale);
            return {g[0], g[1]};
        }

    }  // namespace

    std::vector<std::array<Real, 2>> fit_coefficients(const std::vector<std::array<Real, 2>>& d) {
        Real a00 = 0.0, a01 = 0.0, a11 = 0.0;
        for (const auto& o : d) {
            a00 += o[0] * o[0];
            a01 += o[0] * o[1];
            a11 += o[1] * o[1];
        }
        std::vector<std::array<Real, 2>> out(d.size(), std::array<Real, 2>{0.0, 0.0});
        const Real tr = a00 + a11, det = a00 * a11 - a01 * a01;
        const Real disc = std::sqrt(std::max<Real>(0.0, 0.25 * tr * tr - det));
        const Real l1 = 0.5 * tr + disc, l2 = 0.5 * tr - disc;
        if (!(l1 > 0.0)) {
            return out;
        }
        const Vec2 e1 = principal_axis(a00, a01, a11, l1);
        const Vec2 e2{-e1.y, e1.x};
        for (std::size_t r = 0; r < d.size(); ++r) {
            const Real b1 = e1.x * d[r][0] + e1.y * d[r][1];
            out[r][0] += e1.x * b1 / l1;
            out[r][1] += e1.y * b1 / l1;
            if (l2 > SLOPE_EIGENVALUE_FLOOR * l1) {
                const Real b2 = e2.x * d[r][0] + e2.y * d[r][1];
                out[r][0] += e2.x * b2 / l2;
                out[r][1] += e2.y * b2 / l2;
            }
        }
        return out;
    }

    bool stencil_slope(const std::vector<std::array<Real, 2>>& offsets, const std::vector<std::array<Real, 2>>& vertex,
                       Real scale, const Colour& own, const std::vector<Colour>& values, Colour* gx, Colour* gy) {
        const std::vector<std::array<Real, 2>> coefficient = fit_coefficients(offsets);
        // The unconstrained fit g0 of each channel, then the constrained slope (see constrained_slope: the
        // range of the stencil's means, no negative radiance on the patch), each channel its own.
        Real a00 = 0.0, a01 = 0.0, a11 = 0.0;
        for (const auto& o : offsets) {
            a00 += o[0] * o[0];
            a01 += o[0] * o[1];
            a11 += o[1] * o[1];
        }
        const Real trace = a00 + a11, determinant = a00 * a11 - a01 * a01;
        const Real discriminant = std::sqrt(std::max<Real>(0.0, 0.25 * trace * trace - determinant));
        const Real l1 = 0.5 * trace + discriminant, l2 = 0.5 * trace - discriminant;
        if (!(l1 > 0.0)) {
            return false;  // no neighbour: no slope
        }
        const bool full_rank = l2 > SLOPE_EIGENVALUE_FLOOR * l1;
        const Vec2 axis = principal_axis(a00, a01, a11, l1);
        Real gxs[3], gys[3];
        const Real o[3] = {own.x, own.y, own.z};
        for (int c = 0; c < 3; ++c) {
            std::array<Real, 2> g0 = {0.0, 0.0};
            Real lowest = o[c], highest = o[c];
            for (std::size_t k = 0; k < offsets.size(); ++k) {
                const Colour& w = values[k];
                const Real value = c == 0 ? w.x : c == 1 ? w.y : w.z;
                g0[0] += coefficient[k][0] * (value - o[c]);
                g0[1] += coefficient[k][1] * (value - o[c]);
                lowest = std::min(lowest, value);
                highest = std::max(highest, value);
            }
            std::vector<std::array<Real, 3>> planes;
            for (std::size_t k = 0; k < offsets.size(); ++k) {
                planes.push_back({offsets[k][0], offsets[k][1], highest - o[c]});
                planes.push_back({-offsets[k][0], -offsets[k][1], o[c] - lowest});
            }
            for (const auto& v : vertex) {
                planes.push_back({-v[0], -v[1], std::max<Real>(o[c], 0.0)});
            }
            const std::array<Real, 2> g = constrained_slope(g0, a00, a01, a11, full_rank, axis, scale, planes);
            gxs[c] = g[0];
            gys[c] = g[1];
        }
        *gx = Colour{gxs[0], gxs[1], gxs[2]};
        *gy = Colour{gys[0], gys[1], gys[2]};
        return true;
    }

}  // namespace bolt::detail
