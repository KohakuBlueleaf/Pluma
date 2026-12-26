#include "project_slope.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace bolt::detail {

    namespace {

        Real dot3(const Vec3a& x, const Vec3a& y) {
            return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
        }

    }  // namespace

    Vec3a project_slope(const Vec3a& g0, int dim, int rank, const Real lambda[3], const Vec3a u[3],
                        const std::vector<HalfSpace3>& all, Real scale) {
        const Real eps = std::numeric_limits<Real>::epsilon();
        const auto tolerance = [&](const HalfSpace3& h, const Vec3a& g) {
            return 4.0 * eps *
                   (std::abs(h.a[0] * g[0]) + std::abs(h.a[1] * g[1]) + std::abs(h.a[2] * g[2]) + std::abs(h.c) +
                    scale * (std::abs(g[0]) + std::abs(g[1]) + std::abs(g[2])));
        };
        const auto violation = [&](const HalfSpace3& h, const Vec3a& g) {
            return dot3(h.a, g) - h.c - tolerance(h, g);
        };
        // A+ on the span
        Real pinv[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        for (int i = 0; i < rank; ++i) {
            for (std::size_t x = 0; x < 3; ++x) {
                for (std::size_t y = 0; y < 3; ++y) {
                    pinv[x][y] += u[i][x] * u[i][y] / lambda[i];
                }
            }
        }
        const auto residual = [&](const Vec3a& g) {
            const Vec3a d = {g[0] - g0[0], g[1] - g0[1], g[2] - g0[2]};
            Real r = 0.0;
            for (int i = 0; i < rank; ++i) {
                const Real w = dot3(u[i], d);
                r += lambda[i] * w * w;
            }
            return r;
        };
        std::vector<int> working;
        Vec3a g = g0;
        for (std::size_t pass = 0; pass <= all.size(); ++pass) {
            int worst = -1;
            Real worst_value = 0.0;
            // (the members of W hold at g by construction, to the rounding of the point: only the others are
            // asked)
            for (std::size_t k = 0; k < all.size(); ++k) {
                if (std::find(working.begin(), working.end(), static_cast<int>(k)) != working.end()) {
                    continue;
                }
                const Real v = violation(all[k], g);
                if (v > worst_value) {
                    worst_value = v;
                    worst = static_cast<int>(k);
                }
            }
            if (worst < 0) {
                return g;
            }
            working.push_back(worst);
            const std::size_t m = working.size();
            bool found = false;
            Real best_residual = std::numeric_limits<Real>::infinity();
            Vec3a best = g;
            // the subset (indices into W) of size t: the point of its planes' intersection nearest to g0
            const auto try_subset = [&](const std::size_t* pick, std::size_t t) {
                const HalfSpace3* h[3]{};
                for (std::size_t x = 0; x < t; ++x) {
                    h[x] = &all[static_cast<std::size_t>(working[pick[x]])];
                }
                Vec3a cand;
                if (static_cast<int>(t) == dim) {
                    // the corner: B g = c (Cramer), no g0 in it
                    if (t == 2) {
                        const Real det = h[0]->a[0] * h[1]->a[1] - h[0]->a[1] * h[1]->a[0];
                        if (std::abs(det) <=
                            4.0 * eps * (std::abs(h[0]->a[0] * h[1]->a[1]) + std::abs(h[0]->a[1] * h[1]->a[0]))) {
                            return;  // parallel
                        }
                        cand = {(h[0]->c * h[1]->a[1] - h[0]->a[1] * h[1]->c) / det,
                                (h[0]->a[0] * h[1]->c - h[0]->c * h[1]->a[0]) / det, 0.0};
                    } else {
                        const auto det3 = [](const Vec3a& p, const Vec3a& q, const Vec3a& r) {
                            return p[0] * (q[1] * r[2] - q[2] * r[1]) - p[1] * (q[0] * r[2] - q[2] * r[0]) +
                                   p[2] * (q[0] * r[1] - q[1] * r[0]);
                        };
                        const Real det = det3(h[0]->a, h[1]->a, h[2]->a);
                        const Real size =
                            std::sqrt(dot3(h[0]->a, h[0]->a) * dot3(h[1]->a, h[1]->a) * dot3(h[2]->a, h[2]->a));
                        if (!(std::abs(det) > 16.0 * eps * size)) {
                            return;
                        }
                        // the rows of B are the a's: B g = c; Cramer by replacing a column
                        const Vec3a col0 = {h[0]->a[0], h[1]->a[0], h[2]->a[0]},
                                    col1 = {h[0]->a[1], h[1]->a[1], h[2]->a[1]},
                                    col2 = {h[0]->a[2], h[1]->a[2], h[2]->a[2]}, rhs = {h[0]->c, h[1]->c, h[2]->c};
                        cand = {det3(rhs, col1, col2) / det, det3(col0, rhs, col2) / det, det3(col0, col1, rhs) / det};
                    }
                } else {
                    // M = B A+ B^T, mu = M^-1 (B g0 - c), g = g0 - A+ B^T mu
                    Vec3a pa[3];
                    for (std::size_t x = 0; x < t; ++x) {
                        for (std::size_t d = 0; d < 3; ++d) {
                            pa[x][d] = pinv[d][0] * h[x]->a[0] + pinv[d][1] * h[x]->a[1] + pinv[d][2] * h[x]->a[2];
                        }
                    }
                    Real mm[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
                    Real rhs[3] = {0, 0, 0};
                    Real product = 1.0;
                    for (std::size_t x = 0; x < t; ++x) {
                        rhs[x] = dot3(h[x]->a, g0) - h[x]->c;
                        for (std::size_t y = 0; y < t; ++y) {
                            mm[x][y] = dot3(h[x]->a, pa[y]);
                        }
                        product *= mm[x][x];
                    }
                    Real mu[3] = {0, 0, 0};
                    if (t == 1) {
                        if (!(mm[0][0] > 0.0)) {
                            return;
                        }
                        mu[0] = rhs[0] / mm[0][0];
                    } else {
                        const Real det = mm[0][0] * mm[1][1] - mm[0][1] * mm[1][0];
                        if (!(det > 16.0 * eps * product)) {
                            return;
                        }
                        mu[0] = (rhs[0] * mm[1][1] - mm[0][1] * rhs[1]) / det;
                        mu[1] = (mm[0][0] * rhs[1] - mm[1][0] * rhs[0]) / det;
                    }
                    cand = g0;
                    for (std::size_t x = 0; x < t; ++x) {
                        for (std::size_t d = 0; d < 3; ++d) {
                            cand[d] -= mu[x] * pa[x][d];
                        }
                    }
                }
                // (the planes of the subset hold at the candidate by construction, to the rounding of the
                // point: the other members of W are asked)
                for (std::size_t x = 0; x < m; ++x) {
                    bool defining = false;
                    for (std::size_t y = 0; y < t; ++y) {
                        defining = defining || pick[y] == x;
                    }
                    if (!defining && violation(all[static_cast<std::size_t>(working[x])], cand) > 0.0) {
                        return;
                    }
                }
                const Real r = residual(cand);
                if (r < best_residual) {
                    best_residual = r;
                    best = cand;
                    found = true;
                }
            };
            for (std::size_t a = 0; a < m; ++a) {
                const std::size_t one[1] = {a};
                try_subset(one, 1);
                if (rank < 2) {
                    continue;
                }
                for (std::size_t b = a + 1; b < m; ++b) {
                    const std::size_t two[2] = {a, b};
                    try_subset(two, 2);
                    if (rank < 3) {
                        continue;
                    }
                    for (std::size_t c = b + 1; c < m; ++c) {
                        const std::size_t three[3] = {a, b, c};
                        try_subset(three, 3);
                    }
                }
            }
            if (!found) {
                break;
            }
            g = best;
        }
        // Not reached in exact arithmetic (a pass that finds no feasible candidate over the working set, whose
        // minimiser exists since the set holds 0): the set is convex and holds 0, so the slope is shrunk toward
        // 0 until every half-space holds, which is admissible and the nearest point of the segment from 0 to
        // the last minimiser.
        Real shrink = 1.0;
        for (const HalfSpace3& h : all) {
            const Real along = dot3(h.a, g);
            if (along > h.c && along > 0.0) {
                shrink = std::min(shrink, std::max<Real>(h.c, 0.0) / along);
            }
        }
        return {shrink * g[0], shrink * g[1], shrink * g[2]};
    }

}  // namespace bolt::detail
