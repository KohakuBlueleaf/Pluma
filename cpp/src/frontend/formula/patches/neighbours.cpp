#include "../formula_patches.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

#include "stencil_slope.hpp"

namespace bolt::detail {

    void PatchSet::neighbour_table(std::vector<Colour>* out) const {
        out->assign(static_cast<std::size_t>(2 * AXES * leaving_count_), Colour{});
        for (std::size_t k = 0; k < out->size(); k += 2) {
            (*out)[k] = {-1.0, -1.0, 0.0};
        }
        const auto put = [&](int l, int axis, int side, int unknown, Real spacing) {
            const std::size_t at = static_cast<std::size_t>(2 * (AXES * l + axis));
            Colour& u = (*out)[at];
            Colour& h = (*out)[at + 1];
            (side < 0 ? u.x : u.y) = static_cast<Real>(unknown);
            (side < 0 ? h.x : h.y) = spacing;
        };
        const Real inv = 1.0 / static_cast<Real>(K_);
        for (int p = 0; p < count(); ++p) {
            const Patch& P = patches_[static_cast<std::size_t>(p)];
            // The spatial axes: a box's are the cell frame's, a patch's are its own tangents.
            std::vector<Vec3> axis;
            if (P.box) {
                axis = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
            } else {
                axis = {P.frame.t1, P.frame.t2};
            }
            // By axis and side: the nearest neighbour whose centroid lies on that side along
            // the axis, the axis being the one its offset is largest along; its spacing.
            std::vector<std::array<int, 2>> best(axis.size(), {-1, -1});
            std::vector<std::array<Real, 2>> spacing(axis.size(), {0.0, 0.0});
            std::vector<std::array<Real, 2>> nearest(axis.size(), {0.0, 0.0});
            for (const int r : P.neighbours) {
                if (r == p) {
                    continue;
                }
                const Vec3 d = patches_[static_cast<std::size_t>(r)].centroid - P.centroid;
                std::size_t a = 0;
                for (std::size_t b = 1; b < axis.size(); ++b) {
                    if (std::abs(dot(d, axis[b])) > std::abs(dot(d, axis[a]))) {
                        a = b;
                    }
                }
                const Real along = dot(d, axis[a]);
                if (along == 0.0) {
                    continue;
                }
                const int side = along < 0.0 ? 0 : 1;
                const Real dist = length(d);
                if (best[a][static_cast<std::size_t>(side)] < 0 || dist < nearest[a][static_cast<std::size_t>(side)]) {
                    best[a][static_cast<std::size_t>(side)] = r;
                    nearest[a][static_cast<std::size_t>(side)] = dist;
                    spacing[a][static_cast<std::size_t>(side)] = std::abs(along);
                }
            }
            const int states = P.uniform ? 1 : (P.box ? 2 * K_ * K_ : K_ * K_);
            for (int s = 0; s < states; ++s) {
                const int l = leaving_first_[static_cast<std::size_t>(p)] + s;
                for (std::size_t a = 0; a < axis.size(); ++a) {
                    for (int side = 0; side < 2; ++side) {
                        const int r = best[a][static_cast<std::size_t>(side)];
                        if (r < 0) {
                            continue;
                        }
                        const int q = neighbour_state(p, s, r);
                        if (q >= 0) {
                            put(l, static_cast<int>(a), side == 0 ? -1 : 1, q,
                                spacing[a][static_cast<std::size_t>(side)]);
                        }
                    }
                }
                if (!P.uniform) {
                    const int local = s % (K_ * K_), iu = local % K_, iv = local / K_;
                    const int base = s - local;
                    const int first = leaving_first_[static_cast<std::size_t>(p)] + base;
                    if (iu > 0) {
                        put(l, 3, -1, first + local - 1, inv);
                    }
                    if (iu + 1 < K_) {
                        put(l, 3, 1, first + local + 1, inv);
                    }
                    if (iv > 0) {
                        put(l, 4, -1, first + local - K_, inv);
                    }
                    if (iv + 1 < K_) {
                        put(l, 4, 1, first + local + K_, inv);
                    }
                }
            }
        }
    }

    void PatchSet::arrival_slopes(const std::vector<Colour>& arrival, std::vector<Colour>* slopes) const {
        slopes->assign(2 * arrival.size(), Colour{});
        for (std::size_t p = 0; p < patches_.size(); ++p) {
            const Patch& P = patches_[p];
            if (P.box || !P.uniform) {
                continue;
            }
            const Colour own = arrival[static_cast<std::size_t>(arriving_first_[p])];
            std::vector<int> ids;
            std::vector<std::array<Real, 2>> offsets;
            std::vector<Colour> values;
            for (const int r : P.neighbours) {
                const Patch& Q = patches_[static_cast<std::size_t>(r)];
                if (r == static_cast<int>(p) || Q.box || !Q.uniform) {
                    continue;
                }
                const Vec3 d = Q.centroid - P.centroid;
                ids.push_back(r);
                offsets.push_back({dot(d, P.frame.t1), dot(d, P.frame.t2)});
                values.push_back(arrival[static_cast<std::size_t>(arriving_first_[static_cast<std::size_t>(r)])]);
            }
            std::vector<std::array<Real, 2>> vertex;
            // the largest coordinate of the points the offsets are made of (the rounding of the offsets)
            Real scale = std::max({std::abs(P.centroid.x), std::abs(P.centroid.y), std::abs(P.centroid.z)});
            for (const int r : ids) {
                const Vec3 c = patches_[static_cast<std::size_t>(r)].centroid;
                scale = std::max({scale, std::abs(c.x), std::abs(c.y), std::abs(c.z)});
            }
            // (the constraint at a vertex is linear in it: the hull's vertices carry all of them)
            for (const Vec3& v : P.hull) {
                scale = std::max({scale, std::abs(v.x), std::abs(v.y), std::abs(v.z)});
                vertex.push_back({dot(v - P.centroid, P.frame.t1), dot(v - P.centroid, P.frame.t2)});
            }
            Colour gx, gy;
            if (stencil_slope(offsets, vertex, scale, own, values, &gx, &gy)) {
                (*slopes)[static_cast<std::size_t>(2 * arriving_first_[p])] = gx;
                (*slopes)[static_cast<std::size_t>(2 * arriving_first_[p] + 1)] = gy;
            }
        }
    }

    void PatchSet::slope_fit(int p, std::vector<Fit>* out) const {
        out->clear();
        const Patch& P = patches_[static_cast<std::size_t>(p)];
        if (P.box) {
            return;
        }
        std::vector<int> ids;
        std::vector<std::array<Real, 2>> offsets;
        for (const int r : P.neighbours) {
            if (r == p || patches_[static_cast<std::size_t>(r)].box) {
                continue;
            }
            const Vec3 d = patches_[static_cast<std::size_t>(r)].centroid - P.centroid;
            ids.push_back(r);
            offsets.push_back({dot(d, P.frame.t1), dot(d, P.frame.t2)});
        }
        const std::vector<std::array<Real, 2>> coefficient = fit_coefficients(offsets);
        for (std::size_t k = 0; k < ids.size(); ++k) {
            Fit f;
            f.patch = ids[k];
            f.c[0] = coefficient[k][0];
            f.c[1] = coefficient[k][1];
            f.d[0] = offsets[k][0];
            f.d[1] = offsets[k][1];
            out->push_back(f);
        }
    }

}  // namespace bolt::detail
