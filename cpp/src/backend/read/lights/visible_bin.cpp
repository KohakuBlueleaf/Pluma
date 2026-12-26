#include "visible_bin.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/numerics.hpp"

namespace bolt::light_maps {

    std::vector<SupportBox> support_boxes(const std::vector<std::array<Vec3, 3>>& triangles) {
        std::vector<SupportBox> boxes;
        if (triangles.size() < RUN) {
            return boxes;
        }
        boxes.reserve((triangles.size() + RUN - 1) / RUN);
        for (std::size_t start = 0; start < triangles.size(); start += RUN) {
            Vec3 lo = triangles[start][0], hi = lo;
            bool valid = true;
            for (std::size_t i = start; i < std::min(start + RUN, triangles.size()); ++i) {
                for (Vec3 p : triangles[i]) {
                    valid = valid && std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
                    lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                    hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                }
            }
            if (!valid) {
                const Real inf = std::numeric_limits<Real>::infinity();
                lo = {-inf, -inf, -inf};
                hi = {inf, inf, inf};
            }
            boxes.push_back({lo, hi});
        }
        return boxes;
    }

    int clip_bin(const Vec3* vertices, int count, Vec3 origin, Vec3 normal, Real offset, Vec3* out) {
        int n = 0;
        for (int i = 0; i < count; ++i) {
            const Vec3 p = vertices[i], q = vertices[(i + 1) % count];
            const Real a = dot(p - origin, normal) + offset, b = dot(q - origin, normal) + offset;
            if (a >= 0) {
                out[n++] = p;
            }
            if ((a < 0 && b > 0) || (a > 0 && b < 0)) {
                out[n++] = p + (a / (a - b)) * (q - p);
            }
        }
        return n;
    }

    bool lit_pieces(const std::array<Vec3, 3>& bin, Vec3 x, const std::vector<std::array<Vec3, 3>>& support,
                    std::size_t budget, std::vector<LitPolygon>& pieces, ReadStats* stats,
                    const std::vector<SupportBox>& boxes) {
        // Publish only a complete subtraction. A rejected attempt must not
        // leave fragments for a later moment or uncertain-area split.
        pieces.clear();
        if (support.size() > budget) {
            return false;
        }
        // One triangular input per face sample across *all* piece visits.
        // Each input visits at most four planes, each adding at most one vertex.
        std::size_t vertices = 3 * budget;
        Vec3 lo = x, hi = x;
        for (Vec3 p : bin) {
            lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
            hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
        }
        std::vector<LitPolygon> live;
        live.emplace_back(bin.begin(), bin.end());
        const Real round = numerics().gather_in_face;
        for (std::size_t next = 0; next < support.size() && !live.empty();) {
            // A strict gap implies the existing scalar gap for every member.
            // No sorting, no consumption of the clipping budget on box rejects.
            if (!boxes.empty() && next % RUN == 0) {
                const auto& box = boxes[next / RUN];
                if (stats) {
                    ++stats->box_tests;
                }
                if (box[1].x < lo.x || box[0].x > hi.x || box[1].y < lo.y || box[0].y > hi.y || box[1].z < lo.z ||
                    box[0].z > hi.z) {
                    const auto skip = std::min(RUN, support.size() - next);
                    if (stats) {
                        stats->box_skipped += skip;
                    }
                    next += skip;
                    continue;
                }
            }
            const auto& t = support[next++];
            if (stats != nullptr) {
                ++stats->support_triangles;
            }
            // Every possible connection lies in conv(x, bin). A strict
            // coordinate gap needs no plane arithmetic, even at grazing angles.
            const auto gap = [&](int j) {
                return (t[0][j] < lo[j] && t[1][j] < lo[j] && t[2][j] < lo[j]) ||
                       (t[0][j] > hi[j] && t[1][j] > hi[j] && t[2][j] > hi[j]);
            };
            if (gap(0) || gap(1) || gap(2)) {
                continue;
            }
            const Vec3 n = cross(t[1] - t[0], t[2] - t[0]);
            const Real h = dot(n, t[0] - x);
            const Real slack = round * length(n) * (length(t[0] - x) + length(t[1] - t[0]) + length(t[2] - t[0]));
            if (std::abs(h) <= slack) {
                continue;
            }
            const Real sign = h > 0 ? 1 : -1;
            const Vec3 planes[] = {sign * n, sign * cross(t[0] - x, t[1] - x), sign * cross(t[1] - x, t[2] - x),
                                   sign * cross(t[2] - x, t[0] - x)};
            bool outside = false;
            for (int i = 0; i < 4; ++i) {
                const Vec3 origin = i == 0 ? t[0] : x;
                if (std::none_of(bin.begin(), bin.end(),
                                 [&](Vec3 y) { return dot(y - origin, planes[i]) > (i == 0 ? slack : Real(0)); })) {
                    outside = true;
                    break;
                }
            }
            if (outside) {
                continue;
            }
            std::vector<LitPolygon> remaining;
            for (auto& piece : live) {
                if (piece.size() > vertices) {
                    return false;
                }
                vertices -= piece.size();
                // A later cone plane can exclude this entire convex piece.
                // Check before splitting it at an earlier, irrelevant plane.
                bool apart = false;
                for (int i = 1; i < 4 && !apart; ++i) {
                    apart = std::all_of(piece.begin(), piece.end(), [&](Vec3 p) { return dot(p - x, planes[i]) < 0; });
                }
                if (apart) {
                    remaining.push_back(std::move(piece));
                    if (remaining.size() > budget) {
                        return false;
                    }
                    continue;
                }
                for (int i = 0; i < 4 && piece.size() >= 3; ++i) {
                    const Vec3 origin = i == 0 ? t[0] : x;
                    const int count = static_cast<int>(piece.size());
                    bool negative = false, positive = false;
                    for (Vec3 p : piece) {
                        const Real d = dot(p - origin, planes[i]);
                        negative = negative || d < 0;
                        positive = positive || d > 0;
                    }
                    if (!positive) {
                        remaining.push_back(std::move(piece));
                        if (remaining.size() > budget) {
                            return false;
                        }
                        break;
                    }
                    if (!negative) {
                        continue;
                    }
                    if (stats != nullptr) {
                        stats->shadow_clip_edges += 2LL * count;
                    }
                    LitPolygon lit(2 * count), inside(2 * count);
                    lit.resize(clip_bin(piece.data(), count, origin, -1 * planes[i], 0, lit.data()));
                    inside.resize(clip_bin(piece.data(), count, origin, planes[i], 0, inside.data()));
                    if (lit.size() >= 3) {
                        remaining.push_back(std::move(lit));
                        if (remaining.size() > budget) {
                            return false;
                        }
                    }
                    piece.swap(inside);
                }
            }
            live.swap(remaining);
        }
        pieces.swap(live);
        return true;
    }

    Vec3 bin_moment(const Vec3* visible, int count, Vec3 x, Vec3 normal) {
        // Clip in the receiver frame so world-space rounding cannot
        // erase a horizon intersection's offset before integration.
        Vec3 relative[4], poly[5];
        for (int i = 0; i < count; ++i) {
            relative[i] = visible[i] - x;
        }
        const int n = clip_bin(relative, count, {}, normal, 0, poly);
        if (n < 3) {
            return {};
        }
        Vec3 m{};
        for (int i = 0; i < n; ++i) {
            const Vec3 p = poly[i], q = poly[(i + 1) % n];
            const Vec3 axis = cross(p, q);
            const Real size = length(axis);
            if (size > 0) {
                m = m + (0.5 * std::atan2(size, dot(p, q)) / size) * axis;
            }
        }
        return dot(m, poly[0]) < 0 ? -1 * m : m;
    }

}  // namespace bolt::light_maps
