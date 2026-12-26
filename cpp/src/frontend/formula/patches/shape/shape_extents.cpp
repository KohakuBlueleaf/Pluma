#include "shape_builder.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "convex_hull.hpp"
#include "../support.hpp"

namespace bolt::detail {

    void ShapeBuilder::find_frames() {
        // The triangles of a plane: a surface cut into several triangles (a quad has two) is one surface.
        std::map<int, int> plane_pieces;
        for (const Piece& pc : pieces_) {
            ++plane_pieces[pc.plane];
        }
        for (Patch& p : shape_.patches) {
            find_frame(p, plane_pieces);
        }
    }

    void ShapeBuilder::find_frame(Patch& p, const std::map<int, int>& plane_pieces) const {
        std::sort(p.fragments.begin(), p.fragments.end());
        Vec3 mean{};
        for (const int fi : p.fragments) {
            const Fragment& f = shape_.fragments[static_cast<std::size_t>(fi)];
            const Piece& pc = pieces_[static_cast<std::size_t>(f.piece)];
            p.area += f.area;
            mean = mean + (f.area * static_cast<Real>(p.side)) * f.normal;
            if (p.face < 0 && pc.face >= 0) {
                p.face = pc.face;
            }
        }
        const Fragment& first = shape_.fragments[static_cast<std::size_t>(p.fragments.front())];
        p.normal = length(mean) > 0.0 ? normalize(mean) : static_cast<Real>(p.side) * first.normal;
        const Piece& first_piece = pieces_[static_cast<std::size_t>(first.piece)];
        Vec3 t1 = first_piece.frame.t1 - dot(first_piece.frame.t1, p.normal) * p.normal;
        if (!(length(t1) > 0.0)) {
            t1 = first_piece.frame.t2 - dot(first_piece.frame.t2, p.normal) * p.normal;
        }
        // THE SQUARES OF A FLAT SURFACE ARE THE SURFACE'S, NOT ITS TRIANGLES': a patch that lies in a plane
        // of several triangles of the cell (a quad cut by its diagonal) takes the frame of the plane, the
        // projection of the cell's axis the normal is farthest from (the first of equal ones), not the
        // tangent of the triangle its first fragment lies on. The tangents of the two triangles of a quad
        // differ by the diagonal, and with them the squares the field's directions are held in: two
        // faces that are mirror images had tables that were not.
        bool one_plane = true;
        for (const int fi : p.fragments) {
            one_plane = one_plane &&
                        pieces_[static_cast<std::size_t>(shape_.fragments[static_cast<std::size_t>(fi)].piece)].plane ==
                            first_piece.plane;
        }
        if (one_plane && plane_pieces.at(first_piece.plane) > 1) {
            const Vec3 axes[3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
            int a = 0;
            for (int k = 1; k < 3; ++k) {
                if (std::abs(dot(axes[k], p.normal)) < std::abs(dot(axes[a], p.normal))) {
                    a = k;
                }
            }
            t1 = axes[a] - dot(axes[a], p.normal) * p.normal;
        }
        t1 = normalize(t1);
        p.frame = {t1, cross(p.normal, t1), p.normal};
    }

    // The centroid and the reach of every patch: its own size in each of its two axes (the
    // farther side of its fragments about the centroid along its frame's t1 and t2),
    // not a disc about its farthest vertex (a thin strip is no wider than it is).
    void ShapeBuilder::find_extents() {
        for (Patch& p : shape_.patches) {
            Vec3 c{};
            for (const int fi : p.fragments) {
                const Fragment& f = shape_.fragments[static_cast<std::size_t>(fi)];
                c = c + f.area * f.centroid;
            }
            p.centroid = (1.0 / p.area) * c;
            Vec2 half{0.0, 0.0};
            for (const int fi : p.fragments) {
                for (const Vec3& v : shape_.fragments[static_cast<std::size_t>(fi)].poly) {
                    half = {std::max(half.x, std::abs(dot(v - p.centroid, p.frame.t1))),
                            std::max(half.y, std::abs(dot(v - p.centroid, p.frame.t2)))};
                }
            }
            if (!(half.x > 0.0)) {
                half.x = half.y;
            }
            if (!(half.y > 0.0)) {
                half.y = half.x;
            }
            if (!(half.x > 0.0)) {
                half = {Real(0.5 * std::sqrt(p.area)), Real(0.5 * std::sqrt(p.area))};
            }
            p.half = half;
            p.radius = 2.0 * std::max(half.x, half.y);
            std::vector<Vec3> all;
            for (const int fi : p.fragments) {
                for (const Vec3& v : shape_.fragments[static_cast<std::size_t>(fi)].poly) {
                    all.push_back(v);
                }
            }
            p.hull = convex_hull(all, p.centroid, p.frame);
        }
    }

    // The support of the light rows: by the same edges, but only within one part of the faces'
    // entry pieces.
    void ShapeBuilder::find_row_support() {
        const std::vector<int> part = parts_of_patches();
        const auto same_part = [&](std::size_t a, std::size_t b) {
            return part[a] < 0 || part[b] < 0 || part[a] == part[b];
        };
        for (std::size_t q = 0; q < shape_.patches.size(); ++q) {
            Patch& p = shape_.patches[q];
            p.row_neighbours.assign(1, static_cast<int>(q));
            std::vector<int> reach;
            for (const int a : shape_.adjacent[q]) {
                if (!same_part(q, static_cast<std::size_t>(a))) {
                    continue;
                }
                reach.push_back(a);
                for (const int b : shape_.adjacent[static_cast<std::size_t>(a)]) {
                    if (same_part(q, static_cast<std::size_t>(b)) &&
                        same_part(static_cast<std::size_t>(a), static_cast<std::size_t>(b))) {
                        reach.push_back(b);
                    }
                }
            }
            std::sort(reach.begin(), reach.end());
            reach.erase(std::unique(reach.begin(), reach.end()), reach.end());
            for (const int r : reach) {
                if (r != static_cast<int>(q) && supports_meet(shape_.patches[static_cast<std::size_t>(r)], p)) {
                    p.row_neighbours.push_back(r);
                }
            }
        }
    }

}  // namespace bolt::detail
