#include "shape_builder.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

#include "bolt/core/numerics.hpp"
#include "shape_keys.hpp"

namespace bolt::detail {

    void ShapeBuilder::find_planes() {
        const auto add_plane = [&](Vec3 n, Vec3 through) {
            n = normalize(n);
            const Real d = dot(n, through);
            for (const Plane3& q : shape_.planes) {
                const Real c = dot(n, q.n);
                if (std::abs(c) >= 1.0 - numerics().plane_group_normal &&
                    std::abs(d - (c > 0.0 ? q.d : -q.d)) <= tol_) {
                    return;
                }
            }
            shape_.planes.push_back({n, d});
        };
        for (const FaceGeometry& f : geometry_.faces) {
            Vec2 lo, hi;
            bounds(f.polygon, lo, hi);
            const Vec3 n = f.normal();
            for (int j = 1; j < f.grid.nu; ++j) {
                const Real s = lo.x + (hi.x - lo.x) * static_cast<Real>(j) / f.grid.nu;
                add_plane(cross(f.ev, n), f.point({s, lo.y}));
            }
            for (int j = 1; j < f.grid.nv; ++j) {
                const Real t = lo.y + (hi.y - lo.y) * static_cast<Real>(j) / f.grid.nv;
                add_plane(cross(f.eu, n), f.point({lo.x, t}));
            }
        }
    }

    // The fragments. A surface in no face: clipped by the lattice planes that cross it.
    // A part of a clip whose area is a sliver of the triangle's (owned_sliver: below
    // the rounding of the area it is part of) is no fragment of its own: the polygon
    // stays whole, with its larger part, so that no state of a vanishing measure is
    // made where a plane passes through a corner.
    void ShapeBuilder::cut_free_pieces() {
        shape_.crossing.assign(pieces_.size(), {});
        shape_.piece_fragments.assign(pieces_.size(), {});
        for (std::size_t j = 0; j < pieces_.size(); ++j) {
            if (pieces_[j].face < 0) {
                cut_free_piece(j);
            }
        }
    }

    void ShapeBuilder::cut_free_piece(std::size_t j) {
        const Piece& pc = pieces_[j];
        std::vector<int>& cross_list = shape_.crossing[j];
        for (std::size_t k = 0; k < shape_.planes.size(); ++k) {
            Real lo = shape_.planes[k].value(pc.p[0]), hi = lo;
            for (int c = 1; c < 3; ++c) {
                const Real v = shape_.planes[k].value(pc.p[static_cast<std::size_t>(c)]);
                lo = std::min(lo, v);
                hi = std::max(hi, v);
            }
            if (lo < -tol_ && hi > tol_) {
                cross_list.push_back(static_cast<int>(k));
            }
        }
        const Poly3 whole{pc.p[0], pc.p[1], pc.p[2]};
        const Real sliver = numerics().owned_sliver * poly_area(whole);
        std::vector<std::pair<Poly3, std::vector<char>>> parts;
        parts.push_back({whole, {}});
        for (const int k : cross_list) {
            std::vector<std::pair<Poly3, std::vector<char>>> next;
            for (const auto& [poly, signs] : parts) {
                Poly3 half[2] = {clip_poly(poly, shape_.planes[static_cast<std::size_t>(k)], true),
                                 clip_poly(poly, shape_.planes[static_cast<std::size_t>(k)], false)};
                const Real part[2] = {half[0].empty() ? Real(0.0) : poly_area(half[0]),
                                      half[1].empty() ? Real(0.0) : poly_area(half[1])};
                if (part[0] <= sliver || part[1] <= sliver) {
                    std::vector<char> s = signs;
                    s.push_back(part[0] >= part[1] ? 1 : -1);
                    next.push_back({poly, std::move(s)});
                    continue;
                }
                for (int h = 0; h < 2; ++h) {
                    std::vector<char> s = signs;
                    s.push_back(h == 0 ? 1 : -1);
                    next.push_back({std::move(half[h]), std::move(s)});
                }
            }
            parts = std::move(next);
        }
        for (auto& [poly, signs] : parts) {
            Fragment f;
            f.piece = static_cast<int>(j);
            f.poly = std::move(poly);
            f.area = poly_area(f.poly);
            if (!(f.area > 0.0)) {
                continue;
            }
            f.centroid = poly_centroid(f.poly);
            f.normal = pc.frame.m;
            const int index = static_cast<int>(shape_.fragments.size());
            shape_.by_signs[key_of(static_cast<int>(j), signs)] = index;
            shape_.piece_fragments[j].push_back(index);
            shape_.signs.push_back(signs);
            std::vector<char> box;
            for (const Plane3& pl : shape_.planes) {
                box.push_back(pl.value(f.centroid) >= -tol_ ? 1 : -1);
            }
            box_signs_.push_back(std::move(box));
            shape_.fragments.push_back(std::move(f));
        }
    }

    void ShapeBuilder::cut_pieces_in_faces() {
        std::vector<std::vector<int>> entry_pieces(geometry_.faces.size());
        for (std::size_t e = 0; e < entries_.pieces.size(); ++e) {
            entry_pieces[static_cast<std::size_t>(entries_.pieces[e].face)].push_back(static_cast<int>(e));
        }
        for (std::size_t j = 0; j < pieces_.size(); ++j) {
            const Piece& pc = pieces_[j];
            if (pc.face < 0) {
                continue;
            }
            const FaceGeometry& face = geometry_.faces[static_cast<std::size_t>(pc.face)];
            const Polygon tri = counter_clockwise({pc.st[0], pc.st[1], pc.st[2]});
            const Real sliver = numerics().owned_sliver * area(tri);
            for (const int e : entry_pieces[static_cast<std::size_t>(pc.face)]) {
                for (const Polygon& cell : entries_.pieces[static_cast<std::size_t>(e)].polygons) {
                    const Polygon part = intersect_convex(tri, cell);
                    const Real a2 = part.size() >= 3 ? area(part) : 0.0;
                    if (!(a2 > sliver)) {
                        // No part, or a sliver of the triangle's area (rounding of the clip
                        // at an entry piece's border): no fragment, so no state of a measure
                        // no line can reach.
                        shape_.dropped_slivers += a2 > 0.0 ? 1 : 0;
                        continue;
                    }
                    Fragment f;
                    f.piece = static_cast<int>(j);
                    f.entry_piece = e;
                    f.st = part;
                    for (const Vec2& s : part) {
                        f.poly.push_back(face.point(s));
                    }
                    f.area = a2 * face.scale();
                    f.centroid = poly_centroid(f.poly);
                    f.normal = pc.frame.m;
                    shape_.by_entry[entry_key(static_cast<int>(j), e)].push_back(
                        static_cast<int>(shape_.fragments.size()));
                    // (a surface lying in a face: its fragments, over all entry pieces, by piece)
                    shape_.piece_fragments[j].push_back(static_cast<int>(shape_.fragments.size()));
                    shape_.by_piece[e].push_back(static_cast<int>(shape_.fragments.size()));
                    shape_.signs.push_back({});
                    box_signs_.push_back({});
                    shape_.fragments.push_back(std::move(f));
                }
            }
        }
    }

}  // namespace bolt::detail
