#include "region_solids.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>

#include "bolt/frontend/triangles/pieces/primitive.hpp"
#include "bolt/geometry/slice.hpp"

namespace bolt {

    namespace detail {

        namespace {

            // The direction in which a point asks what holds it: along no axis and no plane a scene is likely to have.
            Vec3 probe() {
                return normalize(Vec3{Real(0.5423), Real(0.3259), Real(0.7741)});
            }

            using Tetra = std::array<Vec3, 4>;

            Real volume(const Tetra& t) {
                return std::abs(dot(t[1] - t[0], cross(t[2] - t[0], t[3] - t[0]))) / 6.0;
            }

            // The volume of the part of the tetrahedron inside the faces from `face` on.
            Real volume_inside(Tetra t, const CellGeometry& geometry, std::size_t face) {
                for (; face < geometry.faces.size(); ++face) {
                    const FaceGeometry& f = geometry.faces[face];
                    const Vec3 m = f.normal();
                    std::array<Real, 4> height;
                    // The corners inside first.
                    std::array<int, 4> order{0, 1, 2, 3};
                    for (std::size_t k = 0; k < 4; ++k) {
                        height[k] = dot(t[k] - f.origin, m);
                    }
                    std::sort(order.begin(), order.end(), [&](int a, int b) {
                        return height[static_cast<std::size_t>(a)] < height[static_cast<std::size_t>(b)];
                    });
                    const auto corner = [&](int k) {
                        return t[static_cast<std::size_t>(order[static_cast<std::size_t>(k)])];
                    };
                    const auto above = [&](int k) {
                        return height[static_cast<std::size_t>(order[static_cast<std::size_t>(k)])];
                    };
                    int inside = 0;
                    for (int k = 0; k < 4; ++k) {
                        inside += above(k) <= 0.0 ? 1 : 0;
                    }
                    if (inside == 4) {
                        continue;
                    }
                    // Where the edge from the corner a inside to the corner b outside meets the face.
                    const auto cut = [&](int a, int b) {
                        return corner(a) + (above(a) / (above(a) - above(b))) * (corner(b) - corner(a));
                    };
                    switch (inside) {
                        case 0:
                            return 0.0;
                        case 1:
                            t = {corner(0), cut(0, 1), cut(0, 2), cut(0, 3)};
                            continue;
                        case 2: {
                            const Vec3 a = corner(0), b = corner(1), ac = cut(0, 2), ad = cut(0, 3), bc = cut(1, 2),
                                       bd = cut(1, 3);
                            // The wedge with the triangles (a, ac, ad) and (b, bc, bd) at its ends.
                            return volume_inside({a, ac, ad, bd}, geometry, face + 1) +
                                   volume_inside({a, ac, bc, bd}, geometry, face + 1) +
                                   volume_inside({a, b, bc, bd}, geometry, face + 1);
                        }
                        default: {
                            const Vec3 a = corner(0), b = corner(1), c = corner(2), ad = cut(0, 3), bd = cut(1, 3),
                                       cd = cut(2, 3);
                            return volume_inside({a, b, c, ad}, geometry, face + 1) +
                                   volume_inside({b, c, ad, bd}, geometry, face + 1) +
                                   volume_inside({c, ad, bd, cd}, geometry, face + 1);
                        }
                    }
                }
                return volume(t);
            }

            // The volume of the closed mesh inside the region: of the tetrahedra from one point to its triangles, each
            // with the sign of the side the point sees.
            Real volume_inside(const std::vector<Piece>& mesh, const CellGeometry& geometry) {
                const Vec3 apex = mesh.front().p[0];
                Real sum = 0.0;
                for (const Piece& pc : mesh) {
                    const Real side = dot(pc.frame.m, pc.p[0] - apex);
                    if (side != 0.0) {
                        sum +=
                            (side > 0.0 ? 1.0 : -1.0) * volume_inside({apex, pc.p[0], pc.p[1], pc.p[2]}, geometry, 0);
                    }
                }
                return sum;
            }

            Real volume(const CellGeometry& geometry) {
                const Vec3 apex = geometry.faces.front().point(geometry.faces.front().polygon.front());
                Real sum = 0.0;
                for (const FaceGeometry& f : geometry.faces) {
                    sum += dot(f.origin - apex, f.normal()) * area(f.polygon) * f.scale() / 3.0;
                }
                return sum;
            }

        }  // namespace

        RegionSolids::RegionSolids(const Scene& scene, const CellGeometry& geometry, Vec3 origin) {
            const MeshIndex meshes = mesh_index(scene.triangles);
            std::vector<Solid> opaque;
            for (std::size_t k = 0; k < meshes.triangles.size(); ++k) {
                // A mesh wholly beyond a face of the region is not in it.
                const bool beyond =
                    std::any_of(geometry.faces.begin(), geometry.faces.end(), [&](const FaceGeometry& f) {
                        return std::all_of(meshes.triangles[k].begin(), meshes.triangles[k].end(),
                                           [&](const Triangle& t) {
                                               return std::all_of(t.p.begin(), t.p.end(), [&](Vec3 p) {
                                                   return dot(p - origin - f.origin, f.normal()) >= 0.0;
                                               });
                                           });
                    });
                if (beyond) {
                    continue;
                }
                std::vector<Piece> pieces;
                std::vector<int> members;
                bool transmits = false;
                for (const Triangle& t : meshes.triangles[k]) {
                    Piece pc;
                    pc.p = {t.p[0] - origin, t.p[1] - origin, t.p[2] - origin};
                    pc.frame = triangle_frame(pc.p);
                    // No plane is left out of a search here (PieceTree skips -1).
                    pc.plane = 0;
                    members.push_back(static_cast<int>(pieces.size()));
                    pieces.push_back(pc);
                    transmits = transmits || scene.materials[static_cast<std::size_t>(t.material)].transmission > 0.0;
                }
                PieceTree tree(pieces, std::move(members));
                const Vec3 centre = 0.5 * (meshes.lo[k] + meshes.hi[k]) - origin;
                (transmits ? solids_ : opaque)
                    .push_back({std::move(pieces), std::move(tree), centre, length(meshes.hi[k] - meshes.lo[k])});
            }
            transmitting_ = solids_.size();
            std::move(opaque.begin(), opaque.end(), std::back_inserter(solids_));
            free_volume_ = volume(geometry);
            for (std::size_t k = 0; k < solids_.size(); ++k) {
                // A solid inside another takes nothing more.
                const Vec3 corner = solids_[k].pieces.front().p[0];
                bool within = false;
                for (std::size_t j = 0; j < solids_.size() && !within; ++j) {
                    std::vector<std::pair<Real, bool>> met;
                    crossings(solids_[j], corner, probe(), std::numeric_limits<Real>::infinity(), &met);
                    within = j != k && !met.empty() && met.front().second;
                }
                free_volume_ -= within ? Real(0.0) : volume_inside(solids_[k].pieces, geometry);
            }
        }

        void RegionSolids::crossings(const Solid& solid, Vec3 o, Vec3 d, Real reach,
                                     std::vector<std::pair<Real, bool>>* out) {
            out->clear();
            Real past = 0.0;
            for (;;) {
                // A bound past the whole solid: a tree culls nothing below an infinite one.
                Real t = 2.0 * (length(o - solid.centre) + solid.radius);
                const int hit = solid.tree.nearest(solid.pieces, o, d, -1, -1, &t, past);
                if (hit < 0) {
                    return;
                }
                out->push_back({t, dot(d, solid.pieces[static_cast<std::size_t>(hit)].frame.m) > 0.0});
                // One crossing past the reach says which side the reach is on.
                if (!(t < reach)) {
                    return;
                }
                past = t;
            }
        }

        std::vector<std::pair<Real, Real>> RegionSolids::along(Vec3 o, Vec3 d, Real reach) const {
            std::vector<std::pair<Real, Real>> all, out;
            std::vector<std::pair<Real, bool>> met;
            for (std::size_t k = 0; k < transmitting_; ++k) {
                crossings(solids_[k], o, d, reach, &met);
                bool in = !met.empty() && met.front().second;
                Real entered = 0.0;
                for (const auto& [t, leaves] : met) {
                    if (in && leaves) {
                        all.push_back({entered, std::min(t, reach)});
                    } else if (!in && !leaves) {
                        entered = t;
                    }
                    in = !leaves;
                }
                if (in && entered < reach) {
                    all.push_back({entered, reach});
                }
            }
            std::sort(all.begin(), all.end());
            for (const auto& part : all) {
                if (!out.empty() && part.first <= out.back().second) {
                    out.back().second = std::max(out.back().second, part.second);
                } else {
                    out.push_back(part);
                }
            }
            return out;
        }

        Real RegionSolids::outside(Vec3 o, Vec3 d, Real t0, Real t1) const {
            Real length = t1 - t0;
            for (const auto& [from, to] : along(o, d, t1)) {
                length -= std::max<Real>(0.0, to - std::max(from, t0));
            }
            return std::max<Real>(0.0, length);
        }

        Real RegionSolids::reached(Vec3 o, Vec3 d, Real free, Real reach) const {
            Real t = free;
            for (const auto& [from, to] : along(o, d, reach)) {
                if (t < from) {
                    break;
                }
                t += to - from;
            }
            return t;
        }

        bool RegionSolids::holds(Vec3 x) const {
            std::vector<std::pair<Real, bool>> met;
            return std::any_of(solids_.begin(), solids_.end(), [&](const Solid& s) {
                crossings(s, x, probe(), 0.0, &met);
                return !met.empty() && met.front().second;
            });
        }

    }  // namespace detail

}  // namespace bolt
