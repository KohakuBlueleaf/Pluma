#include "bolt/unified/lent_triangles.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/core/numerics.hpp"
#include "bolt/unified/shared_edges.hpp"

namespace bolt {

    namespace {

        LentMesh mesh_of(const std::vector<LentTriangle>& triangles, const CellGeometry& region, Vec3 origin) {
            LentMesh out;
            out.neighbour.assign(triangles.size(), {-1, -1, -1});
            out.place.reserve(triangles.size());
            std::vector<DirectedEdge> edges;
            edges.reserve(3 * triangles.size());
            // How far from a face's plane an edge can lie that is in the face: what the ownership of surfaces and the
            // neighbourhood of two regions allow for, by the size of the coordinates in the world.
            Vec3 lo{}, hi{};
            bool first = true;
            for (const FaceGeometry& face : region.faces) {
                for (const Vec2 st : face.polygon) {
                    const Vec3 p = face.point(st);
                    lo = first ? p : Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                    hi = first ? p : Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                    first = false;
                }
            }
            const Real reach =
                (numerics().owner_face_plane + numerics().face_across_distance) * (length(hi - lo) + length(origin));
            std::vector<std::pair<Vec3, Real>> planes;
            for (const FaceGeometry& face : region.faces) {
                planes.push_back({face.normal(), dot(face.normal(), face.origin)});
            }
            for (std::size_t t = 0; t < triangles.size(); ++t) {
                const std::array<Vec3, 3>& p = triangles[t].p;
                out.place[triangles[t].key] = static_cast<int>(t);
                for (int k = 0; k < 3; ++k) {
                    add_edge(&edges, p[static_cast<std::size_t>(k)], p[static_cast<std::size_t>((k + 1) % 3)], 0,
                             static_cast<int>(t), k);
                }
                for (const auto& [normal, offset] : planes) {
                    bool near[3];
                    for (int k = 0; k < 3; ++k) {
                        near[k] = std::abs(dot(normal, p[static_cast<std::size_t>(k)]) - offset) <= reach;
                    }
                    for (int k = 0; k < 3; ++k) {
                        if (near[k] && near[(k + 1) % 3]) {
                            out.rim.push_back({static_cast<int>(t), k});
                        }
                    }
                }
            }
            // An edge in two faces, where they meet, is named once.
            const auto before = [](const LentMesh::Edge& a, const LentMesh::Edge& b) {
                return a.triangle != b.triangle ? a.triangle < b.triangle : a.edge < b.edge;
            };
            std::sort(out.rim.begin(), out.rim.end(), before);
            out.rim.erase(std::unique(out.rim.begin(), out.rim.end(),
                                      [&](const LentMesh::Edge& a, const LentMesh::Edge& b) {
                                          return !before(a, b) && !before(b, a);
                                      }),
                          out.rim.end());
            out.edges = static_cast<long>(edges.size());
            by_place(&edges, [&](const DirectedEdge* a, const DirectedEdge* end) {
                if (!joined(a, end)) {
                    for (; a != end; ++a) {
                        out.loose.push_back({a->triangle, a->edge});
                    }
                } else {
                    out.neighbour[static_cast<std::size_t>(a[0].triangle)][static_cast<std::size_t>(a[0].edge)] =
                        a[1].triangle;
                    out.neighbour[static_cast<std::size_t>(a[1].triangle)][static_cast<std::size_t>(a[1].edge)] =
                        a[0].triangle;
                    out.shared += 2;
                }
            });
            return out;
        }

    }  // namespace

    void LentTriangles::push_back(const LentTriangle& triangle) {
        held_->triangles.push_back(triangle);
    }

    const LentMesh& LentTriangles::mesh(const CellGeometry& region, bool* made) const {
        std::call_once(held_->once, [&] {
            held_->mesh = mesh_of(held_->triangles, region, held_->origin);
            if (made != nullptr) {
                *made = true;
            }
        });
        return held_->mesh;
    }

    const BoxTree& LentTriangles::boxes() const {
        std::call_once(held_->boxed, [&] {
            std::vector<Box3> boxes;
            boxes.reserve(held_->triangles.size());
            for (const LentTriangle& t : held_->triangles) {
                boxes.push_back(empty_box());
                for (const Vec3 p : t.p) {
                    widen(&boxes.back(), p);
                }
            }
            held_->boxes = BoxTree(std::move(boxes));
        });
        return held_->boxes;
    }

}  // namespace bolt
