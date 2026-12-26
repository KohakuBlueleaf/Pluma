#include "shape_cache.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "bolt/core/numerics.hpp"
#include "shape.hpp"

namespace bolt::detail {

    FieldKey shape_key(const Scene& scene, const std::vector<Piece>& pieces, const CellGeometry& geometry,
                       const CellEntries& entries, bool with_boxes) {
        FieldKey key;
        const auto exact = [&](std::uint64_t w) { key.words.push_back(w); };
        const auto exact_int = [&](int i) { key.words.push_back(static_cast<std::uint64_t>(i)); };
        const auto number = [&](Real r, Real scale) {
            key.values.push_back(r);
            key.tolerances.push_back(numerics().field_key_same * scale);
        };
        const auto length3 = [&](Vec3 v, Real scale) {
            number(v.x, scale);
            number(v.y, scale);
            number(v.z, scale);
        };
        Real cell_scale = 0.0;
        for (const FaceGeometry& f : geometry.faces) {
            cell_scale = std::max({cell_scale, length(f.eu), length(f.ev)});
        }
        cell_scale = std::max(cell_scale, numerics().region_scale_floor);
        exact(0x666f726d5f736870ULL);
        exact_int(geometry.K);
        exact_int(with_boxes ? 1 : 0);
        exact_int(static_cast<int>(geometry.faces.size()));
        std::vector<Real> face_scale;
        for (const FaceGeometry& f : geometry.faces) {
            Vec2 lo, hi;
            bounds(f.polygon, lo, hi);
            const Real extent = std::max(
                {std::abs(lo.x), std::abs(lo.y), std::abs(hi.x), std::abs(hi.y), numerics().region_scale_floor});
            face_scale.push_back(extent);
            exact_int(f.hand);
            exact_int(f.grid.nu);
            exact_int(f.grid.nv);
            length3(f.origin, cell_scale);
            length3(f.eu, cell_scale);
            length3(f.ev, cell_scale);
            exact_int(static_cast<int>(f.polygon.size()));
            for (const Vec2& v : f.polygon) {
                number(v.x, extent);
                number(v.y, extent);
            }
        }
        exact_int(static_cast<int>(entries.pieces.size()));
        for (std::size_t e = 0; e < entries.pieces.size(); ++e) {
            const EntryPiece& pc = entries.pieces[e];
            exact_int(pc.face);
            exact_int(pc.iu);
            exact_int(pc.iv);
            exact_int(static_cast<int>(pc.polygons.size()));
            for (const Polygon& poly : pc.polygons) {
                exact_int(static_cast<int>(poly.size()));
                for (const Vec2& v : poly) {
                    number(v.x, face_scale[static_cast<std::size_t>(pc.face)]);
                    number(v.y, face_scale[static_cast<std::size_t>(pc.face)]);
                }
            }
            const std::size_t count = e < entries.neighbours.size() ? entries.neighbours[e].size() : 0;
            exact_int(static_cast<int>(count));
            for (std::size_t k = 0; k < count; ++k) {
                exact_int(entries.neighbours[e][k].piece);
            }
        }
        const std::map<int, char> opaque = opaque_meshes(scene, pieces);
        std::map<int, int> material_rank, mesh_label, plane_label;
        for (const Piece& pc : pieces) {
            material_rank.emplace(pc.material, 0);
        }
        int rank = 0;
        for (auto& [material, place] : material_rank) {
            place = rank++;
        }
        exact_int(static_cast<int>(pieces.size()));
        for (const Piece& pc : pieces) {
            exact_int(pc.face);
            exact_int(pc.two_sided ? 1 : 0);
            exact_int(material_rank.at(pc.material));
            exact_int(plane_label.emplace(pc.plane, static_cast<int>(plane_label.size())).first->second);
            exact_int(pc.mesh < 0 ? -1
                                  : mesh_label.emplace(pc.mesh, static_cast<int>(mesh_label.size())).first->second);
            exact_int(pc.mesh >= 0 && opaque.at(pc.mesh) != 0 ? 1 : 0);
            for (const Vec3& p : pc.p) {
                length3(p, cell_scale);
            }
            length3(pc.frame.m, 1.0);
            length3(pc.frame.t1, 1.0);
            length3(pc.frame.t2, 1.0);
            if (pc.face >= 0) {
                for (const Vec2& s : pc.st) {
                    number(s.x, face_scale[static_cast<std::size_t>(pc.face)]);
                    number(s.y, face_scale[static_cast<std::size_t>(pc.face)]);
                }
            }
        }
        return key;
    }

    ShapeCache& shape_cache() {
        static ShapeCache cache;
        return cache;
    }

}  // namespace bolt::detail
