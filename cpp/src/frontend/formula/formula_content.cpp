#include "bolt/frontend/formula/formula_content.hpp"

#include <stdexcept>

#include "formula_patches.hpp"

namespace bolt {

    namespace {

        void add_pieces(const detail::PatchShape& shape, FormulaContent* out) {
            for (const detail::Plane3& plane : shape.planes) {
                out->plane_normal.push_back(plane.n);
                out->plane_offset.push_back(plane.d);
            }
            for (std::size_t p = 0; p < shape.crossing.size(); ++p) {
                out->crossing.insert(out->crossing.end(), shape.crossing[p].begin(), shape.crossing[p].end());
                out->crossing_first.push_back(static_cast<int>(out->crossing.size()));
                out->piece_fragments.insert(out->piece_fragments.end(), shape.piece_fragments[p].begin(),
                                            shape.piece_fragments[p].end());
                out->fragments_first.push_back(static_cast<int>(out->piece_fragments.size()));
            }
        }

        void add_fragments(const detail::PatchShape& shape, FormulaContent* out) {
            for (std::size_t f = 0; f < shape.fragments.size(); ++f) {
                const detail::Fragment& fragment = shape.fragments[f];
                out->fragment_piece.push_back(fragment.piece);
                out->fragment_front.push_back(fragment.patch[0]);
                out->fragment_back.push_back(fragment.patch[1]);
                out->fragment_centroid.push_back(fragment.centroid);
                out->fragment_normal.push_back(fragment.normal);
                if (f < shape.signs.size()) {
                    out->signs.insert(out->signs.end(), shape.signs[f].begin(), shape.signs[f].end());
                }
                out->signs_first.push_back(static_cast<int>(out->signs.size()));
                out->corners.insert(out->corners.end(), fragment.poly.begin(), fragment.poly.end());
                out->corner_first.push_back(static_cast<int>(out->corners.size()));
                out->in_face.insert(out->in_face.end(), fragment.st.begin(), fragment.st.end());
                out->in_face_first.push_back(static_cast<int>(out->in_face.size()));
            }
        }

        void add_patches(const detail::PatchSet& set, FormulaContent* out) {
            for (int p = 0; p < set.count(); ++p) {
                const detail::Patch& patch = set.patch(p);
                out->patches.push_back({patch.side, patch.material, patch.face, set.leaving_first(p),
                                        set.arriving_first(p), patch.uniform, patch.area, patch.frame, patch.centroid,
                                        patch.rho});
                out->support.insert(out->support.end(), patch.row_neighbours.begin(), patch.row_neighbours.end());
                out->support_first.push_back(static_cast<int>(out->support.size()));
                out->parts.insert(out->parts.end(), patch.fragments.begin(), patch.fragments.end());
                out->parts_first.push_back(static_cast<int>(out->parts.size()));
            }
        }

    }  // namespace

    FormulaContent formula_content(const Scene& scene, int region, const std::vector<Piece>& pieces, Vec3 origin,
                                   const CellGeometry& geometry, const CellEntries& entries) {
        for (const Medium& medium : scene.media) {
            if (medium.region == region) {
                throw std::invalid_argument("formula_content: the region is filled by a medium");
            }
        }
        // The pieces as the cell has them (formula_cell): in its frame, a surface that light goes through met from both
        // sides.
        std::vector<Piece> own = pieces;
        for (Piece& piece : own) {
            for (Vec3& p : piece.p) {
                p = p - origin;
            }
            const Material& m = scene.materials[static_cast<std::size_t>(piece.material)];
            piece.two_sided = piece.two_sided || (m.gltf && m.transmission > 0.0) || m.opacity.partial();
        }
        const detail::PatchSet set(scene, own, origin, geometry, entries);
        FormulaContent out;
        add_pieces(set.shape(), &out);
        add_fragments(set.shape(), &out);
        add_patches(set, &out);
        return out;
    }

}  // namespace bolt
