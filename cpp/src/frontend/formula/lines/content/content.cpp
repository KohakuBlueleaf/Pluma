#include "content.hpp"

namespace bolt::detail::tables {

    namespace {

        std::vector<std::array<Vec3, 3>> triangles_of(const std::vector<Piece>& pieces) {
            std::vector<std::array<Vec3, 3>> triangles;
            for (const Piece& piece : pieces) {
                triangles.push_back(piece.p);
            }
            return triangles;
        }

        std::vector<int> planes_of(const std::vector<Piece>& pieces) {
            std::vector<int> planes;
            for (const Piece& piece : pieces) {
                planes.push_back(piece.plane);
            }
            return planes;
        }

        std::vector<int> outside_faces(const std::vector<Piece>& pieces) {
            std::vector<int> members;
            for (std::size_t j = 0; j < pieces.size(); ++j) {
                if (pieces[j].face < 0) {
                    members.push_back(static_cast<int>(j));
                }
            }
            return members;
        }

    }  // namespace

    Content::Content(const TabledCell& cell)
        : face_partial(cell.geometry.faces.size(), 0), triangles(triangles_of(cell.pieces)),
          plane(planes_of(cell.pieces)), members(outside_faces(cell.pieces)), tree(triangles, plane, members) {
        for (std::size_t j = 0; j < cell.pieces.size(); ++j) {
            const Material& m = cell.scene.materials[static_cast<std::size_t>(cell.pieces[j].material)];
            partial.push_back(m.opacity.partial() ? 1 : 0);
            if (cell.pieces[j].mesh >= 0) {
                char& o = opaque.emplace(cell.pieces[j].mesh, char(1)).first->second;
                if (m.transmission > 0.0) {
                    o = 0;
                }
            }
        }
        for (std::size_t j = 0; j < cell.pieces.size(); ++j) {
            if (cell.pieces[j].face >= 0 && partial[j]) {
                face_partial[static_cast<std::size_t>(cell.pieces[j].face)] = 1;
            }
        }
    }

}  // namespace bolt::detail::tables
