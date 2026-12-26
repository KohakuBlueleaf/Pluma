#include "shape.hpp"

#include <algorithm>
#include <cmath>

#include "shape_builder.hpp"
#include "../support.hpp"
#include "bolt/core/numerics.hpp"

namespace bolt::detail {

    ShapeBuilder::ShapeBuilder(const Scene& scene, const std::vector<Piece>& pieces, const CellGeometry& geometry,
                               const CellEntries& entries, PatchShape* shape)
        : scene_(scene), pieces_(pieces), geometry_(geometry), entries_(entries), shape_(*shape),
          crease_cosine_(std::sqrt(1.0 - 1.0 / (static_cast<Real>(geometry.K) * geometry.K))),
          entry_parts_(entries.pieces.size()), surfaces_(0) {
        shape_.K = geometry_.K;
        Real scale = 0.0;
        for (const FaceGeometry& f : geometry_.faces) {
            scale = std::max({scale, length(f.eu), length(f.ev)});
        }
        tol_ = numerics().plane_group_distance * scale;
        for (std::size_t e = 0; e < entries_.neighbours.size(); ++e) {
            for (const EntryNeighbour& nb : entries_.neighbours[e]) {
                entry_parts_.join(static_cast<int>(e), nb.piece);
            }
        }
    }

    std::shared_ptr<const PatchShape> build_shape(const Scene& scene, const std::vector<Piece>& pieces,
                                                  const CellGeometry& geometry, const CellEntries& entries,
                                                  bool with_boxes, long& probes) {
        auto shape = std::make_shared<PatchShape>();
        ShapeBuilder builder(scene, pieces, geometry, entries, shape.get());
        builder.find_planes();
        builder.cut_free_pieces();
        builder.cut_pieces_in_faces();
        builder.join_patches();
        builder.join_surfaces();
        builder.merge_slivers();
        builder.find_frames();
        builder.find_extents();
        build_support_of(shape->patches, shape->adjacent, nullptr, nullptr);
        builder.find_row_support();
        shape->first_box = static_cast<int>(shape->patches.size());
        if (with_boxes) {
            builder.find_boxes(probes);
        }
        shape->planes.shrink_to_fit();
        return shape;
    }

    std::map<int, char> opaque_meshes(const Scene& scene, const std::vector<Piece>& pieces) {
        std::map<int, char> opaque;
        for (const Piece& pc : pieces) {
            if (pc.mesh >= 0) {
                char& o = opaque.emplace(pc.mesh, char(1)).first->second;
                if (scene.materials[static_cast<std::size_t>(pc.material)].transmission > 0.0) {
                    o = 0;
                }
            }
        }
        return opaque;
    }

}  // namespace bolt::detail
