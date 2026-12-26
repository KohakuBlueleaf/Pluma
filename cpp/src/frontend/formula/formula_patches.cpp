#include "formula_patches.hpp"

#include "bolt/core/squares.hpp"
#include "bolt/material/dielectric.hpp"
#include "patches/shape/shape.hpp"
#include "patches/shape/shape_cache.hpp"

namespace bolt::detail {

    PatchSet::PatchSet(const Scene& scene, const std::vector<Piece>& pieces, Vec3 world_origin,
                       const CellGeometry& geometry, const CellEntries& entries, const Medium* medium, bool by_weights)
        : pieces_(&pieces) {
        geometry_ = &geometry;
        K_ = geometry.K;
        const int K = K_;
        const bool with_boxes = medium != nullptr && medium->extinction > 0.0;
        // The geometry is shared by the cells that have the same (the geometry's part of the
        // patches is made once); what a material decides is this cell's own.
        shape_ = shape_cache().get(shape_key(scene, pieces, geometry, entries, with_boxes), [&] {
            return build_shape(scene, pieces, geometry, entries, with_boxes, shape_probes_);
        });
        patches_ = shape_->patches;
        if (medium != nullptr) {
            sigma_ = medium->extinction;
            medium_albedo_ = medium->albedo;
            medium_g_ = medium->g;
        }
        find_attributes(scene, pieces, world_origin);
        // A box: its collisions' measure and its response are the medium's.
        for (std::size_t q = static_cast<std::size_t>(shape_->first_box); q < patches_.size(); ++q) {
            Patch& box = patches_[q];
            box.uniform = medium->g == 0.0;
            box.area = 4.0 * PI * sigma_ * box.volume;
            box.rho = medium->albedo;
        }
        find_measures(by_weights);
        for (const Patch& p : patches_) {
            leaving_first_.push_back(leaving_count_);
            arriving_first_.push_back(arriving_count_);
            const int states = p.uniform ? 1 : (p.box ? 2 * K * K : K * K);
            leaving_count_ += states;
            arriving_count_ += states;
        }
    }

    bool PatchSet::uniform_surface(const Scene&, const Material& m, const Triangle& triangle) {
        return !m.mirror && !m.gltf && !(m.transmission > 0.0) && !m.opacity.partial() && !m.coat.present() &&
               !m.normal.present() && !triangle.smooth();
    }

    bool PatchSet::has_branch(const Material& m) {
        return m.mirror || is_smooth_dielectric(m) || m.coat.present() || m.opacity.partial();
    }

}  // namespace bolt::detail
