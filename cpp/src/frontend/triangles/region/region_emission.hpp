// The light that the medium of a triangle region emits, as lines (private to frontend/triangles;
// docs/implementation/unified_cell.md 5.2, "The medium's emission"): a collision emits `emitted` into every direction,
// so a volume V of extinction sigma has the power 4 pi sigma V emitted. A line starts INSIDE the cell, at a point
// uniform in the region outside its closed solids, along a direction uniform on the sphere, and meets the cell's own
// content on its way out as every line does.
#pragma once

#include <memory>
#include <vector>

#include "region_medium.hpp"
#include "region_solids.hpp"
#include "bolt/unified/geometry.hpp"
#include "bolt/unified/source.hpp"

namespace bolt {

    namespace detail {

        bool emits(const MediumLaw& law);

        // The region as pyramids: the mean of its vertices with each triangle of each face's fan.
        class RegionEmission {
        public:
            RegionEmission(const CellGeometry& geometry, const MediumLaw& law,
                           std::shared_ptr<const RegionSolids> solids);

            Colour power() const { return power_; }
            // One of `of` lines, which together carry the power.
            Line line(int of, Vec2 u, Vec2 v) const;

        private:
            struct Pyramid {
                Vec3 a, b, c;
            };
            // The point of the region at three numbers of [0, 1).
            Vec3 point(Vec2 u, Real h) const;

            Vec3 apex_{};
            std::vector<Pyramid> pyramids_;
            // The volume up to and with each pyramid.
            std::vector<Real> cumulative_;
            Colour power_{};
            std::shared_ptr<const RegionSolids> solids_;
        };

        // `surfaces` (the region's emitters, or no source) with the medium's emission beside them, the lines shared by
        // power. `toward` stays the surfaces' alone (Source::volume).
        Source with_medium(Source surfaces, const CellGeometry& geometry, const MediumLaw& law,
                           std::shared_ptr<const RegionSolids> solids);

    }  // namespace detail

}  // namespace bolt
