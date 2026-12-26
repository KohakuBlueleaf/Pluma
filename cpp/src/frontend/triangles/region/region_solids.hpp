// The closed solids that stand in a triangle region and displace its medium (private to frontend/triangles; docs/
// implementation/unified_cell.md 5.2, "A medium in the region"). They are the scene's own closed meshes, whole, in the
// cell's frame, so that a solid a face of the region cuts, or one that holds the whole region, is known as well as one
// inside it. A line is in a solid after a surface of it met from the front, until one met from behind; a solid met
// first from behind held the start.
#pragma once

#include <utility>
#include <vector>

#include "bolt/frontend/triangles/pieces/piece_tree.hpp"
#include "bolt/scene/types.hpp"
#include "bolt/unified/geometry.hpp"

namespace bolt {

    namespace detail {

        class RegionSolids {
        public:
            RegionSolids(const Scene& scene, const CellGeometry& geometry, Vec3 origin);

            bool any() const { return !solids_.empty(); }
            // Whether a solid here lets light through: what a line's way is counted without.
            bool on_the_way() const { return transmitting_ > 0; }
            // The parts of o + t d, 0 <= t < reach, in the solids that transmit, in order and disjoint.
            std::vector<std::pair<Real, Real>> along(Vec3 o, Vec3 d, Real reach) const;
            // The length of the part [t0, t1] of the line outside them.
            Real outside(Vec3 o, Vec3 d, Real t0, Real t1) const;
            // The distance at which a flight that goes `free` outside them ends; `reach` or more where it goes that
            // far.
            Real reached(Vec3 o, Vec3 d, Real free, Real reach) const;

            // Any solid, one that does not transmit too: whether it holds the point, and the volume of the region
            // that none holds.
            bool holds(Vec3 x) const;
            Real free_volume() const { return free_volume_; }

        private:
            struct Solid {
                std::vector<Piece> pieces;
                PieceTree tree;
                // A sphere that holds it.
                Vec3 centre{};
                Real radius = 0.0;
            };
            // The line's crossings of the solid before `reach`, and the first past it: the distance and whether the
            // line goes out there.
            static void crossings(const Solid& solid, Vec3 o, Vec3 d, Real reach,
                                  std::vector<std::pair<Real, bool>>* out);

            // Those that transmit first.
            std::vector<Solid> solids_;
            std::size_t transmitting_ = 0;
            Real free_volume_ = 0.0;
        };

    }  // namespace detail

}  // namespace bolt
