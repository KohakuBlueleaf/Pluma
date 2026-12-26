// Where a formula cell's surfaces and its free space are taken up by closed solids (private to frontend/formula).
#pragma once

#include <array>
#include <optional>
#include <vector>

#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/scene/types.hpp"
#include "formula_geometry.hpp"

namespace bolt {

    namespace detail {

        // The closed meshes among the pieces of a cell.
        class Matter {
        public:
            Matter(const Scene& scene, const std::vector<Piece>& pieces);

            // Whether a solid, opaque or transmitting, holds the point: the first surface that a ray from it meets, in
            // any of six fixed directions, is met from behind (the inside of a closed mesh), and in none from the
            // front.
            bool holds(Vec3 x) const;
            // Whether a solid stands on the surface at x, a point of the plane `plane` whose open side is `out`:
            // whether one holds the point `gap` above it. It does where one of three rays away from the surface leaves
            // more solids than it enters: the shells of one mesh may run into each other, and a face of the cell may
            // cut a solid open.
            bool covers(Vec3 x, Vec3 out, int plane, Real gap) const;
            // Whether the surface of a solid may pass through the box, but for the shell that the piece `of` is a part
            // of. Where none does, all points of that piece's surface in the box are covered alike.
            bool ends_within(Vec3 lo, Vec3 hi, int of) const;
            // The rays asked.
            long probes() const { return probes_; }

        private:
            const TriangleTree& tree() const;
            // Whether a line along d enters a solid by the piece.
            bool enters(Vec3 d, int piece) const;

            // A shell of a mesh, the pieces that hang together by the corners of their triangles, with the box that
            // holds every point inside it.
            struct Shell {
                Vec3 lo, hi;
                std::vector<int> pieces;
            };
            const std::vector<Piece>& pieces_;
            std::vector<std::array<Vec3, 3>> triangles_;
            std::vector<int> plane_, members_;
            std::vector<Shell> shells_;
            std::vector<int> shell_of_;                 // by piece; -1: of no solid
            mutable std::optional<TriangleTree> tree_;  // made by the first ray
            mutable long probes_ = 0;
        };

    }  // namespace detail

}  // namespace bolt
