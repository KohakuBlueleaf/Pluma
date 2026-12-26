// Which polygons lie beside each other (private to frontend/formula): the pairs whose boxes come within reach, found by
// a sweep along x inside the cells of a grid over y and z.
#pragma once

#include <cstddef>
#include <vector>

#include "formula_geometry.hpp"

namespace bolt {

    namespace detail {

        class FragmentSweep {
        public:
            // `share`: two polygons reach as far as this share of the longest edge of either. The polygons are asked
            // for here only.
            FragmentSweep(const std::vector<const Poly3*>& polygons, Real share);

            // The polygons stand in the order of their boxes' least x; member(a) is the number of the a-th.
            std::size_t count() const { return boxes_.size(); }
            std::size_t member(std::size_t a) const { return boxes_[a].member; }

            // A polygon beside another, by its place in that order, and the reach of the two.
            struct Beside {
                std::size_t place = 0;
                Real reach = 0;
            };
            // Those after the a-th whose boxes come within reach of its own (along x: within the largest reach of all),
            // ascending.
            void beside(std::size_t a, std::vector<Beside>* out) const;

        private:
            struct Box {
                Vec3 lo, hi;
                Real extent = 0;
                std::size_t member = 0;
                // The grid's cells that the box, wider by the largest reach, lies in.
                int y0 = 0, y1 = 0, z0 = 0, z1 = 0;
            };
            void divide(int ny, int nz, Vec3 lo, Vec3 size);

            std::vector<Box> boxes_;
            Real share_ = 0, reach_most_ = 0;
            int ny_ = 1, nz_ = 1;
            // By cell of the grid, places ascending: those of cell c are [start_[c], start_[c + 1]).
            std::vector<std::size_t> start_, places_;
        };

    }  // namespace detail

}  // namespace bolt
