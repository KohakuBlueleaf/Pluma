// An index over planes by their normal and their offset. It only culls and never decides: what it gives
// holds every plane that lies near the one asked for, in increasing order.
#pragma once

#include <array>
#include <map>
#include <utility>
#include <vector>

#include "bolt/core/vec.hpp"

namespace bolt {

    // A plane by its unit normal and a point of it.
    struct PlaneItem {
        Vec3 normal, point;
    };

    class PlaneIndex {
    public:
        // `reach`: the largest distance of two unit normals that near() has to find.
        PlaneIndex(const std::vector<PlaneItem>& planes, Real reach);

        // Every plane whose normal is within `reach` of n and whose point q has |(q - p) . n| <= tol; p is a
        // point of one of the planes. Others may be among them.
        void near(Vec3 n, Vec3 p, Real tol, std::vector<int>* out) const;

    private:
        // The planes of one cell of the grid of normals, by their offset along one normal of the cell.
        struct Bucket {
            Vec3 normal;
            std::vector<std::pair<Real, int>> by_offset;
        };
        std::array<long, 3> cell_of(Vec3 n) const;

        Real cell_ = 1, spread_ = 0, rounding_ = 0;
        std::map<std::array<long, 3>, Bucket> buckets_;
    };

}  // namespace bolt
