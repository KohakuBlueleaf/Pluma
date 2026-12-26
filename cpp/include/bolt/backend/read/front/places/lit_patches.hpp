// The patches of the cells in the solve that send scattered light, and how a place of the Quill read draws those that
// its lines go to (docs/read_halves.md 4d).
#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "bolt/core/vec.hpp"

namespace bolt::front {

    // By patch, on arrays: its middle, its normal, and its radiance (the largest channel, the mean over the directions
    // out of it) times its area. In the world.
    struct LitPatches {
        std::vector<Real> x, y, z, nx, ny, nz, power;
        // How far its corners lie from its middle and how far off its plane, and how far its triangles' normals from
        // its own (the length of the difference).
        std::vector<Real> extent, height, bend;
        // The area of its triangles together, which stand in `triangles` from `first_triangle` on (one entry more than
        // there are patches).
        std::vector<Real> area;
        std::vector<std::size_t> first_triangle{0};
        std::vector<std::array<Vec3, 3>> triangles;
        // By cell the first of its places in `of_place` (one entry more than there are cells), and there the patch, or
        // -1: a place without light.
        std::vector<std::size_t> first_place{0};
        std::vector<int> of_place;

        std::size_t size() const { return power.size(); }
        // The patch that is a cell's place (PrivateSet::places); -1: none of these.
        int find(int cell, int place) const {
            const auto c = static_cast<std::size_t>(cell);
            if (place < 0 || c + 1 >= first_place.size()) {
                return -1;
            }
            const std::size_t at = first_place[c] + static_cast<std::size_t>(place);
            return at < first_place[c + 1] ? of_place[at] : -1;
        }
        // A patch with its triangles is added; one without an area is not, and false is returned.
        bool add(Vec3 middle, Vec3 normal, Real radiance, const std::vector<std::array<Vec3, 3>>& shape);
        // Of the numbers of [0, 1): a point of patch k, evenly by area.
        Vec3 point(std::size_t k, Real which, Vec2 u) const;
    };

    // What every patch would bring to one place if nothing hid it, and nothing knew which normals the place's readers
    // have: its power times (cos + 1/2) cos' / (r^2 + area / pi). Its points see the place under many cosines: each of
    // the two, times the way, is taken as spread evenly about its value at the middle, as far as the patch's size and
    // bend allow, and of what is above 0 the mean is taken. So a patch of which any point can be seen has a weight.
    class PatchWeights {
    public:
        void weigh(const LitPatches& patches, Vec3 x, Vec3 normal);
        bool none() const { return !(whole_ > 0); }
        // The patch that a number of [0, 1) draws, each by its chance; not where there is none.
        std::size_t draw(Real u) const;
        Real chance(std::size_t k) const { return weights_[k] / whole_; }

    private:
        std::vector<Real> weights_;
        // By block of patches the sum of their weights and of those of the blocks before.
        std::vector<Real> up_to_;
        Real whole_ = 0;
    };

}  // namespace bolt::front
