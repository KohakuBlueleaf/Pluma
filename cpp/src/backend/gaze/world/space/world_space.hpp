// The index of space (docs/gaze.md 1): a tree over the regions' boxes, built once with the scene.
#pragma once

#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    class SpaceIndex {
    public:
        explicit SpaceIndex(const Carrier& carrier);

        // The cells with a face that may share a part with the face `face` of `cell`: a superset of
        // what the interface finds (its own test, twice as wide), in increasing order.
        void facing(int cell, int face, std::vector<int>* cells) const;

        // The cells whose region the bundle may meet FIRST that leaves the polygon `aperture` along d, `skip`
        // left out: taken in the order of distance, each region's shadow taken from what is left of the
        // bundle, and ended when nothing is left and no region beyond can lie in front of one taken. A
        // superset. Returns the regions tested.
        long met(const std::vector<Vec3>& aperture, Vec3 d, int skip, std::vector<int>* cells) const;
        // World::regions_along. Returns the regions given.
        long along(Vec3 lo, Vec3 hi, Vec3 d, int skip, const std::function<Real(int cell)>& take) const;
        const RegionShape& shape(int cell) const { return regions_[static_cast<std::size_t>(cell)].shape; }

    private:
        struct Plane {
            Vec3 normal{}, point{}, lo{}, hi{};
            Real size = 0;  // the longer side of the face
        };
        struct Region {
            std::vector<Plane> faces;
            RegionShape shape;
            Vec3 lo{}, hi{};
        };
        struct Node {
            Vec3 lo{}, hi{};
            int first = 0, count = 0, left = -1, right = -1;
        };
        int build(int begin, int end);
        // The tree as `along` walks it, once a direction of every face that looks: the boxes of both children in one
        // place, and what each is: a place in `pairs_`, or ~c for the cell c.
        struct Pair {
            Vec3 lo[2], hi[2];
            int is[2];
        };
        int pair(int node);

        std::vector<Region> regions_;
        std::vector<int> order_;
        std::vector<Node> nodes_;
        std::vector<Pair> pairs_;
        int first_ = 0;  // what the whole tree is, like Pair::is
    };

}  // namespace bolt::gaze
