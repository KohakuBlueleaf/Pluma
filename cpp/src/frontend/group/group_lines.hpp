// The lines through a group's box, and what is counted of them (private to frontend/group).
#pragma once

#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/frontend/group/group_cell.hpp"

namespace bolt::group_detail {

    // A lattice of entries on the faces of a box: by face its grid, K x K squares. An in-entry and an out-entry of one
    // place and one square of (w . t1, w . t2) have one number, so that the reverse of an entry is the same place with
    // the reversed square.
    struct EntryLattice {
        struct Face {
            int nu = 1, nv = 1, first = 0;
        };
        std::vector<Face> faces;
        int K = 1, count = 0;

        // `per`: how many of its places lie on a side of a grid cell of the geometry, and of its squares on a side of a
        // square.
        EntryLattice(const CellGeometry& geometry, int places_per, int squares_per);
        int at(int face, Vec2 st, const Frame& frame, Vec3 w) const;
        int reversed(int entry) const;
        int face_of(int entry) const;
        Real measure(const CellGeometry& geometry, int entry) const;  // area x pi / K^2
    };

    struct Counted {
        // By fine entry: the share of its lines that went straight.
        std::vector<Real> tau;
        // By coarse in-entry, columns of `out x in`: the share of a straight line that leaves by each out-entry, one
        // way; and the flux scattered from one to the other, each line taken both ways, over the measure of the
        // in-entry.
        std::vector<Real> through;
        std::vector<Colour> scattered;
        // By coarse in-entry: the share of its lines that went straight: the mean of its fine ones.
        std::vector<Real> straight;
        // Of the lamps inside (empty: there is none): by fine out-entry the radiance that leaves having met nothing,
        // and by coarse out-entry the flux that leaves after an event.
        std::vector<Colour> shines;
        std::vector<Colour> shines_scattered;
        GroupMade made;
    };

    // `geometry` in the frame of the box, whose origin is `at` in the world; the axes are the world's.
    Counted count_lines(const Carrier& members, const CellGeometry& geometry, Vec3 at, const EntryLattice& coarse,
                        const EntryLattice& fine, const GroupCounts& counts);

}  // namespace bolt::group_detail
