// The families of lines: how many lines each element of a cell has, and where they start.
#pragma once

#include <map>
#include <vector>

#include "../cell_tables.hpp"
#include "../kept_lines.hpp"

namespace bolt::detail::tables {

    // The shifts of the lattices: a fixed irrational part of a cell, so that no line runs
    // along an edge or a corner of the content or of a square (a null set that rounding
    // would decide). Regular, not random: the same for every cell.
    constexpr Vec2 POSITION_SHIFT{0.6180339887498949, 0.4142135623730951};
    constexpr Vec2 DIRECTION_SHIFT{0.4142135623730951, 0.6180339887498949};

    struct Position2 {
        Vec2 st;
        Real weight = 0.0;
    };

    // THE STATES THAT MAKE LINES OF THEIR OWN: every patch but a box and the FRONT of a surface lying in a face
    // (that one leaves at once through its face, and its lines are the entries' reversed). The BACK of a
    // two-sided surface lying in a face (the inside of a body that fills its cell against the face) has no
    // entry's line to be the reverse of: its lines go from the face into the cell and are its own, made from
    // the fragments the surface's entry pieces cut. A fragment is the patch's own where it is cut by an entry
    // piece exactly for a patch lying in a face.
    bool makes_own_lines(const Patch& P);
    bool fragment_counts(const Patch& P, const Fragment& fr);

    // THE TWO-ENDED QUADRATURE. Every element has lines of its own: an in-entry's regular
    // lattice, and every state with a surface of its own (not a box, not a surface lying in a
    // face: the entries' lines are those) `l_p^2` points of its support, picked by the area
    // (the fragment the point (j + 1/2) / l_p^2 of the cumulative area falls in, its
    // centroid), l_d x l_d directions in each square of the state. A family has a DENSITY, its
    // lines a unit of measure e_x: q_x = n_x / e_x. A segment (a gap between two elements)
    // that a line of the family O has found may be found by the lines of the families of its
    // two ends as well (the reverse line), and by O's own: the balance heuristic gives a
    // sample the weight 1 / (the sum of the densities of the families that can produce the
    // segment), so that a gap met by one line of a large family, whose end is a tiny state of
    // its own density n / e (large), weighs at most e / n, never the large family's weight.
    class Elements {
    public:
        // `kept` (or null): the lines of an earlier call stand, and some elements ask for theirs anew.
        Elements(const TabledCell& cell, KeptLines::Lines* kept);

        // Whether lines stand from an earlier call, and whether an element's are to be made (again).
        bool later() const { return later_; }
        bool again(int element) const { return !later_ || kept_->again[static_cast<std::size_t>(element)] != 0; }
        // How many directions a side an element's lines have in a square.
        int directions_of(int element) const {
            return cell_.counts.l_d * (kept_ != nullptr ? kept_->directions[static_cast<std::size_t>(element)] : 1);
        }
        // The places on its piece where the lines of an in-entry start.
        const std::vector<Position2>& positions_of(int i) const;
        // How many points of its surface the lines of a leaving state start from (0: it makes none).
        int points_of(int l) const { return own_points_[static_cast<std::size_t>(l)]; }

        // The lines a unit of measure, by element, and of one (-1: none, 0).
        const std::vector<Real>& densities() const { return densities_; }
        Real density(int element) const {
            return element >= 0 ? densities_[static_cast<std::size_t>(element)] : Real(0.0);
        }
        // The element whose lines are those of an end, and reversed (-1: none).
        int element_of(const End& e) const;

    private:
        int places_of(int element) const {
            return kept_ != nullptr ? kept_->places[static_cast<std::size_t>(element)] : 1;
        }
        std::vector<Position2> lattice_of(std::size_t p, int side) const;
        void make_lattices();
        void make_densities();

        const TabledCell& cell_;
        KeptLines::Lines* const kept_;
        const bool later_;
        // By how many times as many places a side, by piece: what an element of it has.
        std::map<int, std::vector<std::vector<Position2>>> lattices_;
        std::vector<Real> densities_;
        std::vector<int> own_points_;
    };

}  // namespace bolt::detail::tables
