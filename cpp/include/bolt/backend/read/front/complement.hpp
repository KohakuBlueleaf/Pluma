// C by patch: the solved light with at least one broad event behind it, in the form Flight reads
// (docs/implementation/readers.md 7.1, "What the solve hands to Flight"). D and T are left out as they were deposited.
#pragma once

#include <cstddef>
#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/core/real.hpp"

namespace bolt::front {

    struct Complement {
        struct Cell {
            // False: nothing is known of C there, and Flight reads the events of the cell by the Ray rule.
            bool given = false;
            // By arriving state (an element of the product `arrival_field`): the irradiance, before the material.
            std::vector<Colour> arriving;
            // Two an arriving state: its slopes along the axes of the patch (an element of `slopes`).
            std::vector<Colour> slopes;
            // By leaving state (an element of `leaving_landed`): on a side of squares the radiance, after the
            // material, of what lines laid there; empty where the cell has no such side.
            std::vector<Colour> leaving;
            // By arriving state, 1 where what it lacks is not known: it is made of an unknown that nothing asked for
            // and that holds no C, or it holds no C itself and most of what can reach it comes by faces that were not
            // asked. It gives no point to a chart and takes no part in the nodes of its direction; an event that names
            // it takes the Ray rule. Empty: none is.
            std::vector<char> open;
            bool is_open(std::size_t state) const { return state < open.size() && open[state] != 0; }
        };
        std::vector<Cell> cells;  // by cell of the carrier
        // No light turns anywhere in the world: Flight then sends no line for T.
        bool nothing_turns = false;
        OpCount multiply_adds = 0;
    };

    // What can be said of such a record before there is any light, by whoever knows what will be asked for: for a read
    // whose lines are followed first.
    struct ScatteredBefore {
        // By cell of the carrier: whether the record will be given.
        std::vector<char> given;
        // By cell and arriving state, 1 where the state may be open (Complement::Cell::open): every one that is open in
        // the end, and those that the light will shut. Empty: none of the cell.
        std::vector<std::vector<char>> open;
        bool may_be_open(int cell, std::size_t state) const {
            const std::vector<char>& of = open[static_cast<std::size_t>(cell)];
            return state < of.size() && of[state] != 0;
        }
    };
    // The same of a record that is there: its own states, and no more.
    ScatteredBefore said_of(const Complement& complement);

}  // namespace bolt::front
