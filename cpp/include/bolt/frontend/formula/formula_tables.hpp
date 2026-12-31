// What a formula cell's operator is made of, step by step, as flat arrays (docs/implementation/cell_files.md): the
// pairs its lines found, the arrivals, the tables and the material's matrix, for another realisation of the same cell.
#pragma once

#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/core/vec.hpp"

namespace bolt {

    // The elements are the in-entries, then the leaving states; a destination is an arriving state, then an out-entry.
    // Lists of lists are one after another: those of k are [first[k], first[k + 1]).
    struct FormulaTables {
        // Whether the cell is to leave them here when it is expressed.
        bool wanted = false;
        int entries = 0, states = 0;
        // By element: its measure, the shares of it that the sink takes and that are lost; how many times as many
        // places and directions a side its lines have in the end; its part of the table (-1: none).
        std::vector<Real> measure, sink, loss;
        std::vector<int> places, directions, part_of;
        // By part: the rounds of its balance.
        std::vector<int> part_rounds;
        // By element its transfers: the destination, the sum of the lines' weights, the share handed out.
        std::vector<int> slot_first{0}, slot_to;
        std::vector<Real> slot_weight, slot_share;
        // The pairs, each once (its reverse has the same weight), in the order of the elements: the element whose line
        // found it and the line's number there, the pair's element and destination (-1: the sink).
        struct Pair {
            int found_by = 0, line = -1, from = 0, to = -1;
        };
        std::vector<Pair> pairs;
        std::vector<Real> pair_weight;
        // What arrives at the surfaces, in the same order: the arriving state, the piece and its side, the patch, the
        // piece the light leaves (-1: it comes in through a face, or from the space inside); the place, the direction
        // of travel, the length from where it left and the weight.
        struct Arrival {
            int found_by = 0, state = 0, piece = 0, side = 1, patch = 0, left = -1;
            bool from_entry = false;
            Vec3 point{}, travel{};
            Real length = 0.0, weight = 0.0;
        };
        std::vector<Arrival> arrivals;
        // By arriving state: its patch, the leaving state that is its reverse, the weight that arrived from the entries
        // and from inside, the share of the former that goes on by lines.
        std::vector<int> patch_of, reverse_of;
        std::vector<Real> arrived_entries, arrived_inside;
        std::vector<Colour> goes_on;
        // By arriving state the leaving states its light goes to: of the light from the entries, and from inside.
        struct Matrix {
            std::vector<int> first{0}, to;
            std::vector<Colour> share;
        };
        Matrix of_entries, of_inside;
    };

}  // namespace bolt
