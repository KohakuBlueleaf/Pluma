// The balance of a cell's tables against the exact measures of its elements, and their hand-out.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "../../lines/cell_tables.hpp"
#include "../../lines/content/places.hpp"
#include "../slots.hpp"
#include "../sums.hpp"
#include "part_balance.hpp"

namespace bolt::detail::tables {

    // THE TABLES ARE HANDED OUT AS A RECIPROCAL SUB-MEASURE of the exact measures, the loss
    // booked. The lines made a symmetric table G (a line adds its weight at both its ends),
    // a sink weight sigma and, for every element a, an EXACT measure e_a (an in-entry's, pi
    // times a uniform side's area, a square's share of it, a box's collisions). The candidate
    // J is G scaled by a factor an element, each connected part of the support graph by itself
    // (PartBalance). From any finite symmetric J the cell hands out
    //     D_ab = e_a J_ab / r_a,   h_a = e_a sigma_a / r_a,
    //     H_ab = min(D_ab, D_ba),  l_a = sum_b (D_ab - H_ab),
    // and the transfer P(b <- a) = H_ab / e_a: H = H^T >= 0 is the largest reciprocal table below
    // both directions' estimates; what is refused goes to the quadrature LOSS l, never back to
    // the source and never to another edge; H 1 + h + l = e, so no element sends more than
    // it receives and the uniform furnace F_b = (1 / e_b) sum_a e_a P(b <- a) = 1 - (h_b + l_b) /
    // e_b <= 1 never brightens. Where the exact balance holds H is the balanced table and l = 0;
    // an element with a target and no line at all has l = e.
    class Balance {
    public:
        Balance(const TabledCell& cell, const Sums& sums, Tau* tau);

        // Balances every part, as far as `to` says; the candidates of least loss are kept.
        void make(Balanced to);
        // Writes the shares, the losses and the moments of the kept candidates into the columns.
        void hand_out(const Places& places);
        // The measurement of the tables as they are handed out (table_report).
        std::string report() const;

        const SlotGraph& graph() const { return graph_; }
        // The parts by their elements, and the rounds that each took.
        const std::vector<std::vector<int>>& parts() const { return parts_; }
        const std::vector<int>& rounds() const { return rounds_; }

    private:
        void take_logarithms();
        void find_active();
        // The parts of the support graph of the active elements, each with its elements.
        void find_parts();
        // Whether the slot is an edge of a part.
        bool is_edge(std::size_t slot) const;
        // The table of a part; `place`: by element where it stands among those of its part.
        PartTable table_of(const std::vector<int>& part, const std::vector<int>& place) const;
        // What became of a part: the rounds, whether the table stands as the lines made it, by how much of its measure
        // the two sides of one that is two-sided are apart, and the least and the greatest factor of an edge.
        struct Made {
            int rounds = 0;
            bool given = false;
            Real apart = 0, factor_min = 1, factor_max = 1;
        };
        Made balanced(const std::vector<int>& part, const std::vector<int>& place, Balanced to);
        // Puts what a balance kept in the place of the candidate.
        void take(const std::vector<int>& part, const PartBalance& balance, Made* made);
        void book(const std::vector<Made>& made);
        // The logarithm of an element's row with the sink, by a stable sum.
        Real log_row(int s) const;
        // The largest distance of a row from its measure, over the measure.
        Real largest_residual() const;
        // A target and no line at all, or no target: nothing is transferred.
        void hand_out_element(int s, const Places& places);

        const TabledCell& cell_;
        const Sums& sums_;
        Tau& tau_;
        const SlotGraph graph_;
        const int nodes_;
        const std::size_t slot_count_;
        // THE LOGARITHMS ARE TAKEN OF A MEASURE OVER THE LARGEST ELEMENT'S: the scaling and the rows only
        // use differences of logarithms, so one common unit changes nothing in them, and the numbers
        // that enter a logarithm are ratios, which a scene's scale (the unit of its lengths) does not
        // touch: a logarithm of the measure itself is rounded differently at every scale.
        Real unit_ = 1.0;
        // By slot: the lines' weights, and the logarithm of the candidate.
        std::vector<Real> raw_, log_j_;
        // By element: the logarithms of the candidate's sink, of the exact measure and of the row; the row over the
        // measure before the balance.
        std::vector<Real> log_s_, log_e_, log_r_, row_ratio_;
        // The elements the hand-out acts on: a target and a row (a line at all).
        std::vector<char> active_;
        std::vector<std::vector<int>> parts_;
        std::vector<int> rounds_;
    };

}  // namespace bolt::detail::tables
