// The balance of a cell's tables against the exact measures of its elements, and their hand-out.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "../lines/cell_tables.hpp"
#include "../lines/content/places.hpp"
#include "slots.hpp"
#include "sums.hpp"

namespace bolt::detail::tables {

    // THE TABLES ARE HANDED OUT AS A RECIPROCAL SUB-MEASURE of the exact measures, the loss
    // booked. The lines made a symmetric table G (a line adds its weight at both its ends),
    // a sink weight sigma and, for every element a, an EXACT measure e_a (an in-entry's, pi
    // times a uniform side's area, a square's share of it, a box's collisions). The candidate
    // J is G after finitely many sweeps of the damped symmetric scaling, written on the EDGES
    // in the logarithm (u_a = 1/2 log(e_a / r_a), r_a the row with the sink; log J_ab += u_a +
    // u_b, log sigma_a += u_a: no end factor is accumulated, so nothing can diverge; the rows by
    // a stable log-sum-exp), up to `FormulaCounts::balance_sweeps`, stopped earlier by the
    // residual's own decrease. From any finite symmetric J the cell hands out
    //     D_ab = e_a J_ab / r_a,   h_a = e_a sigma_a / r_a,
    //     H_ab = min(D_ab, D_ba),  l_a = sum_b (D_ab - H_ab),
    // and the transfer P(b <- a) = H_ab / e_a: H = H^T >= 0 is the largest reciprocal table below
    // both directions' estimates; what is refused goes to the quadrature LOSS l, never back to
    // the source and never to another edge; H 1 + h + l = e, so no element sends more than
    // it receives and the uniform furnace F_b = (1 / e_b) sum_a e_a P(b <- a) = 1 - (h_b + l_b) /
    // e_b <= 1 never brightens. Where the exact balance holds H is the balanced table and l = 0;
    // an element with a target and no line at all has l = e. Per connected component of the
    // support graph the candidate of least loss is kept among the raw table and the checkpoints
    // 16, 32, 64, ... of the sweeps. balance_stop: 0 rounded, 1 settled, 2 flat, 3 not
    // decreasing, 4 at the limit. A later balance of a cell (KeptLines) makes the same sweeps on
    // the elements' factors, which go back into the edges' logarithms at the checkpoints and
    // where one grows large.
    class Balance {
    public:
        // `later`: the sweeps are made on the elements' factors.
        Balance(const TabledCell& cell, const Sums& sums, bool later, Tau* tau);

        // The sweeps; the candidates of least loss are kept.
        void sweep();
        // Writes the shares, the losses and the moments of the kept candidates into the columns.
        void hand_out(const Places& places);
        // The measurement of the tables as they are handed out (table_report).
        std::string report() const;

        const SlotGraph& graph() const { return graph_; }

    private:
        struct Stretch {
            int sweeps = 0;    // made, of those asked for: fewer where a row needs the logarithms
            Real moved = 0.0;  // the largest move of the last one
        };

        void take_logarithms();
        void find_active();
        void find_components();
        // Finds the component of `root`; `side` by element.
        void grow_component(int root, std::vector<char>* side);
        // The logarithm of an element's row with the sink, by a stable sum.
        Real log_row(const std::vector<Real>& lj, const std::vector<Real>& ls, int s) const;
        // The rows at the candidate and its residual; the loss of each component.
        void rows_pass();
        void loss_pass(std::vector<Real>* by_component) const;
        // Keeps the candidate of each component that loses less than the kept one.
        void keep(int sweeps);
        // The elements' moves `u_` into the edges' logarithms, where a pair's two add up.
        void put_back();
        // One sweep on the logarithms; its largest move, not a number where a row left the finite range.
        Real logarithm_sweep();
        // THE SAME SWEEPS ON THE ELEMENTS' FACTORS f and not on the edges' logarithms: r_a = f_a (sigma_a +
        // sum_b J_ab f_b), f_a times the root of e_a / r_a. A sum of products for an edge in the place of an
        // exponential and a logarithm. The factors go back into the logarithms at the end and as soon as one
        // passes numerics().balance_factor_range, for those of a part that has no exact scaling grow without
        // end. The numbers below the type's normal ones count as zero where a row's together, with the most
        // that two factors can make of them, are less than the rounding of its measure.
        Stretch factor_sweeps(int count);
        // The numbers of the candidate, taken out of its logarithms; false where a row needs those.
        bool take_numbers();
        // A target and no line at all, or no target: nothing is transferred.
        void hand_out_element(int s, const Places& places);

        const TabledCell& cell_;
        const Sums& sums_;
        const bool later_;
        Tau& tau_;
        const SlotGraph graph_;
        const int nodes_;
        const std::size_t slot_count_;
        // THE LOGARITHMS ARE TAKEN OF A MEASURE OVER THE LARGEST ELEMENT'S: the scaling and the rows only
        // use differences of logarithms, so one common unit changes nothing in them, and the numbers
        // that enter a logarithm are ratios, which a scene's scale (the unit of its lengths) does not
        // touch: a logarithm of the measure itself is rounded differently at every scale.
        Real unit_ = 1.0;
        // By slot: the lines' weights, and the logarithms of the candidate and of what the sweeps began with.
        std::vector<Real> raw_, log_j_, log_j0_;
        // By element: the logarithms of the candidate's sink, of the exact measure and of the row; the row over the
        // measure before the sweeps.
        std::vector<Real> log_s_, log_e_, log_r_, row_ratio_;
        // The elements the hand-out acts on: a target and a row (a line at all).
        std::vector<char> active_;
        std::vector<int> component_;
        std::vector<std::vector<int>> comp_members_;
        int component_count_ = 0;
        Real worst_ = 0.0;
        // The kept candidates, and by component their loss and after how many sweeps they stood.
        std::vector<Real> best_j_, best_s_, best_loss_, candidate_loss_;
        std::vector<int> best_at_;
        // The sweeps' own: the moves, and the candidate's numbers with the elements' factors.
        std::vector<Real> u_, plain_j_, plain_s_, plain_e_, f_, next_;
    };

}  // namespace bolt::detail::tables
