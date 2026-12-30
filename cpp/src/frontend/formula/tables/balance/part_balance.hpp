// The balance of one part of a cell's tables: turns of its two sides and Newton's steps
// (docs/implementation/unified_cell.md 5.5, "The candidate J").
#pragma once

#include <cstddef>
#include <vector>

#include "bolt/core/real.hpp"

namespace bolt::detail::tables {

    // A connected symmetric table by row: the edges of element a are [start[a], start[a + 1]), each stored at both its
    // ends and none of them 0. Logarithms, minus infinity for no sink; measures over one common unit.
    struct PartTable {
        std::vector<int> start{0}, to;
        std::vector<Real> log_edge, log_sink, log_measure;
        std::size_t elements() const { return log_measure.size(); }
    };

    class PartBalance {
    public:
        // `shared`: its passes are shared by all threads.
        PartBalance(PartTable table, bool shared);

        // So many turns and no step: enough to see whether the part loses.
        void look(int turns);
        // Rounds of a step and a turn until one lowers the loss by no more than this share of the measure, or no more
        // than that is lost.
        void balance(Real gain_share);

        // Whether no candidate lost less than the table as it was given, which then stands; else the logarithms of the
        // candidate of least loss.
        bool kept_given() const { return kept_given_; }
        const std::vector<Real>& kept_edges() const { return kept_edges_; }
        const std::vector<Real>& kept_sinks() const { return kept_sinks_; }
        // What the hand-out refuses of it, and the part's measure.
        Real loss() const { return loss_; }
        Real measure() const { return measure_; }
        // The rounds made.
        int rounds() const { return rounds_; }
        // Of a part that loses something: whether its elements lie on two sides without a sink and without an edge
        // inside a side, and how far the measures of the two are then apart: it has no balance where they are.
        bool two_sided() const { return two_sided_; }
        Real sides_apart() const;

    private:
        // What the rounds work with, by element and (`edge`) by edge.
        struct Memory {
            // The candidate's numbers, its rows and the measures.
            std::vector<Real> edge, sink, row, measure;
            // The logarithms of the factors that a turn or a step gives.
            std::vector<Real> move;
            // The inner solution: the diagonal, d, what is left of the right-hand side, the direction and the system
            // on it.
            std::vector<Real> diagonal, change, left, along, image;
        };

        template <class Each> void edges(std::size_t a, const Each& each) const {
            for (auto i = static_cast<std::size_t>(table_.start[a]); i < static_cast<std::size_t>(table_.start[a + 1]);
                 ++i) {
                each(i, static_cast<std::size_t>(table_.to[i]));
            }
        }

        // The sides: in turn along the edges, then by the weight that an element has with each.
        void cut();
        bool go_over(std::size_t a);
        void find_two_sided();

        void turn();
        // The logarithm of the factor that makes a row right while all of its side move alike.
        Real right_factor(std::size_t a) const;
        // The moves go into the logarithms.
        void apply();
        // The numbers of the candidate, out of its logarithms.
        void take_numbers();

        // The step of Newton's, up to `apply`.
        void step();
        // e - r, in a part of two sides without its component along their motion; returns m.
        Real unbalanced();
        void solve(Real m);
        // t of the step t d.
        Real step_length() const;

        // The loss of the candidate; and the candidate kept where it is the least.
        Real loss_now() const;
        void keep_least();

        PartTable table_;
        std::vector<Real> kept_edges_, kept_sinks_;
        const bool shared_;
        std::vector<signed char> side_;
        bool two_sided_ = false, kept_given_ = true;
        Real measure_ = 0, loss_ = 0;
        int rounds_ = 0;
        Memory at_;
    };

}  // namespace bolt::detail::tables
