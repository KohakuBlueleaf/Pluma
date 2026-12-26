#include "table_tests.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "bolt/frontend/formula/formula_constants.hpp"

namespace bolt::detail::tables {

    namespace {

        using formula_constants::TEST_ULPS_PER_TERM;
        constexpr Real EPS = std::numeric_limits<Real>::epsilon();

        Real channel(const Colour& c, int q) {
            return q == 0 ? c.x : q == 1 ? c.y : c.z;
        }

        class TableTests {
        public:
            TableTests(const TabledCell& cell, const Sums& sums, const SlotGraph& graph, const Tau& tau)
                : cell_(cell), sums_(sums), graph_(graph), tau_(tau), nodes_(cell.elements()),
                  furnace_(static_cast<std::size_t>(cell.elements()), 0.0) {}

            std::string first_fault() {
                test_columns();
                test_pairs();
                test_furnace();
                test_matrix();
                test_sent();
                return fault_;
            }

        private:
            // The transfers of an element, its sink and its loss sum to 1; adds up the furnace.
            void test_columns();
            // Each pair is reciprocal in the measure.
            void test_pairs();
            void test_furnace();
            // The material's matrix: per channel non-negative, a column at most 1.
            void test_matrix();
            // What a source sends (the out-entries and the arrivals through B) is at most 1.
            void test_sent();
            Real column_tolerance(int a, bool x, std::size_t entries) const;

            void fail(const std::string& what) {
                if (fault_.empty()) {
                    fault_ = what;
                }
            }
            std::string where(int s) const {
                return s < cell_.nin ? "in-entry " + std::to_string(s)
                                     : "leaving state " + std::to_string(s - cell_.nin);
            }

            const TabledCell& cell_;
            const Sums& sums_;
            const SlotGraph& graph_;
            const Tau& tau_;
            const int nodes_;
            std::vector<Real> furnace_;
            std::string fault_;
        };

        void TableTests::test_columns() {
            for (int s = 0; s < nodes_ && fault_.empty(); ++s) {
                const Column& col = column_of(tau_, s);
                const Real e = sums_.exact[static_cast<std::size_t>(s)];
                if (!(e > 0.0)) {
                    continue;
                }
                Real sum = col.sink + col.loss;
                if (!(col.sink >= 0.0) || !(col.loss >= 0.0)) {
                    fail("the sink or the quadrature loss of " + where(s) + " is negative or not a number");
                }
                const int first = graph_.start[static_cast<std::size_t>(s)];
                for (std::size_t k = 0; k < col.arrive_tau.size() + col.out_tau.size(); ++k) {
                    const Real v =
                        k < col.arrive_tau.size() ? col.arrive_tau[k] : col.out_tau[k - col.arrive_tau.size()];
                    if (!(v >= 0.0)) {
                        fail("a transfer of " + where(s) + " is negative or not a number");
                    }
                    sum += v;
                    furnace_[static_cast<std::size_t>(graph_.to[static_cast<std::size_t>(first) + k])] += e * v;
                }
                const Real tol =
                    TEST_ULPS_PER_TERM * static_cast<Real>(col.arrive_tau.size() + col.out_tau.size() + 2) * EPS;
                if (!(std::abs(sum - 1.0) <= tol)) {
                    fail("the transfers, the sink and the loss of " + where(s) + " sum to " + std::to_string(sum) +
                         ", not 1");
                }
            }
        }

        void TableTests::test_pairs() {
            for (int s = 0; s < nodes_ && fault_.empty(); ++s) {
                const Column& col = column_of(tau_, s);
                const Real e = sums_.exact[static_cast<std::size_t>(s)];
                if (!(e > 0.0)) {
                    continue;
                }
                const int first = graph_.start[static_cast<std::size_t>(s)];
                for (std::size_t k = 0; k < col.arrive_tau.size() + col.out_tau.size(); ++k) {
                    const int slot = first + static_cast<int>(k);
                    const int back = graph_.rev[static_cast<std::size_t>(slot)];
                    const int t = graph_.to[static_cast<std::size_t>(slot)];
                    const Real v =
                        k < col.arrive_tau.size() ? col.arrive_tau[k] : col.out_tau[k - col.arrive_tau.size()];
                    if (back < 0) {
                        if (v > 0.0) {
                            fail("a transfer of " + where(s) + " to " + where(t) + " has no reverse pair");
                        }
                        continue;
                    }
                    const Column& other = column_of(tau_, t);
                    const std::size_t kb = static_cast<std::size_t>(back - graph_.start[static_cast<std::size_t>(t)]);
                    const Real vb = kb < other.arrive_tau.size() ? other.arrive_tau[kb]
                                                                 : other.out_tau[kb - other.arrive_tau.size()];
                    const Real x = e * v, y = sums_.exact[static_cast<std::size_t>(t)] * vb;
                    // The last place of a transfer is its relative eps below the type's smallest normal
                    // number and the smallest subnormal step above it (a transfer far below the element's
                    // measure is stored as a subnormal number whose last place is that absolute step), so
                    // the measure it carries has the step of the stored transfer times the measure.
                    const Real step = std::numeric_limits<Real>::denorm_min();
                    if (!(std::abs(x - y) <=
                          TEST_ULPS_PER_TERM *
                              (EPS * (x + y) + (e + sums_.exact[static_cast<std::size_t>(t)] + 2.0) * step))) {
                        fail("the pair " + where(s) + " and " + where(t) + " is not reciprocal in the measure: " +
                             std::to_string(x) + " against " + std::to_string(y));
                    }
                }
            }
        }

        void TableTests::test_furnace() {
            for (int s = 0; s < nodes_ && fault_.empty(); ++s) {
                const Real e = sums_.exact[static_cast<std::size_t>(s)];
                if (!(e > 0.0)) {
                    continue;
                }
                const Column& col = column_of(tau_, s);
                const Real f = furnace_[static_cast<std::size_t>(s)] / e;
                const Real tol = TEST_ULPS_PER_TERM *
                                 static_cast<Real>(graph_.start[static_cast<std::size_t>(s) + 1] -
                                                   graph_.start[static_cast<std::size_t>(s)] + 2) *
                                 EPS;
                if (!(f >= 0.0 && f <= 1.0 + tol)) {
                    fail("the geometric furnace of " + where(s) + " is " + std::to_string(f) + ", outside [0, 1]");
                } else if (!(std::abs(f - (1.0 - col.sink - col.loss)) <= 4.0 * tol)) {
                    fail("the geometric furnace of " + where(s) + " is " + std::to_string(f) +
                         ", not 1 - sink - loss = " + std::to_string(1.0 - col.sink - col.loss));
                }
            }
        }

        // THE ROUNDING BOUND OF A COLUMN. The sum of the column of arriving state a of B_x (with the first rays
        // R) or of B_z is (the sum, over the arrivals at a, of their weight times the weights of their lines)
        // over the net arrival weight D, accumulated in the type. A sum of m terms added one after the other
        // has the computed value (sum of t_k (1 + d_k)) with |d_k| <= m u / (1 - m u) = gamma_m, u = eps / 2
        // the unit roundoff of the type (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., 3.1
        // and 4.2); so the relative error of the numerator, of non-negative terms, is at most gamma_(2 n) (n
        // terms, each the product of the weights and one addition) and its entries' sum adds gamma_(entries);
        // the denominator D is accumulated by additions (of the arrivals the law answers; before they were
        // added and taken out again, which left M / D large), so its error is gamma_ops times the sum M of the
        // MAGNITUDES of the terms, relative to D that is gamma_ops M / D (M = D where every term is a
        // non-negative addition: the number of terms bounds it). The partial sums of the
        // collectors add one term each. The kind keeps its allowance of TEST_ULPS_PER_TERM units of the last
        // place for each term (16 u: sixteen times the bound of the sum itself, for the tabulated weights'
        // own rounding), and counts the terms as they were accumulated. A column is a mean of the arrivals'
        // response sums, each at most 1 plus the allowance of the passivity test of the arrival.
        Real TableTests::column_tolerance(int a, bool x, std::size_t entries) const {
            constexpr long collector_count = 1;  // the partial sums, each a term more
            const std::size_t i = static_cast<std::size_t>(a);
            const Real net = x ? sums_.arrived_x[i] : sums_.arrived_z[i];
            const Real ops = static_cast<Real>((x ? sums_.x_den_ops[i] : sums_.z_den_ops[i]) + collector_count + 1);
            const Real mass = x ? sums_.x_den_mass[i] : sums_.z_den_mass[i];
            const Real terms = static_cast<Real>((x ? sums_.x_num_terms[i] : sums_.z_num_terms[i]) +
                                                 collector_count * (static_cast<long>(entries) + 1));
            Real count = 2.0 * terms + static_cast<Real>(entries) + 3.0;
            if (net > 0.0) {
                count += ops * std::max<Real>(1.0, mass / net);
            }
            return TEST_ULPS_PER_TERM * count * EPS + sums_.response_allowance[i];
        }

        void TableTests::test_matrix() {
            for (int which = 0; which < 2 && fault_.empty(); ++which) {
                const auto& matrix = which == 0 ? tau_.matrix_x : tau_.matrix_z;
                for (int a = 0; a < cell_.nA && fault_.empty(); ++a) {
                    Colour column = which == 0 ? tau_.first_rays[static_cast<std::size_t>(a)] : Colour{};
                    if (!(column.x >= 0 && column.y >= 0 && column.z >= 0)) {
                        fail("invalid first-ray response at arriving state " + std::to_string(a));
                    }

                    for (const auto& [l, b] : matrix[static_cast<std::size_t>(a)]) {
                        if (!(b.x >= 0.0 && b.y >= 0.0 && b.z >= 0.0)) {
                            fail(std::string("B_") + (which == 0 ? "x" : "z") + " of arriving state " +
                                 std::to_string(a) + " is negative or not a number");
                        }
                        column = column + b;
                    }
                    const Real tol = column_tolerance(a, which == 0, matrix[static_cast<std::size_t>(a)].size());
                    for (int q = 0; q < 3; ++q) {
                        if (!(channel(column, q) <= 1.0 + tol)) {
                            fail(std::string("the column of B_") + (which == 0 ? "x" : "z") + " of arriving state " +
                                 std::to_string(a) + " sums to " + std::to_string(channel(column, q)) + " in channel " +
                                 std::to_string(q) + ", above 1");
                        }
                    }
                }
            }
        }

        void TableTests::test_sent() {
            for (int s = 0; s < nodes_ && fault_.empty(); ++s) {
                const Column& col = column_of(tau_, s);
                const auto& matrix = s < cell_.nin ? tau_.matrix_x : tau_.matrix_z;
                Colour sent{};
                for (const Real v : col.out_tau) {
                    sent = sent + Colour{v, v, v};
                }
                for (std::size_t k = 0; k < col.arrive.size(); ++k) {
                    if (s < cell_.nin) {
                        sent = sent + col.arrive_tau[k] * tau_.first_rays[static_cast<std::size_t>(col.arrive[k])];
                    }
                    for (const auto& [l, b] : matrix[static_cast<std::size_t>(col.arrive[k])]) {
                        sent = sent + col.arrive_tau[k] * b;
                    }
                }
                // What the column's transfers, sink and loss add up to (the test above), the columns of B and of
                // the first rays that it takes weights of (their own bounds), and the additions of this sum.
                Real tol = TEST_ULPS_PER_TERM * static_cast<Real>(col.arrive.size() + col.out.size() + 2) * EPS;
                Real outer_terms = static_cast<Real>(col.out.size() + 2);
                Real worst_column = 0.0;
                for (std::size_t k = 0; k < col.arrive.size(); ++k) {
                    const std::size_t entries = matrix[static_cast<std::size_t>(col.arrive[k])].size();
                    outer_terms += static_cast<Real>(entries + 2);
                    worst_column = std::max(worst_column, column_tolerance(col.arrive[k], s < cell_.nin, entries));
                }
                tol += TEST_ULPS_PER_TERM * 2.0 * outer_terms * EPS + worst_column;
                for (int q = 0; q < 3; ++q) {
                    if (!(channel(sent, q) <= 1.0 + tol)) {
                        fail("what " + where(s) + " sends (exits and B S) is " + std::to_string(channel(sent, q)) +
                             " in channel " + std::to_string(q) + ", above 1");
                    }
                }
            }
        }

    }  // namespace

    std::string first_fault(const TabledCell& cell, const Sums& sums, const SlotGraph& graph, const Tau& tau) {
        return TableTests(cell, sums, graph, tau).first_fault();
    }

}  // namespace bolt::detail::tables
