#include "part_balance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "bolt/frontend/formula/formula_constants.hpp"
#include "passes.hpp"

namespace bolt::detail::tables {

    using formula_constants::CUT_PASSES;

    namespace {

        constexpr Real NEG = -std::numeric_limits<Real>::infinity();

    }  // namespace

    PartBalance::PartBalance(PartTable table, bool shared) : table_(std::move(table)), shared_(shared) {
        const std::size_t n = table_.elements();
        at_.edge.resize(table_.to.size());
        for (std::vector<Real>* v : {&at_.sink, &at_.row, &at_.measure}) {
            v->resize(n);
        }
        for (std::size_t a = 0; a < n; ++a) {
            at_.measure[a] = std::exp(table_.log_measure[a]);
        }
        measure_ = sum_of(n, shared_, [&](std::size_t a) { return at_.measure[a]; });
        take_numbers();
        loss_ = loss_now();
        // (Where nothing is refused no candidate loses less, and the measures of two sides are equal.)
        if (loss_ > 0) {
            at_.move.resize(n);
            cut();
            find_two_sided();
        }
    }

    void PartBalance::look(int turns) {
        if (!(loss_ > 0)) {
            return;
        }
        for (int k = 0; k < turns; ++k) {
            turn();
        }
        rounds_ += turns;
        take_numbers();
        keep_least();
    }

    void PartBalance::balance(Real gain_share) {
        look(1);
        const Real gain = gain_share * measure_;
        for (Real before = std::numeric_limits<Real>::infinity(); loss_ > gain && before - loss_ > gain;) {
            before = loss_;
            step();
            look(1);
        }
    }

    Real PartBalance::sides_apart() const {
        return std::abs(sum_of(table_.elements(), shared_, [&](std::size_t a) { return side_[a] * at_.measure[a]; }));
    }

    void PartBalance::cut() {
        side_.assign(table_.elements(), 0);
        side_[0] = 1;
        std::vector<std::size_t> found(1, 0);
        for (std::size_t k = 0; k < found.size(); ++k) {
            const std::size_t a = found[k];
            edges(a, [&](std::size_t, std::size_t b) {
                if (side_[b] == 0) {
                    side_[b] = static_cast<signed char>(-side_[a]);
                    found.push_back(b);
                }
            });
        }
        bool moved = true;
        for (int pass = 0; pass < CUT_PASSES && moved; ++pass) {
            moved = false;
            for (std::size_t a = 0; a < side_.size(); ++a) {
                moved = go_over(a) || moved;
            }
        }
    }

    bool PartBalance::go_over(std::size_t a) {
        Real gained = 0, all = 0;
        edges(a, [&](std::size_t i, std::size_t b) {
            if (b != a) {
                gained += side_[b] == side_[a] ? at_.edge[i] : -at_.edge[i];
                all += at_.edge[i];
            }
        });
        const Real terms = static_cast<Real>(table_.start[a + 1] - table_.start[a]);
        if (!(gained > terms * std::numeric_limits<Real>::epsilon() * all)) {
            return false;
        }
        side_[a] = static_cast<signed char>(-side_[a]);
        return true;
    }

    void PartBalance::find_two_sided() {
        two_sided_ = true;
        for (std::size_t a = 0; a < side_.size(); ++a) {
            two_sided_ = two_sided_ && !(table_.log_sink[a] > NEG);
            edges(a, [&](std::size_t, std::size_t b) { two_sided_ = two_sided_ && side_[b] != side_[a]; });
        }
    }

    void PartBalance::turn() {
        std::fill(at_.move.begin(), at_.move.end(), Real(0));
        for (const int side : {1, -1}) {
            pass(table_.elements(), shared_, [&](std::size_t a) {
                if (side_[a] == side) {
                    at_.move[a] = right_factor(a);
                }
            });
        }
        apply();
    }

    // f^2 i + f x = e with i, x and e over the row's largest term: f = root(e / i) / (t + root(1 + t^2)),
    // t = x / (2 root(i e)). Where t is so large that i does not count, f = e / x.
    Real PartBalance::right_factor(std::size_t a) const {
        // (The other side has its new factors, its own has none yet.)
        const auto edge = [&](std::size_t i, std::size_t b) {
            return table_.log_edge[i] + (side_[b] != side_[a] ? at_.move[b] : Real(0));
        };
        Real most = table_.log_sink[a];
        edges(a, [&](std::size_t i, std::size_t b) { most = std::max(most, edge(i, b)); });
        Real inside = 0, across = std::exp(table_.log_sink[a] - most);
        edges(a, [&](std::size_t i, std::size_t b) {
            (side_[b] == side_[a] ? inside : across) += std::exp(edge(i, b) - most);
        });
        const Real log_e = table_.log_measure[a] - most;
        if (!(inside > 0)) {
            return log_e - std::log(across);
        }
        const Real log_root = (log_e - std::log(inside)) / 2;
        if (!(across > 0)) {
            return log_root;
        }
        // f = (e / x) / (1/2 + root(1/4 + i e / x^2)): the same, for t above 1.
        const Real log_t = std::log(across / 2) - std::log(inside) - log_root;
        if (log_t > 0) {
            return log_e - std::log(across) - std::log((1 + std::sqrt(1 + std::exp(-2 * log_t))) / 2);
        }
        return log_root - std::asinh(std::exp(log_t));
    }

    void PartBalance::apply() {
        pass(table_.elements(), shared_, [&](std::size_t a) {
            table_.log_sink[a] += at_.move[a];
            edges(a, [&](std::size_t i, std::size_t b) { table_.log_edge[i] += at_.move[a] + at_.move[b]; });
        });
    }

    void PartBalance::take_numbers() {
        pass(table_.elements(), shared_, [&](std::size_t a) {
            Real row = at_.sink[a] = std::exp(table_.log_sink[a]);
            edges(a, [&](std::size_t i, std::size_t) { row += at_.edge[i] = std::exp(table_.log_edge[i]); });
            at_.row[a] = row;
        });
    }

    // sum_ab (D_ab - min(D_ab, D_ba)), D_ab = e_a J_ab / r_a and J_ab = J_ba.
    Real PartBalance::loss_now() const {
        const auto over_row = [&](std::size_t a) { return at_.measure[a] / at_.row[a]; };
        return sum_of(table_.elements(), shared_, [&](std::size_t a) {
            const Real own = over_row(a);
            Real refused = 0;
            edges(a,
                  [&](std::size_t i, std::size_t b) { refused += at_.edge[i] * std::max(Real(0), own - over_row(b)); });
            return refused;
        });
    }

    void PartBalance::keep_least() {
        const Real now = loss_now();
        if (now < loss_) {
            loss_ = now;
            kept_given_ = false;
            kept_edges_ = table_.log_edge;
            kept_sinks_ = table_.log_sink;
        }
    }

}  // namespace bolt::detail::tables
