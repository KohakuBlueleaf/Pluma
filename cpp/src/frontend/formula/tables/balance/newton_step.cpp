// The step of Newton's in the balance of a part (docs/implementation/unified_cell.md 5.5): (R (1 + m) + J) d = e - r.
#include <cmath>

#include "bolt/frontend/formula/formula_constants.hpp"
#include "part_balance.hpp"
#include "passes.hpp"

namespace bolt::detail::tables {

    using formula_constants::NEWTON_INNER;

    void PartBalance::step() {
        for (std::vector<Real>* v : {&at_.diagonal, &at_.change, &at_.left, &at_.along, &at_.image}) {
            v->resize(table_.elements());
        }
        solve(unbalanced());
        const Real length = step_length();
        pass(table_.elements(), shared_, [&](std::size_t a) { at_.move[a] = length * at_.change[a]; });
        apply();
    }

    Real PartBalance::unbalanced() {
        const std::size_t n = table_.elements();
        pass(n, shared_, [&](std::size_t a) { at_.left[a] = at_.measure[a] - at_.row[a]; });
        if (two_sided_) {
            const Real apart = sum_of(n, shared_, [&](std::size_t a) { return side_[a] * at_.left[a]; }),
                       rows = sum_of(n, shared_, [&](std::size_t a) { return at_.row[a]; });
            pass(n, shared_, [&](std::size_t a) { at_.left[a] -= side_[a] * at_.row[a] * (apart / rows); });
        }
        return sum_of(n, shared_, [&](std::size_t a) { return std::abs(at_.left[a]); }) / measure_;
    }

    // Conjugate gradients with the diagonal as the preconditioner. In exact numbers they are done after as many steps
    // as there are elements.
    void PartBalance::solve(Real m) {
        const std::size_t n = table_.elements();
        const auto diagonal_of_rows = [&](std::size_t a) { return at_.row[a] * (1 + m); };
        pass(n, shared_, [&](std::size_t a) {
            Real own = diagonal_of_rows(a);
            edges(a, [&](std::size_t i, std::size_t b) { own += a == b ? at_.edge[i] : Real(0); });
            at_.diagonal[a] = own;
            at_.change[a] = 0;
            at_.along[a] = at_.left[a] / own;
        });
        const auto squared = [&](std::size_t a) { return at_.left[a] * (at_.left[a] / at_.diagonal[a]); };
        Real error = sum_of(n, shared_, squared);
        const Real enough = NEWTON_INNER * NEWTON_INNER * error;
        for (std::size_t k = 0; k < n && error > enough; ++k) {
            const Real curved = sum_of(n, shared_, [&](std::size_t a) {
                Real sum = diagonal_of_rows(a) * at_.along[a];
                edges(a, [&](std::size_t i, std::size_t b) { sum += at_.edge[i] * at_.along[b]; });
                at_.image[a] = sum;
                return sum * at_.along[a];
            });
            // (Positive but for the rounding.)
            if (!(curved > 0)) {
                break;
            }
            const Real far = error / curved, before = error;
            error = sum_of(n, shared_, [&](std::size_t a) {
                at_.change[a] += far * at_.along[a];
                at_.left[a] -= far * at_.image[a];
                return squared(a);
            });
            pass(n, shared_, [&](std::size_t a) {
                at_.along[a] = at_.left[a] / at_.diagonal[a] + (error / before) * at_.along[a];
            });
        }
    }

    Real PartBalance::step_length() const {
        const Real growth = largest_of(table_.elements(), shared_, [&](std::size_t a) {
            Real most = at_.sink[a] > 0 ? at_.change[a] : Real(0);
            edges(a, [&](std::size_t i, std::size_t b) {
                most = at_.edge[i] > 0 ? std::max(most, at_.change[a] + at_.change[b]) : most;
            });
            return most;
        });
        return growth > 0 ? std::log1p(growth) / growth : Real(1);
    }

}  // namespace bolt::detail::tables
