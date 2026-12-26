#include "balance.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include "bolt/core/for_all.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/formula/formula_constants.hpp"
#include "node_span.hpp"

namespace bolt::detail::tables {

    using formula_constants::BALANCE_FIRST_CHECK;
    using formula_constants::BALANCE_GAIN;
    using formula_constants::BALANCE_TOLERANCE;

    namespace {

        constexpr Real NEG = -std::numeric_limits<Real>::infinity(), NONE = std::numeric_limits<Real>::quiet_NaN();

    }  // namespace

    void Balance::put_back() {
        for_all(static_cast<std::size_t>(nodes_), NODES_TOGETHER, [&](std::size_t s) {
            log_s_[s] += u_[s];
            for (int slot = graph_.start[s]; slot < graph_.start[s + 1]; ++slot) {
                log_j_[static_cast<std::size_t>(slot)] +=
                    u_[s] + u_[static_cast<std::size_t>(graph_.to[static_cast<std::size_t>(slot)])];
            }
        });
    }

    Real Balance::logarithm_sweep() {
        const Span moves = span_of_nodes(nodes_, NODES_TOGETHER, [&](std::size_t s) {
            const Real v = active_[s] ? Real(0.5) * (log_e_[s] - log_r_[s]) : Real(0.0);
            u_[s] = std::isfinite(v) ? v : Real(0.0);
            return v;
        });
        if (std::isnan(moves.least)) {
            return NONE;
        }
        put_back();
        return moves.factor();
    }

    bool Balance::take_numbers() {
        const Real log_growth = 2 * std::log(numerics().balance_factor_range);
        const Span numbers = span_of_nodes(nodes_, ROWS_TOGETHER, [&](std::size_t s) {
            Real dropped = 0.0;
            const auto number = [&](Real x) {
                const Real value = x > NEG ? std::exp(x) : Real(0.0);
                if (x > NEG && !std::isnormal(value)) {
                    dropped += std::exp(x - log_e_[s] + log_growth);
                    return Real(0.0);
                }
                return value;
            };
            if (!active_[s]) {
                return Real(0.0);
            }
            plain_e_[s] = std::exp(log_e_[s]);
            plain_s_[s] = number(log_s_[s]);
            for (int slot = graph_.start[s]; slot < graph_.start[s + 1]; ++slot) {
                plain_j_[static_cast<std::size_t>(slot)] = number(log_j_[static_cast<std::size_t>(slot)]);
            }
            return std::isnormal(plain_e_[s]) && dropped <= std::numeric_limits<Real>::epsilon() ? Real(0.0) : NONE;
        });
        return !std::isnan(numbers.least);
    }

    Balance::Stretch Balance::factor_sweeps(int count) {
        const Real range = numerics().balance_factor_range;
        plain_j_.resize(slot_count_);
        plain_s_.resize(static_cast<std::size_t>(nodes_));
        plain_e_.resize(static_cast<std::size_t>(nodes_));
        next_.resize(static_cast<std::size_t>(nodes_));
        Stretch made;
        bool held = true;
        while (held && made.sweeps < count) {
            f_.assign(static_cast<std::size_t>(nodes_), 1.0);
            held = take_numbers();
            std::atomic<bool> far{false};
            while (held && !far && made.sweeps < count) {
                const Span by = span_of_nodes(nodes_, ROWS_TOGETHER, [&](std::size_t s) {
                    next_[s] = f_[s];
                    if (!active_[s]) {
                        return Real(0.0);
                    }
                    Real sum = plain_s_[s];
                    for (int slot = graph_.start[s]; slot < graph_.start[s + 1]; ++slot) {
                        sum += plain_j_[static_cast<std::size_t>(slot)] *
                               f_[static_cast<std::size_t>(graph_.to[static_cast<std::size_t>(slot)])];
                    }
                    const Real row = f_[s] * sum, times = std::sqrt(plain_e_[s] / row);
                    next_[s] = f_[s] * times;
                    if (next_[s] > range || next_[s] * range < 1) {
                        far.store(true, std::memory_order_relaxed);
                    }
                    return std::isnormal(row) && std::isnormal(next_[s]) ? times - Real(1.0) : NONE;
                });
                held = !std::isnan(by.least);
                if (held) {
                    f_.swap(next_);
                    ++made.sweeps;
                    made.moved = std::max(-by.least, by.greatest);
                }
            }
            for_all(static_cast<std::size_t>(nodes_), ROWS_TOGETHER, [&](std::size_t s) { u_[s] = std::log(f_[s]); });
            put_back();
        }
        return made;
    }

    void Balance::sweep() {
        u_.assign(static_cast<std::size_t>(nodes_), 0.0);
        const int limit = std::max(0, cell_.counts.balance_sweeps);
        int sweeps = 0;
        Real previous_loss = 0.0, measure_active = 0.0;
        tau_.balance_stop = 0;
        for (int s = 0; s < nodes_; ++s) {
            measure_active +=
                active_[static_cast<std::size_t>(s)] ? sums_.exact[static_cast<std::size_t>(s)] : Real(0.0);
        }
        bool kept_last = true;
        // Up to this many sweeps they are made by the logarithms.
        int by_logarithms = later_ ? 0 : limit;
        while (sweeps < limit && worst_ > BALANCE_TOLERANCE) {
            Real moved = 0.0;
            if (sweeps >= by_logarithms) {
                // (from one checkpoint to the next)
                const int count = std::min(limit, std::max(BALANCE_FIRST_CHECK, 2 * sweeps)) - sweeps;
                const Stretch made = factor_sweeps(count);
                if (made.sweeps < count) {
                    by_logarithms = sweeps + count;
                    tau_.balance_by_logarithms += count - made.sweeps;
                }
                if (made.sweeps == 0) {
                    continue;
                }
                sweeps += made.sweeps;
                moved = made.moved;
            } else {
                moved = logarithm_sweep();
                if (std::isnan(moved)) {
                    tau_.balance_stop = 3;
                    tau_.balance_note = tau_.balance_note.empty()
                                            ? "a row left the finite range after " + std::to_string(sweeps) + " sweeps"
                                            : tau_.balance_note;
                    break;
                }
                ++sweeps;
            }
            rows_pass();
            kept_last = false;
            if (!std::isfinite(worst_)) {
                tau_.balance_stop = 3;
                break;
            }
            if (worst_ <= BALANCE_TOLERANCE) {
                break;
            }
            if (moved <= numerics().solve_stop) {
                tau_.balance_stop = 1;  // settled: no factor moves
                break;
            }
            if (sweeps >= BALANCE_FIRST_CHECK && (sweeps & (sweeps - 1)) == 0) {
                keep(sweeps);
                kept_last = true;
                if (!(worst_ < tau_.balance_residual_before)) {
                    tau_.balance_stop = 3;  // not decreasing: the candidates stand
                    break;
                }
                // FLAT: the doubling of the sweeps lowered the loss of the kept candidates (what is
                // handed out) by less than BALANCE_GAIN of the measure.
                Real kept_loss = 0.0;
                for (const Real l : best_loss_) {
                    kept_loss += l;
                }
                if (sweeps > BALANCE_FIRST_CHECK && previous_loss - kept_loss <= BALANCE_GAIN * measure_active) {
                    tau_.balance_stop = 2;
                    break;
                }
                previous_loss = kept_loss;
            }
        }
        if (tau_.balance_stop == 0 && worst_ > BALANCE_TOLERANCE && sweeps >= limit) {
            tau_.balance_stop = 4;  // the sweeps' own limit (FormulaCounts::balance_sweeps)
        }
        if (!kept_last && std::isfinite(worst_)) {
            keep(sweeps);
        }
        tau_.balance_sweeps = sweeps;
        tau_.balance_residual = worst_;
    }

}  // namespace bolt::detail::tables
