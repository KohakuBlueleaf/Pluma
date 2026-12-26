#include "balance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace bolt::detail::tables {

    namespace {

        constexpr Real NEG = -std::numeric_limits<Real>::infinity();

        // Nothing is transferred.
        void clear_transfers(Column* column) {
            Column& col = *column;
            std::fill(col.arrive_tau.begin(), col.arrive_tau.end(), Real(0.0));
            std::fill(col.out_tau.begin(), col.out_tau.end(), Real(0.0));
            for (Moment& m : col.arrive_mom) {
                m = Moment{};
            }
            for (Moment& m : col.out_mom) {
                m = Moment{};
            }
        }

    }  // namespace

    void Balance::hand_out(const Places& places) {
        for (int s = 0; s < nodes_; ++s) {
            log_r_[static_cast<std::size_t>(s)] =
                active_[static_cast<std::size_t>(s)] ? log_row(best_j_, best_s_, s) : NEG;
        }
        Real edge_lo = 1.0, edge_hi = 1.0;
        for (std::size_t slot = 0; slot < slot_count_; ++slot) {
            if (log_j0_[slot] > NEG && best_j_[slot] > NEG) {
                const Real f = std::exp(best_j_[slot] - log_j0_[slot]);
                edge_lo = std::min(edge_lo, f);
                edge_hi = std::max(edge_hi, f);
            }
        }
        tau_.balance_factor_min = edge_lo;
        tau_.balance_factor_max = edge_hi;
        for (int c = 0; c < component_count_; ++c) {
            tau_.balance_components_raw += best_at_[static_cast<std::size_t>(c)] == 0 ? 1 : 0;
        }
        Real off = 0.0, total = 0.0, residual_weighted_total = 0.0;
        for (int s = 0; s < nodes_; ++s) {
            hand_out_element(s, places);
            const Real e = sums_.exact[static_cast<std::size_t>(s)];
            if (!(e > 0.0)) {
                continue;
            }
            total += e;
            if (active_[static_cast<std::size_t>(s)]) {
                const Real r = unit_ * std::exp(log_r_[static_cast<std::size_t>(s)]);
                off += std::abs(r - e);
                residual_weighted_total += e;
            }
        }
        tau_.quad_measure = total;
        tau_.balance_residual_weighted = residual_weighted_total > 0.0 ? off / residual_weighted_total : 0.0;
        tau_.balance_unmatched_mass = off;
    }

    void Balance::hand_out_element(int s, const Places& places) {
        Column& col = column_of(&tau_, s);
        const Real e = sums_.exact[static_cast<std::size_t>(s)];
        col.nu = e > 0.0 ? e : Real(0.0);
        col.sink = 0.0;
        col.loss = 0.0;
        col.loss_mom = Moment{};
        col.sink_mom = Moment{};
        if (!(e > 0.0)) {
            clear_transfers(&col);
            return;
        }
        if (!active_[static_cast<std::size_t>(s)]) {
            // A target and no line at all: the whole measure is quadrature loss.
            clear_transfers(&col);
            col.loss = 1.0;
            tau_.quad_loss += e;
            tau_.quad_loss_worst = std::max<Real>(tau_.quad_loss_worst, 1.0);
            return;
        }
        const Real lr = log_r_[static_cast<std::size_t>(s)];
        Moment accepted_total{}, refused_total{};
        Real loss_share = 0.0;
        const int first = graph_.start[static_cast<std::size_t>(s)];
        const int arrive_count = static_cast<int>(col.arrive.size());
        // The hand-out is made in SHARES OF THE ELEMENT'S MEASURE (d, h of balance.hpp divided
        // by e_a): a share is a ratio that no scale of the scene touches, where the measure
        // times a share of 1e-40 is a subnormal number rounded to another step at every scale.
        const auto hand = [&](int slot, Real* tau_value, Moment* mom) {
            const int t = graph_.to[static_cast<std::size_t>(slot)];
            const int back = graph_.rev[static_cast<std::size_t>(slot)];
            Real h = 0.0, d = 0.0;
            if (best_j_[static_cast<std::size_t>(slot)] > NEG) {
                d = std::exp(best_j_[static_cast<std::size_t>(slot)] - lr);
                const Real dba =
                    back >= 0 && active_[static_cast<std::size_t>(t)] && best_j_[static_cast<std::size_t>(back)] > NEG
                        ? sums_.exact[static_cast<std::size_t>(t)] / e *
                              std::exp(best_j_[static_cast<std::size_t>(back)] - log_r_[static_cast<std::size_t>(t)])
                        : Real(0.0);
                h = std::min(d, dba);
            }
            const Real w = raw_[static_cast<std::size_t>(slot)];
            // The moments of the raw lines scale with the weight handed out: the accepted
            // part H, the refused part D - H (the loss's).
            Moment accepted{}, refused{};
            if (w > 0.0) {
                const Real per_line = e / w;
                for (std::size_t q = 0; q < MOMENT_COMPONENTS; ++q) {
                    accepted[q] = (*mom)[q] * (h * per_line);
                    refused[q] = (*mom)[q] * ((d - h) * per_line);
                }
            }
            for (std::size_t q = 0; q < MOMENT_COMPONENTS; ++q) {
                accepted_total[q] += accepted[q];
                refused_total[q] += refused[q];
            }
            loss_share += d - h;
            *mom = accepted;
            *tau_value = h;
        };
        for (std::size_t k = 0; k < col.arrive.size(); ++k) {
            hand(first + static_cast<int>(k), &col.arrive_tau[k], &col.arrive_mom[k]);
        }
        for (std::size_t k = 0; k < col.out.size(); ++k) {
            hand(first + arrive_count + static_cast<int>(k), &col.out_tau[k], &col.out_mom[k]);
        }
        const Real sink_share = best_s_[static_cast<std::size_t>(s)] > NEG
                                    ? std::exp(best_s_[static_cast<std::size_t>(s)] - lr)
                                    : Real(0.0);
        Moment sink_moment{};
        if (sums_.sink[static_cast<std::size_t>(s)] > 0.0) {
            for (std::size_t q = 0; q < MOMENT_COMPONENTS; ++q) {
                sink_moment[q] = sums_.sink_mom[static_cast<std::size_t>(s)][q] *
                                 (sink_share * (e / sums_.sink[static_cast<std::size_t>(s)]));
            }
        }
        // The moments about the mean place of the element's lines: over every destination,
        // the sink and the loss they add to zero (the correction moves light and makes none).
        Moment mean{};
        for (std::size_t q = 0; q < MOMENT_COMPONENTS; ++q) {
            mean[q] = (accepted_total[q] + sink_moment[q] + refused_total[q]) / e;
        }
        col.mean = mean;
        if (s < cell_.nin) {
            const std::size_t piece = static_cast<std::size_t>(cell_.entries.in_ref[static_cast<std::size_t>(s)].piece);
            col.exact_mean = Moment{places.piece_centroid(piece).x, places.piece_centroid(piece).y, 0.0, 0.0, 0.0};
        }
        const auto centre = [&](Moment& mm, Real weight) {
            for (std::size_t q = 0; q < MOMENT_COMPONENTS; ++q) {
                mm[q] -= weight * mean[q];
            }
        };
        for (std::size_t k = 0; k < col.arrive.size(); ++k) {
            centre(col.arrive_mom[k], col.arrive_tau[k] * e);
        }
        for (std::size_t k = 0; k < col.out.size(); ++k) {
            centre(col.out_mom[k], col.out_tau[k] * e);
        }
        col.sink_mom = sink_moment;
        centre(col.sink_mom, sink_share * e);
        col.sink = sink_share;
        col.loss_mom = refused_total;
        centre(col.loss_mom, loss_share * e);
        col.loss = loss_share;
        tau_.quad_loss += loss_share * e;
        tau_.quad_loss_worst = std::max<Real>(tau_.quad_loss_worst, col.loss);
    }

}  // namespace bolt::detail::tables
