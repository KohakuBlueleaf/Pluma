#include "balance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/numerics.hpp"
#include "node_span.hpp"
#include "table_report.hpp"

namespace bolt::detail::tables {

    namespace {

        constexpr Real NEG = -std::numeric_limits<Real>::infinity();

    }  // namespace

    Balance::Balance(const TabledCell& cell, const Sums& sums, bool later, Tau* tau)
        : cell_(cell), sums_(sums), later_(later), tau_(*tau), graph_(slot_graph(*tau, cell)), nodes_(cell.elements()),
          slot_count_(graph_.to.size()) {
        take_logarithms();
        find_active();
        find_components();
        rows_pass();
        tau_.balance_residual_before = worst_;
        best_j_ = log_j_;
        best_s_ = log_s_;
        best_at_.assign(static_cast<std::size_t>(component_count_), 0);
        loss_pass(&best_loss_);
    }

    void Balance::take_logarithms() {
        const std::size_t nodes = static_cast<std::size_t>(nodes_);
        raw_.assign(slot_count_, 0.0);
        log_j_.assign(slot_count_, NEG);
        log_s_.assign(nodes, NEG);
        log_e_.assign(nodes, NEG);
        unit_ = 0.0;
        for (int s = 0; s < nodes_; ++s) {
            unit_ = std::max(unit_, sums_.exact[static_cast<std::size_t>(s)]);
        }
        unit_ = unit_ > 0.0 ? unit_ : Real(1.0);
        for (int s = 0; s < nodes_; ++s) {
            const Column& col = column_of(tau_, s);
            int slot = graph_.start[static_cast<std::size_t>(s)];
            for (const Real v : col.arrive_tau) {
                raw_[static_cast<std::size_t>(slot++)] = v;
            }
            for (const Real v : col.out_tau) {
                raw_[static_cast<std::size_t>(slot++)] = v;
            }
            if (sums_.exact[static_cast<std::size_t>(s)] > 0.0) {
                log_e_[static_cast<std::size_t>(s)] = std::log(sums_.exact[static_cast<std::size_t>(s)] / unit_);
            }
            if (sums_.sink[static_cast<std::size_t>(s)] > 0.0) {
                log_s_[static_cast<std::size_t>(s)] = std::log(sums_.sink[static_cast<std::size_t>(s)] / unit_);
            }
        }
        for (std::size_t slot = 0; slot < slot_count_; ++slot) {
            const int back = graph_.rev[slot];
            // The table is symmetric by its construction; the two sums of one pair differ by the
            // rounding of the order they were added in: the candidate takes their mean.
            const Real w = back >= 0 ? Real(0.5) * (raw_[slot] + raw_[static_cast<std::size_t>(back)]) : raw_[slot];
            log_j_[slot] = w > 0.0 ? std::log(w / unit_) : NEG;
        }
        log_j0_ = log_j_;
    }

    Real Balance::log_row(const std::vector<Real>& lj, const std::vector<Real>& ls, int s) const {
        Real m = ls[static_cast<std::size_t>(s)];
        for (int slot = graph_.start[static_cast<std::size_t>(s)]; slot < graph_.start[static_cast<std::size_t>(s) + 1];
             ++slot) {
            m = std::max(m, lj[static_cast<std::size_t>(slot)]);
        }
        if (!(m > NEG)) {
            return NEG;
        }
        Real sum = ls[static_cast<std::size_t>(s)] > NEG ? std::exp(ls[static_cast<std::size_t>(s)] - m) : Real(0.0);
        for (int slot = graph_.start[static_cast<std::size_t>(s)]; slot < graph_.start[static_cast<std::size_t>(s) + 1];
             ++slot) {
            if (lj[static_cast<std::size_t>(slot)] > NEG) {
                sum += std::exp(lj[static_cast<std::size_t>(slot)] - m);
            }
        }
        return m + std::log(sum);
    }

    void Balance::find_active() {
        active_.assign(static_cast<std::size_t>(nodes_), 0);
        log_r_.assign(static_cast<std::size_t>(nodes_), NEG);
        row_ratio_.assign(static_cast<std::size_t>(nodes_), 0.0);
        for (int s = 0; s < nodes_; ++s) {
            log_r_[static_cast<std::size_t>(s)] = log_row(log_j_, log_s_, s);
            active_[static_cast<std::size_t>(s)] =
                sums_.exact[static_cast<std::size_t>(s)] > 0.0 && log_r_[static_cast<std::size_t>(s)] > NEG ? 1 : 0;
            if (sums_.exact[static_cast<std::size_t>(s)] > 0.0 && log_r_[static_cast<std::size_t>(s)] > NEG) {
                row_ratio_[static_cast<std::size_t>(s)] =
                    std::exp(log_r_[static_cast<std::size_t>(s)] - log_e_[static_cast<std::size_t>(s)]);
            } else if (sums_.exact[static_cast<std::size_t>(s)] > 0.0) {
                (s < cell_.nin ? tau_.balance_unscaled_entries : tau_.balance_unscaled_states) += 1;
            }
        }
    }

    // THE SUPPORT GRAPH of the active elements (an edge where J > 0): its connected components
    // are kept apart. A component with no sink and no odd cycle (no self line: bipartite)
    // whose two sides' targets differ has no exact scaling at all (any symmetric table has
    // the same total on its two sides), its relative residual is at least the difference over
    // the sum: PROVEN, counted and said. Nothing else is claimed about a component's
    // feasibility (a flat residual is "not converged", never a proof).
    void Balance::find_components() {
        component_.assign(static_cast<std::size_t>(nodes_), -1);
        std::vector<char> side(static_cast<std::size_t>(nodes_), 0);
        for (int root = 0; root < nodes_; ++root) {
            if (active_[static_cast<std::size_t>(root)] && component_[static_cast<std::size_t>(root)] < 0) {
                grow_component(root, &side);
            }
        }
        component_count_ = static_cast<int>(comp_members_.size());
        tau_.balance_components = component_count_;
    }

    void Balance::grow_component(int root, std::vector<char>* side_of) {
        std::vector<char>& side = *side_of;
        const int id = static_cast<int>(comp_members_.size());
        comp_members_.emplace_back();
        bool grounded = false;
        Real sum_side[2] = {0.0, 0.0};
        component_[static_cast<std::size_t>(root)] = id;
        std::vector<int> stack(1, root);
        while (!stack.empty()) {
            const int s = stack.back();
            stack.pop_back();
            comp_members_[static_cast<std::size_t>(id)].push_back(s);
            sum_side[static_cast<int>(side[static_cast<std::size_t>(s)])] += sums_.exact[static_cast<std::size_t>(s)];
            grounded = grounded || sums_.sink[static_cast<std::size_t>(s)] > 0.0;
            for (int slot = graph_.start[static_cast<std::size_t>(s)];
                 slot < graph_.start[static_cast<std::size_t>(s) + 1]; ++slot) {
                const int t = graph_.to[static_cast<std::size_t>(slot)];
                if (!(log_j_[static_cast<std::size_t>(slot)] > NEG) || !active_[static_cast<std::size_t>(t)]) {
                    continue;
                }
                if (t == s) {
                    grounded = true;  // a self line: an odd cycle
                } else if (component_[static_cast<std::size_t>(t)] < 0) {
                    component_[static_cast<std::size_t>(t)] = id;
                    side[static_cast<std::size_t>(t)] = static_cast<char>(1 - side[static_cast<std::size_t>(s)]);
                    stack.push_back(t);
                } else if (side[static_cast<std::size_t>(t)] == side[static_cast<std::size_t>(s)]) {
                    grounded = true;  // an odd cycle
                }
            }
        }
        if (!grounded && std::abs(sum_side[0] - sum_side[1]) > numerics().solve_stop * (sum_side[0] + sum_side[1])) {
            tau_.balance_components_unequal += 1;
            if (tau_.balance_note.empty()) {
                tau_.balance_note = "a component of " +
                                    std::to_string(comp_members_[static_cast<std::size_t>(id)].size()) +
                                    " elements has no sink and no odd cycle and the targets of its two sides are " +
                                    std::to_string(sum_side[0]) + " and " + std::to_string(sum_side[1]) +
                                    ": no exact scaling exists (proven)";
            }
        }
    }

    void Balance::rows_pass() {
        const Real off = span_of_nodes(nodes_, ROWS_TOGETHER, [&](std::size_t s) {
                             if (!active_[s]) {
                                 return Real(0.0);
                             }
                             log_r_[s] = log_row(log_j_, log_s_, static_cast<int>(s));
                             return Real(log_r_[s] - log_e_[s]);
                         }).factor();
        worst_ = std::isfinite(off) ? off : std::numeric_limits<Real>::quiet_NaN();
    }

    void Balance::loss_pass(std::vector<Real>* by_component) const {
        const std::vector<Real>& lj = log_j_;
        by_component->assign(static_cast<std::size_t>(component_count_), 0.0);
        for (int s = 0; s < nodes_; ++s) {
            if (!active_[static_cast<std::size_t>(s)]) {
                continue;
            }
            Real l = 0.0;
            for (int slot = graph_.start[static_cast<std::size_t>(s)];
                 slot < graph_.start[static_cast<std::size_t>(s) + 1]; ++slot) {
                if (!(lj[static_cast<std::size_t>(slot)] > NEG)) {
                    continue;
                }
                const int t = graph_.to[static_cast<std::size_t>(slot)];
                const int back = graph_.rev[static_cast<std::size_t>(slot)];
                const Real dab = sums_.exact[static_cast<std::size_t>(s)] *
                                 std::exp(lj[static_cast<std::size_t>(slot)] - log_r_[static_cast<std::size_t>(s)]);
                const Real dba =
                    back >= 0 && active_[static_cast<std::size_t>(t)] && lj[static_cast<std::size_t>(back)] > NEG
                        ? sums_.exact[static_cast<std::size_t>(t)] *
                              std::exp(lj[static_cast<std::size_t>(back)] - log_r_[static_cast<std::size_t>(t)])
                        : Real(0.0);
                l += dab - std::min(dab, dba);
            }
            (*by_component)[static_cast<std::size_t>(component_[static_cast<std::size_t>(s)])] += l;
        }
    }

    void Balance::keep(int sweeps) {
        loss_pass(&candidate_loss_);
        for (int c = 0; c < component_count_; ++c) {
            if (candidate_loss_[static_cast<std::size_t>(c)] < best_loss_[static_cast<std::size_t>(c)]) {
                best_loss_[static_cast<std::size_t>(c)] = candidate_loss_[static_cast<std::size_t>(c)];
                best_at_[static_cast<std::size_t>(c)] = sweeps;
                for (const int s : comp_members_[static_cast<std::size_t>(c)]) {
                    best_s_[static_cast<std::size_t>(s)] = log_s_[static_cast<std::size_t>(s)];
                    for (int slot = graph_.start[static_cast<std::size_t>(s)];
                         slot < graph_.start[static_cast<std::size_t>(s) + 1]; ++slot) {
                        best_j_[static_cast<std::size_t>(slot)] = log_j_[static_cast<std::size_t>(slot)];
                    }
                }
            }
        }
    }

    std::string Balance::report() const {
        std::vector<Real> transfer(graph_.to.size(), 0.0), lost(static_cast<std::size_t>(nodes_), 0.0);
        std::vector<char> klass(static_cast<std::size_t>(nodes_), 0);
        long unmatched = 0;
        for (int s = 0; s < nodes_; ++s) {
            const Column& col = column_of(tau_, s);
            int slot = graph_.start[static_cast<std::size_t>(s)];
            for (const Real v : col.arrive_tau) {
                transfer[static_cast<std::size_t>(slot++)] = v;
            }
            for (const Real v : col.out_tau) {
                transfer[static_cast<std::size_t>(slot++)] = v;
            }
            klass[static_cast<std::size_t>(s)] =
                s < cell_.nin                                                            ? 0
                : cell_.patches.patch(cell_.patches.patch_of_leaving(s - cell_.nin)).box ? 2
                                                                                         : 1;
            lost[static_cast<std::size_t>(s)] = col.loss * sums_.exact[static_cast<std::size_t>(s)];
        }
        for (const int back : graph_.rev) {
            unmatched += back < 0 ? 1 : 0;
        }
        std::vector<Real> sink_share(static_cast<std::size_t>(nodes_), 0.0);
        for (int s = 0; s < nodes_; ++s) {
            sink_share[static_cast<std::size_t>(s)] = column_of(tau_, s).sink;
        }
        return table_report(graph_, sums_.exact, row_ratio_, sums_.segments, sums_.largest, klass, transfer, lost,
                            sink_share, unmatched);
    }

}  // namespace bolt::detail::tables
