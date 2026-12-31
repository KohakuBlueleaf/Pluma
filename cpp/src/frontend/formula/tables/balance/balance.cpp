#include "balance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "../table_report.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/formula/formula_constants.hpp"
#include "passes.hpp"

namespace bolt::detail::tables {

    namespace {

        constexpr Real NEG = -std::numeric_limits<Real>::infinity();

    }  // namespace

    Balance::Balance(const TabledCell& cell, const Sums& sums, Tau* tau)
        : cell_(cell), sums_(sums), tau_(*tau), graph_(slot_graph(*tau, cell)), nodes_(cell.elements()),
          slot_count_(graph_.to.size()) {
        take_logarithms();
        find_active();
        find_parts();
        tau_.balance_residual_before = largest_residual();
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
    }

    Real Balance::log_row(int s) const {
        const std::vector<Real>&lj = log_j_, &ls = log_s_;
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
            log_r_[static_cast<std::size_t>(s)] = log_row(s);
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

    // (The table is symmetric by its construction: the other end of a slot has it too.)
    bool Balance::is_edge(std::size_t slot) const {
        return log_j_[slot] > NEG && graph_.rev[slot] >= 0 && active_[static_cast<std::size_t>(graph_.to[slot])];
    }

    void Balance::find_parts() {
        std::vector<char> found(static_cast<std::size_t>(nodes_), 0);
        for (int root = 0; root < nodes_; ++root) {
            if (!active_[static_cast<std::size_t>(root)] || found[static_cast<std::size_t>(root)]) {
                continue;
            }
            std::vector<int> part(1, root);
            found[static_cast<std::size_t>(root)] = 1;
            for (std::size_t k = 0; k < part.size(); ++k) {
                const auto s = static_cast<std::size_t>(part[k]);
                for (int slot = graph_.start[s]; slot < graph_.start[s + 1]; ++slot) {
                    const int t = graph_.to[static_cast<std::size_t>(slot)];
                    if (is_edge(static_cast<std::size_t>(slot)) && !found[static_cast<std::size_t>(t)]) {
                        found[static_cast<std::size_t>(t)] = 1;
                        part.push_back(t);
                    }
                }
            }
            parts_.push_back(std::move(part));
        }
        tau_.balance_components = static_cast<long>(parts_.size());
    }

    PartTable Balance::table_of(const std::vector<int>& part, const std::vector<int>& place) const {
        PartTable table;
        for (std::vector<Real>* v : {&table.log_sink, &table.log_measure}) {
            v->reserve(part.size());
        }
        for (const int element : part) {
            const auto s = static_cast<std::size_t>(element);
            for (int k = graph_.start[s]; k < graph_.start[s + 1]; ++k) {
                const auto slot = static_cast<std::size_t>(k);
                if (is_edge(slot)) {
                    table.to.push_back(place[static_cast<std::size_t>(graph_.to[slot])]);
                    table.log_edge.push_back(log_j_[slot]);
                }
            }
            table.start.push_back(static_cast<int>(table.to.size()));
            table.log_sink.push_back(log_s_[s]);
            table.log_measure.push_back(log_e_[s]);
        }
        return table;
    }

    void Balance::take(const std::vector<int>& part, const PartBalance& balance, Made* made) {
        std::size_t edge = 0;
        for (std::size_t k = 0; k < part.size(); ++k) {
            const auto s = static_cast<std::size_t>(part[k]);
            for (int i = graph_.start[s]; i < graph_.start[s + 1]; ++i) {
                const auto slot = static_cast<std::size_t>(i);
                if (is_edge(slot)) {
                    const Real now = balance.kept_edges()[edge++], factor = std::exp(now - log_j_[slot]);
                    made->factor_min = std::min(made->factor_min, factor);
                    made->factor_max = std::max(made->factor_max, factor);
                    log_j_[slot] = now;
                }
            }
            log_s_[s] = balance.kept_sinks()[k];
        }
    }

    Balance::Made Balance::balanced(const std::vector<int>& part, const std::vector<int>& place, Balanced to) {
        PartTable table = table_of(part, place);
        const bool shared = table.to.size() >= SLOTS_TOGETHER;
        PartBalance balance(std::move(table), shared);
        if (to == Balanced::LOOK) {
            balance.look(formula_constants::LOOK_TURNS);
        } else {
            balance.balance(formula_constants::ROUND_GAIN);
        }
        Made made;
        made.rounds = balance.rounds();
        made.given = balance.kept_given();
        made.apart = balance.two_sided() ? balance.sides_apart() / balance.measure() : Real(0);
        if (!made.given) {
            take(part, balance, &made);
        }
        return made;
    }

    void Balance::make(Balanced to) {
        std::vector<int> place(static_cast<std::size_t>(nodes_), -1);
        for (const std::vector<int>& part : parts_) {
            for (std::size_t k = 0; k < part.size(); ++k) {
                place[static_cast<std::size_t>(part[k])] = static_cast<int>(k);
            }
        }
        std::vector<Made> made(parts_.size());
        const auto each = [&](std::size_t p) { made[p] = balanced(parts_[p], place, to); };
        if (slot_count_ >= SLOTS_TOGETHER) {
            for_all(parts_.size(), 1, each);
        } else {
            for (std::size_t p = 0; p < parts_.size(); ++p) {
                each(p);
            }
        }
        book(made);
        tau_.balance_residual = largest_residual();
    }

    void Balance::book(const std::vector<Made>& made) {
        for (std::size_t p = 0; p < made.size(); ++p) {
            const bool unequal = made[p].apart > numerics().solve_stop;
            tau_.balance_rounds = std::max(tau_.balance_rounds, made[p].rounds);
            rounds_.push_back(made[p].rounds);
            tau_.balance_factor_min = std::min(tau_.balance_factor_min, made[p].factor_min);
            tau_.balance_factor_max = std::max(tau_.balance_factor_max, made[p].factor_max);
            tau_.balance_components_raw += made[p].given ? 1 : 0;
            tau_.balance_components_unequal += unequal ? 1 : 0;
            if (unequal && tau_.balance_note.empty()) {
                tau_.balance_note = "a component of " + std::to_string(parts_[p].size()) +
                                    " elements has no sink and no odd cycle and its two sides are apart by " +
                                    std::to_string(made[p].apart) + " of its measure: no exact scaling exists (proven)";
            }
        }
    }

    Real Balance::largest_residual() const {
        return largest_of(static_cast<std::size_t>(nodes_), slot_count_ >= SLOTS_TOGETHER, [&](std::size_t s) {
            return active_[s] ? std::abs(std::expm1(log_row(static_cast<int>(s)) - log_e_[s])) : Real(0);
        });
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
