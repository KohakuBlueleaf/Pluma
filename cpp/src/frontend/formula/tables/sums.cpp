#include "sums.hpp"

#include <algorithm>
#include <numeric>
#include <utility>

#include "bolt/core/for_all.hpp"
#include "slots.hpp"

namespace bolt::detail::tables {

    namespace {

        // The accounts that a collector holds as single numbers, and those by lobe.
        void take_accounts(const Collector& c, Tau* tau) {
            tau->lines += c.lines;
            tau->probes += c.probes;
            tau->crossings += c.crossings;
            tau->segments += c.segments;
            tau->unplaced += c.unplaced;
            tau->arrivals += c.arrivals;
            tau->law_lost += c.law_lost;
            tau->law_draws += c.law_draws;
            tau->mass_branches += c.mass_branches;
            tau->mass_wide += c.mass_wide;
            tau->mass_narrow += c.mass_narrow;
            tau->matter_ends += c.matter_ends;
            tau->matter_weight += c.matter_weight;
            tau->open_ends += c.open_ends;
            tau->open_weight += c.open_weight;
            tau->below_weight += c.below_weight;
            tau->material_weight += c.material_weight;
            for (const auto& [key, acc] : c.by_lobe) {
                LobeAccounts& of = tau->by_lobe[key];
                of.weight += acc.weight;
                of.budget += acc.budget;
                of.raw += acc.raw;
                of.stored += acc.stored;
                of.dropped += acc.dropped;
                of.loss += acc.loss;
                of.reference_weight += acc.reference_weight;
                of.reference_budget += acc.reference_budget;
                of.reference_value += acc.reference_value;
            }
            tau->z_to_states += c.z_to_states;
            tau->z_lost += c.z_lost;
            tau->x_to_states += c.x_to_states;
            tau->x_lost += c.x_lost;
            tau->own_plane_hits += c.own_plane_hits;
            tau->first_rays_no_patch += c.first_rays_no_patch;
            tau->first_rays_no_square += c.first_rays_no_square;
            tau->unrepresented_no_patch += c.unrepresented_no_patch;
            tau->unrepresented_no_square += c.unrepresented_no_square;
            tau->material_excess += c.material_excess;
            tau->material_shortfall += c.material_shortfall;
            tau->material_loss += c.material_loss;
            tau->response_top = std::max(tau->response_top, c.response_top);
            if (tau->table_fault.empty() && !c.response_fault.empty()) {
                tau->table_fault = c.response_fault;
            }
        }

        void take_sinks(const Collector& c, Sums* sums) {
            for (const SinkEntry& s : c.sinks) {
                sums->sink[static_cast<std::size_t>(s.source)] += s.weight;
                for (std::size_t k = 0; k < MOMENT_COMPONENTS; ++k) {
                    sums->sink_mom[static_cast<std::size_t>(s.source)][k] += s.mom[k];
                }
            }
        }

        // Fills the columns of the elements with the sums of their lines' weights.
        void fill_columns(const TabledCell& cell, std::vector<Triple> all, Sums* sums, Tau* tau) {
            std::sort(all.begin(), all.end(), [](const Triple& a, const Triple& b) {
                return a.source != b.source ? a.source < b.source : a.destination < b.destination;
            });
            tau->in_columns.resize(static_cast<std::size_t>(cell.nin));
            tau->leave_columns.resize(static_cast<std::size_t>(cell.nL));
            const int nodes = cell.elements();
            sums->segments.assign(static_cast<std::size_t>(nodes), 0);
            sums->largest.assign(static_cast<std::size_t>(nodes), 0.0);
            // (the sums of a source stand together: each source adds up its own)
            std::vector<std::size_t> first_of(static_cast<std::size_t>(nodes) + 1, 0);
            for (const Triple& x : all) {
                ++first_of[static_cast<std::size_t>(x.source) + 1];
            }
            std::partial_sum(first_of.begin(), first_of.end(), first_of.begin());
            for_all(static_cast<std::size_t>(nodes), ROWS_TOGETHER, [&](std::size_t source) {
                const std::size_t end = first_of[source + 1];
                for (std::size_t k = first_of[source]; k < end;) {
                    std::size_t m = k;
                    Real w = 0.0;
                    Moment mom{};
                    while (m < end && all[m].destination == all[k].destination) {
                        w += all[m].weight;
                        sums->segments[static_cast<std::size_t>(all[m].source)] += 1;
                        sums->largest[static_cast<std::size_t>(all[m].source)] =
                            std::max(sums->largest[static_cast<std::size_t>(all[m].source)], all[m].weight);
                        for (std::size_t q = 0; q < MOMENT_COMPONENTS; ++q) {
                            mom[q] += all[m].mom[q];
                        }
                        ++m;
                    }
                    Column& col = column_of(tau, all[k].source);
                    col.nu += w;
                    if (all[k].destination < cell.nA) {
                        col.arrive.push_back(all[k].destination);
                        col.arrive_tau.push_back(w);
                        col.arrive_mom.push_back(mom);
                    } else {
                        col.out.push_back(all[k].destination - cell.nA);
                        col.out_tau.push_back(w);
                        col.out_mom.push_back(mom);
                    }
                    k = m;
                }
            });
        }

    }  // namespace

    Sums sum_up(const TabledCell& cell, Collector total, Tau* tau) {
        Sums sums;
        const std::size_t nodes = static_cast<std::size_t>(cell.elements());
        sums.sink.assign(nodes, 0.0);
        sums.sink_mom.assign(nodes, Moment{});
        sums.exact.assign(nodes, 0.0);
        for (int i = 0; i < cell.nin; ++i) {
            sums.exact[static_cast<std::size_t>(i)] = cell.entries.in_measure[static_cast<std::size_t>(i)];
        }
        for (int l = 0; l < cell.nL; ++l) {
            sums.exact[static_cast<std::size_t>(cell.nin + l)] = cell.patches.state_measure(l);
        }
        take_accounts(total, tau);
        take_sinks(total, &sums);
        tau->arrived = std::move(total.arrived);
        tau->first_rays = std::move(total.rays_x);
        sums.arrived_x = std::move(total.arrived_x);
        sums.arrived_z = std::move(total.arrived_z);
        sums.x_den_ops = std::move(total.x_den_ops);
        sums.z_den_ops = std::move(total.z_den_ops);
        sums.x_num_terms = std::move(total.x_num_terms);
        sums.z_num_terms = std::move(total.z_num_terms);
        sums.x_den_mass = std::move(total.x_den_mass);
        sums.z_den_mass = std::move(total.z_den_mass);
        sums.response_allowance = std::move(total.response_allowance);
        sums.law = std::move(total.law);
        sums.law_x = std::move(total.law_x);
        std::vector<Triple> all = std::move(total.triples);
        total = Collector{};
        fill_columns(cell, std::move(all), &sums, tau);
        return sums;
    }

}  // namespace bolt::detail::tables
