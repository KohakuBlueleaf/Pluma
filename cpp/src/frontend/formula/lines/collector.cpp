#include "collector.hpp"

#include <algorithm>
#include <array>
#include <functional>

#include "bolt/core/for_all.hpp"

namespace bolt::detail::tables {

    void Collector::weigh_by(const std::vector<Real>& densities) {
        std::vector<Real> by(gaps.size(), 1.0);
        bool any = false;
        for (std::size_t k = 0; k < gaps.size(); ++k) {
            Gap& g = gaps[k];
            const auto density = [&](int element) {
                return element >= 0 ? densities[static_cast<std::size_t>(element)] : Real(0.0);
            };
            const Real sum = g.origin + density(g.from) + density(g.to);
            by[k] = g.sum / sum;
            any = any || sum != g.sum;
            g.sum = sum;
        }
        if (!any) {
            return;
        }
        const auto of = [&](int number) { return number >= 0 ? by[static_cast<std::size_t>(number)] : Real(1.0); };
        for (Triple& t : triples) {
            const Real f = of(t.gap);
            t.weight *= f;
            for (Real& m : t.mom) {
                m *= f;
            }
        }
        for (SinkEntry& s : sinks) {
            const Real f = of(s.gap);
            s.weight *= f;
            for (Real& m : s.mom) {
                m *= f;
            }
        }
        for (Booked& b : booked) {
            b.w *= of(b.gap);
        }
        for (Weighed& l : weighed) {
            l.w = of(l.gap) * l.w;
        }
    }

    void Collector::take(const std::vector<Collector>& found, std::size_t begin, std::size_t end) {
        const auto each = [&](const auto& add) {
            for (std::size_t k = begin; k < end; ++k) {
                add(found[k]);
            }
        };
        // One list after the other.
        const auto append = [&](auto list) {
            std::size_t size = (this->*list).size();
            each([&](const Collector& c) { size += (c.*list).size(); });
            (this->*list).reserve(size);
            each([&](const Collector& c) {
                (this->*list).insert((this->*list).end(), (c.*list).begin(), (c.*list).end());
            });
        };
        const auto append_law = [&](Weighed::Into into, std::vector<LawTerm>* law) {
            std::size_t size = law->size();
            each([&](const Collector& c) {
                for (const Weighed& l : c.weighed) {
                    size += l.into == into ? 1 : 0;
                }
            });
            law->reserve(size);
            each([&](const Collector& c) {
                for (const Weighed& l : c.weighed) {
                    if (l.into == into) {
                        law->push_back({static_cast<int>(l.key >> 32), l.state, l.w});
                    }
                }
            });
        };
        const std::array<std::function<void()>, 7> sorts{
            [&] { append(&Collector::triples); },
            [&] { append(&Collector::sinks); },
            [&] { append_law(Weighed::Into::LAW, &law); },
            [&] { append_law(Weighed::Into::LAW_X, &law_x); },
            [&] {
                each([&](const Collector& c) {
                    for (const Booked& b : c.booked) {
                        const std::size_t a = static_cast<std::size_t>(b.state);
                        arrived[a] += b.w;
                        (b.from_entry ? arrived_x : arrived_z)[a] += b.w;
                        (b.from_entry ? x_den_ops : z_den_ops)[a] += 1;
                        (b.from_entry ? x_den_mass : z_den_mass)[a] += b.w;
                    }
                });
            },
            [&] {
                each([&](const Collector& c) {
                    for (const Weighed& l : c.weighed) {
                        const std::size_t a = static_cast<std::size_t>(l.state);
                        if (l.into == Weighed::Into::RAYS) {
                            rays_x[a] = rays_x[a] + l.w;
                        }
                        (l.into == Weighed::Into::LAW ? z_num_terms : x_num_terms)[a] += 1;
                    }
                    for (const auto& [state, tolerance] : c.allowances) {
                        Real& largest = response_allowance[static_cast<std::size_t>(state)];
                        largest = std::max(largest, tolerance);
                    }
                });
            },
            [&] { each([&](const Collector& c) { take_accounts(c); }); },
        };
        for_all(sorts.size(), 1, [&](std::size_t number) { sorts[number](); });
    }

    void Collector::take_accounts(const Collector& c) {
        for (const auto& [key, acc] : c.by_lobe) {
            LobeAccounts& total = by_lobe[key];
            total.weight += acc.weight;
            total.budget += acc.budget;
            total.raw += acc.raw;
            total.stored += acc.stored;
            total.dropped += acc.dropped;
            total.loss += acc.loss;
            total.reference_weight += acc.reference_weight;
            total.reference_budget += acc.reference_budget;
            total.reference_value += acc.reference_value;
        }
        for (const auto sum :
             {&Collector::unrepresented_no_patch, &Collector::unrepresented_no_square, &Collector::first_rays_no_patch,
              &Collector::first_rays_no_square, &Collector::material_weight, &Collector::material_excess,
              &Collector::material_shortfall, &Collector::material_loss, &Collector::z_to_states, &Collector::z_lost,
              &Collector::x_to_states, &Collector::x_lost, &Collector::mass_branches, &Collector::mass_wide,
              &Collector::mass_narrow, &Collector::matter_weight, &Collector::open_weight, &Collector::below_weight}) {
            this->*sum += c.*sum;
        }
        for (const auto count :
             {&Collector::own_plane_hits, &Collector::lines, &Collector::probes, &Collector::crossings,
              &Collector::segments, &Collector::unplaced, &Collector::arrivals, &Collector::law_lost,
              &Collector::law_draws, &Collector::matter_ends, &Collector::open_ends}) {
            this->*count += c.*count;
        }
        response_top = std::max(response_top, c.response_top);
        if (response_fault.empty()) {
            response_fault = c.response_fault;
        }
    }

}  // namespace bolt::detail::tables
