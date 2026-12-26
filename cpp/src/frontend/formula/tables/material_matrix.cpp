#include "material_matrix.hpp"

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <utility>

#include "../law/formula_phase.hpp"
#include "bolt/core/for_all.hpp"

namespace bolt::detail::tables {

    namespace {

        // The arriving states that one thread takes at a time where each adds up what it has.
        constexpr std::size_t STATES_TOGETHER = 512;

        // Adds to each arriving state's column of the material's matrix the lines of the law that meet it, over the
        // weight that arrived there, by leaving state. A state adds its lines in the order they were taken, so that
        // no sum depends on the threads.
        void matrix_of(std::vector<LawTerm> law, const std::vector<Real>& arrived,
                       std::vector<std::vector<std::pair<int, Colour>>>* matrix) {
            const auto state_of = [](const LawTerm& t) { return static_cast<std::size_t>(t.arriving); };
            std::vector<std::size_t> start(arrived.size() + 1, 0);
            for (const LawTerm& t : law) {
                ++start[state_of(t) + 1];
            }
            std::partial_sum(start.begin(), start.end(), start.begin());
            std::vector<std::size_t> next(start.begin(), start.end() - 1);
            std::vector<LawTerm> by_state(law.size());
            for (const LawTerm& t : law) {
                by_state[next[state_of(t)]++] = t;
            }
            std::vector<LawTerm>().swap(law);
            for_all(arrived.size(), STATES_TOGETHER, [&](std::size_t a) {
                if (!(arrived[a] > 0.0)) {
                    return;
                }
                const auto begin = by_state.begin() + static_cast<std::ptrdiff_t>(start[a]),
                           end = by_state.begin() + static_cast<std::ptrdiff_t>(start[a + 1]);
                std::stable_sort(begin, end, [](const LawTerm& x, const LawTerm& y) { return x.leaving < y.leaving; });
                for (auto at = begin; at != end;) {
                    const int leaving = at->leaving;
                    Colour sum{};
                    for (; at != end && at->leaving == leaving; ++at) {
                        sum = sum + at->w;
                    }
                    (*matrix)[a].push_back({leaving, (1.0 / arrived[a]) * sum});
                }
            });
        }

        // The boxes of a medium whose phase function is not isotropic: B = albedo times the
        // phase function averaged over the squares of the sphere.
        void fill_boxes(const TabledCell& cell, Tau* tau) {
            const SphereSquares sphere(cell.K, cell.counts.l_u);
            const std::vector<std::vector<Real>> F = sphere.scatter_matrix(cell.patches.medium_g());
            const Colour albedo = cell.patches.medium_albedo();
            for (int p = 0; p < cell.patches.count(); ++p) {
                if (!cell.patches.patch(p).box) {
                    continue;
                }
                for (int k = 0; k < sphere.count(); ++k) {
                    auto& column = tau->matrix_z[static_cast<std::size_t>(cell.patches.arriving_first(p) + k)];
                    for (int kp = 0; kp < sphere.count(); ++kp) {
                        const Real f = F[static_cast<std::size_t>(kp)][static_cast<std::size_t>(k)];
                        if (f > 0.0) {
                            column.push_back({cell.patches.leaving_first(p) + kp, f * albedo});
                            tau->matrix_x[static_cast<std::size_t>(cell.patches.arriving_first(p) + k)].push_back(
                                {cell.patches.leaving_first(p) + kp, f * albedo});
                        }
                    }
                }
            }
        }

    }  // namespace

    void fill_matrix(const TabledCell& cell, Sums* sums, Tau* tau) {
        // The material's matrix: a column of B by arriving state, the law's leaving lines
        // over the weight that arrived there; a uniform side's is the patch's own reflectance
        // (Patch::rho), which no line has a part in.
        tau->matrix_x.assign(static_cast<std::size_t>(cell.nA), {});
        tau->matrix_z.assign(static_cast<std::size_t>(cell.nA), {});
        Real rays_sum = 0.0, entry_weight = 0.0;
        for (std::size_t a = 0; a < sums->arrived_x.size(); ++a) {
            rays_sum += (tau->first_rays[a].x + tau->first_rays[a].y + tau->first_rays[a].z) / 3.0;
            entry_weight += sums->arrived_x[a];
        }
        tau->rays_mean = entry_weight > 0.0 ? rays_sum / entry_weight : 0.0;
        for (std::size_t a = 0; a < sums->arrived_x.size(); ++a) {
            tau->first_rays[a] = sums->arrived_x[a] > 0 ? (1.0 / sums->arrived_x[a]) * tau->first_rays[a] : Colour{};
        }
        for (int a = 0; a < cell.nA; ++a) {
            const int p = cell.patches.patch_of_arriving(a);
            const Patch& P = cell.patches.patch(p);
            if (P.uniform) {
                tau->matrix_x[static_cast<std::size_t>(a)].push_back({cell.patches.leaving_first(p), P.rho});
                tau->matrix_z[static_cast<std::size_t>(a)].push_back({cell.patches.leaving_first(p), P.rho});
            }
        }
        if (cell.patches.sigma() > 0.0 && cell.patches.medium_g() != 0.0) {
            fill_boxes(cell, tau);
        }
        matrix_of(std::move(sums->law), sums->arrived_z, &tau->matrix_z);
        matrix_of(std::move(sums->law_x), sums->arrived_x, &tau->matrix_x);
    }

    void find_mixed(const TabledCell& cell, Tau* tau) {
        tau->in_mixed.assign(static_cast<std::size_t>(cell.nin), 0.0);
        const auto column_top = [&](const std::vector<std::pair<int, Colour>>& column) {
            Colour sum{};
            for (const auto& [l, b] : column) {
                sum = sum + b;
            }
            return sum;
        };
        std::vector<Colour> top_x(static_cast<std::size_t>(cell.nA)), top_z(static_cast<std::size_t>(cell.nA));
        for_all(static_cast<std::size_t>(cell.nA), STATES_TOGETHER, [&](std::size_t a) {
            top_x[a] = column_top(tau->matrix_x[a]);
            top_z[a] = column_top(tau->matrix_z[a]);
        });
        for (int a = 0; a < cell.nA; ++a) {
            const Colour x = top_x[static_cast<std::size_t>(a)], z = top_z[static_cast<std::size_t>(a)];
            tau->b_x_worst = std::max({tau->b_x_worst, x.x, x.y, x.z});
            tau->b_z_worst = std::max({tau->b_z_worst, z.x, z.y, z.z});
        }
        for (int i = 0; i < cell.nin; ++i) {
            const Column& col = tau->in_columns[static_cast<std::size_t>(i)];
            Colour mixed{}, rays{}, passage{};
            for (std::size_t k = 0; k < col.arrive.size(); ++k) {
                mixed = mixed + col.arrive_tau[k] * top_x[static_cast<std::size_t>(col.arrive[k])];
                rays = rays + col.arrive_tau[k] * tau->first_rays[static_cast<std::size_t>(col.arrive[k])];
            }
            for (const Real v : col.out_tau) {
                passage = passage + Colour{v, v, v};
            }
            tau->in_mixed[static_cast<std::size_t>(i)] = std::max({mixed.x, mixed.y, mixed.z});
            tau->rays_worst = std::max({tau->rays_worst, rays.x, rays.y, rays.z});
            const Colour sent = passage + mixed + rays;
            tau->sent_worst = std::max({tau->sent_worst, sent.x, sent.y, sent.z});
        }
    }

}  // namespace bolt::detail::tables
