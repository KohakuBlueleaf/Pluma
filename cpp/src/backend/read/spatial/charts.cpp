#include "charts.hpp"

#include <map>
#include <mutex>

#include "lattice_fit.hpp"

namespace bolt {

    using namespace spatial_detail;

    namespace {

        struct Fit {
            Grid grid;
            Real pitch;
            SurfaceMetric metric;
            // The chart's low end: the polynomial of a node is in the offset from it, in units of the pitch.
            Vec3 origin{};
            Triple physical(Vec3 p) const {
                return {(p.x - origin.x) / pitch, (p.y - origin.y) / pitch, (p.z - origin.z) / pitch};
            }
            bool build(const SurfaceChart& chart, FitWork& work) {
                pitch = chart.pitch;
                metric = chart.metric;
                if (!(pitch > 0) || chart.points.empty())
                    return false;
                origin = chart.points.front().position;
                for (const auto& p : chart.points)
                    origin = {std::min(origin.x, p.position.x), std::min(origin.y, p.position.y),
                              std::min(origin.z, p.position.z)};
                std::vector<FitSample> source;
                for (const auto& p : chart.points)
                    source.push_back({chart.map(p.position), p.area, p.irradiance});
                if (!grid.prepare(source, work))
                    return false;
                return fit_nodes(grid, source, work,
                                 [&](std::size_t i, const Triple&) { return physical(chart.points[i].position); });
            }
            bool value(Vec3 q, Colour& E, FitWork& work) const {
                Triple sum{};
                Real mass = 0;
                const auto u = metric.lattice(q, pitch);
                const auto x = physical(q);
                for (int j = 0; j < 3; j++)
                    if (!(std::abs(u[j]) <= INDEX_LIMIT))
                        return false;
                grid.visit(u, work, [&](const Node& n, const Triple&, Real w) {
                    if (!(n.mass > 0))
                        return;
                    mass += w;
                    work.operations += 43;
                    for (int c = 0; c < 3; c++)
                        sum[c] += w * std::max(Real(0), n.mean[c] + n.limit[c] * n.delta(x, c));
                });
                if (!(mass > 0))
                    return false;
                E = {Real(sum[0] / mass), Real(sum[1] / mass), Real(sum[2] / mass)};
                return std::isfinite(E.x + E.y + E.z);
            }
        };

    }  // namespace

    struct SurfaceCharts::Made {
        OfCell light;
        std::once_flag once;
        // By the chart's id, and by arriving state the chart that holds it.
        std::map<int, Fit> charts;
        std::map<int, const Fit*> of_state;
    };

    SurfaceCharts::SurfaceCharts(const Carrier& cells, const std::vector<OfCell>& light)
        : cells_(cells), made_(static_cast<std::size_t>(cells.count())) {
        for (std::size_t c = 0; c < made_.size() && c < light.size(); ++c) {
            const Abilities& abilities = cells.cell(static_cast<int>(c)).abilities;
            if (light[c].arriving != nullptr && abilities.has(Ability::SURFACE_CUBATURE) &&
                abilities.surface_cubature) {
                made_[c] = std::make_unique<Made>();
                made_[c]->light = light[c];
            }
        }
    }

    SurfaceCharts::~SurfaceCharts() = default;

    const SurfaceCharts::Made* SurfaceCharts::fitted(int cell, ReadStats& stats) const {
        const auto c = static_cast<std::size_t>(cell);
        if (cell < 0 || c >= made_.size() || !made_[c]) {
            return nullptr;
        }
        Made& of = *made_[c];
        // What the fit took is counted for the call that made it.
        std::call_once(of.once, [&] {
            static const std::vector<Colour> no_mean;
            static const std::vector<char> all_known;
            FitWork work;
            for (const SurfaceChart& chart : cells_.cell(cell).abilities.surface_cubature(
                     *of.light.arriving, *of.light.slopes, of.light.mean != nullptr ? *of.light.mean : no_mean,
                     of.light.open != nullptr ? *of.light.open : all_known)) {
                Fit fit;
                if (!fit.build(chart, work)) {
                    continue;
                }
                const Fit& stored = of.charts.emplace(chart.id, std::move(fit)).first->second;
                for (const int state : chart.arrivals) {
                    of.of_state.emplace(state, &stored);
                }
            }
            stats.spatial_nodes += work.nodes;
            stats.spatial_links += work.links;
            stats.spatial_rotations += work.rotations;
            stats.spatial_operations += work.operations;
        });
        return &of;
    }

    std::vector<KeptChart> SurfaceCharts::kept() const {
        std::vector<KeptChart> out;
        for (std::size_t c = 0; c < made_.size(); ++c) {
            if (!made_[c]) {
                continue;
            }
            for (const auto& [id, fit] : made_[c]->charts) {
                KeptChart chart{static_cast<int>(c), id, fit.pitch, fit.origin, fit.metric, {}, {}, {}, {}};
                for (std::size_t j = 0; j < 3; ++j) {
                    chart.low[j] = fit.grid.low[j];
                    chart.size[j] = fit.grid.size[j];
                }
                for (const Node& n : fit.grid.nodes) {
                    chart.nodes.push_back({n.mass, n.centre, n.mean, n.limit, n.gradient});
                }
                for (const auto& [state, of] : made_[c]->of_state) {
                    if (of == &fit) {
                        chart.states.push_back(state);
                    }
                }
                out.push_back(std::move(chart));
            }
        }
        return out;
    }

    SurfaceCharts::Answer SurfaceCharts::value(int cell, int arriving, Vec3 x, Colour* irradiance,
                                               ReadStats& stats) const {
        const Made* const of = fitted(cell, stats);
        if (of == nullptr) {
            return Answer::NO_CHART;
        }
        const auto found = of->of_state.find(arriving);
        if (found == of->of_state.end()) {
            return Answer::NO_CHART;
        }
        FitWork work;
        const bool given = found->second->value(x, *irradiance, work);
        stats.spatial_operations += work.operations;
        return given ? Answer::GIVEN : Answer::NO_NODE;
    }

    Real SurfaceCharts::pitch(int cell, int chart, ReadStats& stats) const {
        const Made* const of = fitted(cell, stats);
        if (of == nullptr) {
            return 0;
        }
        const auto found = of->charts.find(chart);
        return found == of->charts.end() ? Real(0) : found->second.pitch;
    }

}  // namespace bolt
