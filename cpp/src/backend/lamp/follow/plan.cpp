#include "../follow.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "bolt/core/keyed.hpp"

namespace bolt {
    namespace lamp_detail {

        bool field_form(const UnifiedCell& cell) {
            return cell.abilities.has(Ability::SOURCE_FIELD) &&
                   (!cell.source.field.empty() || static_cast<bool>(cell.source.sky));
        }

        std::vector<SourcePlan> plan_sources(const Carrier& carrier, long lines, int direction_side,
                                             const std::vector<SourceCarrier>* carriers, const std::vector<char>* skip,
                                             const std::vector<char>* rest) {
            std::vector<int> cells;
            std::vector<Real> power;
            std::vector<char> cell_rest;
            // The shares are of the power of every source whose lines are lines, a source a
            // pencil draws included: the lines of the others do not depend on how the
            // pencil's are taken.
            Real total = 0.0;
            for (int c = 0; c < carrier.count(); ++c) {
                const UnifiedCell& cell = carrier.cell(c);
                if (!cell.source.emit || (carriers && !carries_rays((*carriers)[static_cast<std::size_t>(c)]))) {
                    continue;
                }
                // THE INVARIANT of a cell of two parts: what is drawn for it is ONLY its ray part (the
                // field part, the sky, is laid as S and never drawn): the plan's share, the lines' total
                // weight and the lines themselves are of the ray part alone, in every branch.
                const bool both = carriers && (*carriers)[static_cast<std::size_t>(c)] == SourceCarrier::BOTH;
                Colour p = both ? cell.source.rays_power : cell.source.bounds.power;
                const Real w = p.x + p.y + p.z;
                if (w > 0.0) {
                    total += w;
                    if (!(skip && (*skip)[static_cast<std::size_t>(c)])) {
                        const bool only_rest = rest && (*rest)[static_cast<std::size_t>(c)];
                        const Colour q = cell.source.rest_power;
                        const Real own = only_rest ? q.x + q.y + q.z : w;
                        // A cell of two parts with no pencil drawn: the lines of its ray part alone.
                        const bool rays_only = both && !only_rest;
                        if (own > 0.0 && (!only_rest || cell.source.emit_rest) &&
                            (!rays_only || cell.source.emit_rays)) {
                            cells.push_back(c);
                            power.push_back(own);
                            cell_rest.push_back(only_rest ? 1 : rays_only ? 2 : 0);
                        }
                    }
                }
            }
            std::vector<SourcePlan> plans;
            long first = 0;
            for (std::size_t i = 0; i < cells.size(); ++i) {
                const Real want = std::max<Real>(1.0, static_cast<Real>(lines) * (power[i] / total));
                SourcePlan plan;
                plan.cell = cells[i];
                plan.first = first;
                plan.rest = cell_rest[i] == 1;
                plan.rays = cell_rest[i] == 2;
                if (direction_side >= 1) {
                    const Real d2 = static_cast<Real>(direction_side) * direction_side;
                    plan.positions = std::max(1, static_cast<int>(std::ceil(std::sqrt(want / d2))));
                    plan.of = static_cast<long>(plan.positions) * plan.positions * direction_side * direction_side;
                } else {
                    plan.of = std::max<long>(1, std::lround(want));
                }
                if (plan.of > std::numeric_limits<int>::max()) {
                    throw std::invalid_argument("lamp side: a source's lines do not fit the count of emit()");
                }
                first += plan.of;
                plans.push_back(plan);
            }
            return plans;
        }

        Line source_line(const UnifiedCell& cell, const SourcePlan& plan, long k, int direction_side,
                         std::uint64_t stream) {
            const auto jitter = [&](std::uint64_t purpose) {
                return keyed_uniform(stream, static_cast<std::uint64_t>(plan.cell), static_cast<std::uint64_t>(k),
                                     purpose);
            };
            Vec2 u, v;
            if (direction_side >= 1) {
                const long d = direction_side, positions = plan.positions;
                const long a = k / (d * d), b = k % (d * d);
                const Real ai = static_cast<Real>(a / positions), aj = static_cast<Real>(a % positions),
                           bi = static_cast<Real>(b / d), bj = static_cast<Real>(b % d);
                u = {(ai + jitter(PURPOSE_EMITTER_U)) / static_cast<Real>(positions),
                     (aj + jitter(PURPOSE_EMITTER_V)) / static_cast<Real>(positions)};
                v = {(bi + jitter(PURPOSE_DIRECTION_U)) / static_cast<Real>(d),
                     (bj + jitter(PURPOSE_DIRECTION_V)) / static_cast<Real>(d)};
            } else {
                u = {jitter(PURPOSE_EMITTER_U), jitter(PURPOSE_EMITTER_V)};
                v = {jitter(PURPOSE_DIRECTION_U), jitter(PURPOSE_DIRECTION_V)};
            }
            return (plan.rest   ? cell.source.emit_rest
                    : plan.rays ? cell.source.emit_rays
                                : cell.source.emit)(static_cast<int>(k), static_cast<int>(plan.of), u, v);
        }

    }  // namespace lamp_detail
}  // namespace bolt
