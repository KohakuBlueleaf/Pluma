#include "bolt/backend/read/lights.hpp"

#include <cmath>

#include "bolt/core/numerics.hpp"
#include "own_shadow.hpp"

namespace bolt {

    namespace {

        // Overflow means the list is incomplete, not that a fully covering opaque
        // plane ceased to block the segment. Only make a one-sided shadow proof.
        bool opaque_crossing(const PencilMap& map, const LookupResult& hit, Vec3 x, Vec3 target, Vec3 centre,
                             Real radius) {
            if (!hit.covered || map.cells.empty() || map.pencil.views[hit.view].kind != PencilKind::PARALLEL) {
                return false;
            }
            const auto& cell = map.cells[hit.view].at(hit.i, hit.j);
            if (!cell.overflow) {
                return false;
            }
            // Nearest-index lookup can clamp at a shifted border. Check both projected
            // endpoints belong to the cell for which coverage was certified.
            const auto& view = map.pencil.views[hit.view];
            const auto inside = [&](Vec3 pos) {
                const Vec3 rel = pos - view.origin;
                const Real a = dot(rel, view.ax) / dot(view.ax, view.ax);
                const Real b = dot(rel, view.ay) / dot(view.ay, view.ay);
                return std::abs(a - view.coord_a(static_cast<Real>(hit.i))) < view.half_a() &&
                       std::abs(b - view.coord_b(static_cast<Real>(hit.j))) < view.half_b();
            };
            if (!(radius > 0) || !inside(x) || !inside(target))
                return false;
            // Bound the rounding of the coplanar merge by the enclosing scene sphere.
            const Real bound = radius + std::max(length(centre), length(centre - view.origin));
            const Real scale = length(x) + length(target) + std::max(length(x), length(target)) + bound;
            for (int i = 0; i < cell.count; ++i) {
                const auto& plane = cell.plane[i];
                if (!plane.covered || plane.varies || plane.cover != 1) {
                    continue;
                }
                const Real margin = numerics().pencil_distance_round * (scale + std::abs(plane.offset));
                const Real a = dot(plane.normal, x) - plane.offset;
                const Real b = dot(plane.normal, target) - plane.offset;
                if ((a > margin && b < -margin) || (a < -margin && b > margin)) {
                    return true;
                }
            }
            return false;
        }

    }  // namespace

    Colour LightMaps::visibility(int s, std::size_t k, int e, const Answer& a, Vec3 xw, std::uint64_t key,
                                 PencilLookupCounts* counts, ReadStats* stats, bool classify_only, SkyVerdict sky,
                                 EventShadows* shadows) const {
        const SourcePencil& sp = carrier_.cell(s).source.pencils[k];
        const auto& pencil = *maps_[static_cast<std::size_t>(s)][k];
        Colour transmittance{};
        if (sky.centre != 0) {
            // Proven for the point (7.3): what the look-up gives, SEEN with no factor or HIDDEN.
            if (sky.centre > 0) {
                transmittance = {1.0, 1.0, 1.0};
            }
        } else {
            const PencilTriangleId own{e, a.visibility.key};
            const LookupResult hit = visible(pencil, carrier_, xw, &own);
            ++counts->asked;
            if (hit.sight == Sight::SEEN) {
                ++counts->seen;
                transmittance = {hit.factor, hit.factor, hit.factor};
            } else if (hit.sight == Sight::HIDDEN) {
                ++counts->hidden;
            } else if (classify_only) {
                // A centre test must not certify a whole patch.
                ++counts->unsure;
                return {};
            } else {
                const auto view = hit.covered ? hit.view : 0;
                const auto& v = pencil.pencil.views[view];
                const Vec3 target = pencil_target(v, xw);
                if (opaque_crossing(pencil, hit, xw, target, carrier_.cell(s).placement.to_world(sp.centre),
                                    sp.radius)) {
                    ++counts->hidden;
                } else {
                    ++counts->unsure;
                    ++counts->by_reason[static_cast<int>(hit.why)];
                    const int target_cell =
                        v.kind == PencilKind::PERSPECTIVE ? pencil.origin_cell[view] : carrier_.inside(target);
                    transmittance = general_transmittance(carrier_, e, xw, target, target_cell, key);
                }
            }
        }
        const auto& field = edges_[static_cast<std::size_t>(s)];
        const auto& bins = bins_[static_cast<std::size_t>(s)];
        const bool ramped = direct_.form == DirectForm::RAMP || k >= bins.size() || bins[k].group < 0;
        // No change of what the lines meet is within the ramp's reach of the point (7.3): the ramp gives t.
        if (!sky.clear && edge_ramp_ && ramped && k < field.size() && !field[k].empty() &&
            transmittance.x == transmittance.y && transmittance.y == transmittance.z &&
            (transmittance.x == 0.0 || transmittance.x == 1.0)) {
            const Real share = ramp(field[k], *maps_[static_cast<std::size_t>(s)][k], sp, xw, transmittance.x, e, a,
                                    classify_only, stats, shadows);
            transmittance = {share, share, share};
        }
        return transmittance;
    }

}  // namespace bolt
