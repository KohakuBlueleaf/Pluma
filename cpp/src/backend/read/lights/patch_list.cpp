#include "bolt/backend/read/lights.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/core/numerics.hpp"
#include "bolt/geometry/triangle_coordinates.hpp"

namespace bolt {

    // The beams entered for the event: those that face the surface (the direction toward the light is on the
    // side of the geometric normal), carry light, and that the per-patch list leaves to the look-up.
    void LightMaps::sky_enter(int e, const Answer& a, Vec3 xw, std::uint64_t key, ReadStats* stats,
                              std::uint64_t* entered) const {
        const UnifiedCell& E = carrier_.cell(e);
        if (!E.rays.kernel) {
            return;
        }
        const Vec3 normal = E.placement.to_world_direction(a.visibility.geometric_normal);
        const int axis = normal.x != 0 ? 0 : (normal.y != 0 ? 1 : 2);
        for (const int s : cells_) {
            const UnifiedCell& S = carrier_.cell(s);
            for (std::size_t k = 0; k < S.source.pencils.size(); ++k) {
                const int beam = sky_index_[static_cast<std::size_t>(s)][k];
                if (beam < 0) {
                    continue;
                }
                const SourcePencil& sp = S.source.pencils[k];
                const Vec3 toward = S.placement.to_world_direction(-1.0 * sp.axis);
                const bool dark = sp.strength.x <= 0 && sp.strength.y <= 0 && sp.strength.z <= 0;
                if (dark || !(toward[axis] * normal[axis] > 0)) {
                    continue;
                }
                const PatchState state =
                    patch_split_ > 0 ? patch_state(s, k, e, a, xw, key, stats) : PatchState::UNKNOWN;
                if (state != PatchState::LIT && state != PatchState::SHADOW) {
                    entered[static_cast<std::size_t>(beam / 64)] |= std::uint64_t(1) << (beam % 64);
                }
            }
        }
    }

    LightMaps::PatchState LightMaps::patch_state(int s, std::size_t k, int e, const Answer& a, Vec3 xw,
                                                 std::uint64_t key, ReadStats* stats) const {
        const auto& field = edges_[static_cast<std::size_t>(s)];
        if (k >= field.size() || field[k].empty()) {
            return PatchState::MIXED;
        }
        const UnifiedCell& E = carrier_.cell(e);
        if (!E.abilities.has(Ability::LENDS_TRIANGLES)) {
            return PatchState::MIXED;
        }
        const auto& place = E.abilities.triangles.mesh(E.geometry).place;
        const auto found = place.find(a.visibility.key);
        if (found == place.end()) {
            return PatchState::MIXED;
        }
        const LentTriangle& lt = E.abilities.triangles[static_cast<std::size_t>(found->second)];
        const Vec3 w0 = E.placement.to_world(lt.p[0]), w1 = E.placement.to_world(lt.p[1]),
                   w2 = E.placement.to_world(lt.p[2]);
        // The point's barycentric coordinates in the triangle, and the patch they fall in.
        const Vec3 e1 = w1 - w0, e2 = w2 - w0, d = xw - w0;
        const auto coords = triangle_coordinates(e1, e2, d);
        if (!coords || coords->x < 0 || coords->y < 0 || coords->x + coords->y > 1) {
            return PatchState::MIXED;
        }
        const Real b1 = coords->x, b2 = coords->y;
        const int n = patch_split_;
        const Real u = b1 * n, v = b2 * n;
        const int i = std::clamp(static_cast<int>(std::floor(u)), 0, n - 1);
        const int j = std::clamp(static_cast<int>(std::floor(v)), 0, n - 1);
        const bool down = (u - i) + (v - j) > 1.0;
        const std::uint32_t tile = static_cast<std::uint32_t>((i * n + j) * 2 + (down ? 1 : 0));
        const PatchKey pk{e, a.visibility.key, tile};
        std::atomic<std::uint8_t>* states = nullptr;
        {
            PatchShard& shard = shards_[PatchKeyHash{}(pk) % PATCH_SHARDS];
            std::lock_guard<std::mutex> lock(shard.mutex);
            auto it = shard.tiles.find(pk);
            if (it == shard.tiles.end()) {
                std::unique_ptr<std::atomic<std::uint8_t>[]> made(new std::atomic<std::uint8_t>[pencil_total_]);
                for (std::size_t q = 0; q < pencil_total_; ++q) {
                    made[q].store(0, std::memory_order_relaxed);
                }
                it = shard.tiles.emplace(pk, std::move(made)).first;
            }
            states = it->second.get();
        }
        const std::size_t g = pencil_base_[static_cast<std::size_t>(s)] + k;
        const std::uint8_t known = states[g].load(std::memory_order_relaxed);
        if (known != 0) {
            return static_cast<PatchState>(known);
        }
        // The probes: the patch's corners, edge middles and centre, in the barycentric lattice.
        // Up: (i, j), (i + 1, j), (i, j + 1). Down: (i + 1, j + 1), (i, j + 1), (i + 1, j).
        Real pu[3], pv[3];
        if (!down) {
            pu[0] = i;
            pv[0] = j;
            pu[1] = i + 1.0;
            pv[1] = j;
            pu[2] = i;
            pv[2] = j + 1.0;
        } else {
            pu[0] = i + 1.0;
            pv[0] = j + 1.0;
            pu[1] = i;
            pv[1] = j + 1.0;
            pu[2] = i + 1.0;
            pv[2] = j;
        }
        std::array<Vec3, 7> probes;
        {
            std::array<Vec3, 3> corner;
            for (int q = 0; q < 3; ++q) {
                corner[q] = w0 + (pu[q] / n) * e1 + (pv[q] / n) * e2;
            }
            probes[0] = corner[0];
            probes[1] = corner[1];
            probes[2] = corner[2];
            probes[3] = 0.5 * (corner[0] + corner[1]);
            probes[4] = 0.5 * (corner[1] + corner[2]);
            probes[5] = 0.5 * (corner[2] + corner[0]);
            probes[6] = (1.0 / 3.0) * (corner[0] + corner[1] + corner[2]);
        }
        const PencilMap& map = *maps_[static_cast<std::size_t>(s)][k];
        const SourcePencil& sp = carrier_.cell(s).source.pencils[k];
        const bool parallel = sp.shape == SourcePencil::Shape::PARALLEL;
        // ONE look-up, at the patch's centre (by the look-up and the ramp as a point is); the other
        // probes are read from the map's own cells (no look-up): the lattice cell of each probe holds
        // the same state against the plane of the receiver's triangle.
        PatchState state = PatchState::UNKNOWN;
        {
            PencilLookupCounts counts;
            const Colour t = visibility(s, k, e, a, probes[6], key, &counts, stats, true);
            stats->map_asked += counts.asked;
            stats->map_seen += counts.seen;
            stats->map_hidden += counts.hidden;
            stats->patch_unsure += counts.unsure;
            ++stats->patch_probes;
            state = counts.unsure > 0                          ? PatchState::MIXED
                    : (t.x == 1.0 && t.y == 1.0 && t.z == 1.0) ? PatchState::LIT
                    : (t.x == 0.0 && t.y == 0.0 && t.z == 0.0) ? PatchState::SHADOW
                                                               : PatchState::MIXED;
        }
        std::size_t vw = map.pencil.views.size();
        Real fi[7], fj[7], depth_max = 0.0;
        if (state != PatchState::MIXED) {
            const Vec3 normal = normalize(cross(e1, e2));
            for (int q = 6; q >= 0 && state != PatchState::MIXED; --q) {
                bool placed = false;
                for (std::size_t w = 0; w < map.pencil.views.size() && !placed; ++w) {
                    if (q < 6 && w != vw) {
                        continue;
                    }
                    const PencilView& pv = map.pencil.views[w];
                    Real a_, b_, depth;
                    if (parallel) {
                        const Vec3 foot = probes[q] - dot(probes[q] - pv.origin, pv.forward) * pv.forward - pv.origin;
                        a_ = dot(foot, pv.ax) / dot(pv.ax, pv.ax);
                        b_ = dot(foot, pv.ay) / dot(pv.ay, pv.ay);
                        depth = dot(probes[q] - pv.origin, pv.forward);
                    } else {
                        const Vec3 dd = probes[q] - pv.origin;
                        const Real f = dot(dd, pv.forward);
                        if (!(f > 0.0)) {
                            continue;
                        }
                        a_ = dot(dd, pv.ax) / (f * dot(pv.ax, pv.ax));
                        b_ = dot(dd, pv.ay) / (f * dot(pv.ay, pv.ay));
                        depth = length(dd);
                    }
                    if (!pv.in_face(a_, b_)) {
                        continue;
                    }
                    vw = w;
                    fi[q] = pv.index_i(a_);
                    fj[q] = pv.index_j(b_);
                    depth_max = std::max(depth_max, depth);
                    placed = true;
                    if (q < 6) {
                        // The probe's cell against the plane of the receiver's triangle: the same
                        // state as the centre's.
                        const int ci = std::clamp(static_cast<int>(std::floor(fi[q] + 0.5)), 0, pv.width - 1);
                        const int cj = std::clamp(static_cast<int>(std::floor(fj[q] + 0.5)), 0, pv.height - 1);
                        const Vec3 start = parallel ? pv.start(ci, cj) : pv.origin;
                        const Vec3 along = parallel ? pv.forward : pv.direction(ci, cj);
                        const Real across_normal = dot(along, normal);
                        if (std::abs(across_normal) < numerics().edge_normal_usable) {
                            state = PatchState::MIXED;
                            break;
                        }
                        const Real plane_depth = dot(w0 - start, normal) / across_normal;
                        const Real tol = numerics().edge_depth_tolerance * std::abs(plane_depth);
                        const bool lit = map.at(w, ci, cj).distance >= plane_depth - tol;
                        if (lit != (state == PatchState::LIT)) {
                            state = PatchState::MIXED;
                        }
                    }
                }
                if (!placed) {
                    state = PatchState::MIXED;
                }
            }
        }
        if (state != PatchState::MIXED) {
            // No change of what the lines meet within the footprint, and beyond it the ramp's reach
            // and a cell and a half.
            const EdgeField& f = field[k][vw];
            const PencilView& pv = map.pencil.views[vw];
            Real ci = 0.0, cj = 0.0;
            for (int q = 0; q < 7; ++q) {
                ci += fi[q] / 7.0;
                cj += fj[q] / 7.0;
            }
            Real spread = 0.0;
            for (int q = 0; q < 7; ++q) {
                spread = std::max(spread, std::hypot(fi[q] - ci, fj[q] - cj));
            }
            const int ii = std::clamp(static_cast<int>(std::floor(ci + 0.5)), 0, f.width - 1);
            const int jj = std::clamp(static_cast<int>(std::floor(cj + 0.5)), 0, f.height - 1);
            const std::size_t at = static_cast<std::size_t>(jj) * f.width + ii;
            if (f.partner[at] >= 0) {
                const Real nearest =
                    std::sqrt(static_cast<Real>(f.dx[at]) * f.dx[at] + static_cast<Real>(f.dy[at]) * f.dy[at]);
                // The ramp's reach in cells: PARALLEL half the diagonal of the model square,
                // a point's cube half of the spacing's angle at the nearest
                // blocker seen in the change.
                Real reach;
                const Real cell_size = pv.step_a() * length(pv.ax);
                if (parallel) {
                    reach = std::sqrt(Real(2)) * Real(0.5) * depth_max * sp.width / cell_size;
                } else {
                    const int sx = std::clamp(ii + f.dx[at], 0, f.width - 1),
                              sy = std::clamp(jj + f.dy[at], 0, f.height - 1);
                    const Real blocker =
                        std::min(map.at(vw, sx, sy).distance,
                                 map.at(vw, f.partner[at] % f.width, f.partner[at] / f.width).distance);
                    reach =
                        std::isfinite(blocker) && blocker > 0.0 ? 0.5 * sp.spacing / blocker * 3.0 / cell_size : 0.0;
                }
                if (!(nearest > spread + 1.5 + reach)) {
                    state = PatchState::MIXED;
                }
            }
        }
        if (state == PatchState::UNKNOWN) {
            state = PatchState::MIXED;
        }
        states[g].store(static_cast<std::uint8_t>(state), std::memory_order_relaxed);
        return state;
    }

}  // namespace bolt
