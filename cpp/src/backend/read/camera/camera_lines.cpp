#include "bolt/backend/read/camera/camera_lines.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/numerics.hpp"
#include "bolt/core/query_counts.hpp"
#include "bolt/geometry/polygon.hpp"

namespace bolt {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();

        CarryCamera divided(CarryCamera camera, int lattice) {
            camera.width *= lattice;
            camera.height *= lattice;
            return camera;
        }

    }  // namespace

    FirstMeeting meeting_of(const Carrier& carrier, const PencilMap& map, const std::vector<int>& field_only,
                            const std::vector<RegionEntry>& entries, int p, Vec3 o, Vec3 d, const CellAsked& asked) {
        FirstMeeting m;
        m.origin = o;
        m.direction = d;
        m.inside = map.origin_cell[0];
        const PencilHit& hit = map.hits[0][static_cast<std::size_t>(p)];
        RegionEntry entry;
        int cell = hit.kind == PencilHit::Kind::NONE ? -1 : hit.cell;
        if (map.mode == PencilMode::LINES) {
            // A table's ray answer need not stop at the face where the reader stops.
            Real best = cell < 0 ? INF : hit.distance;
            for (const int c : field_only) {
                const RegionEntry x = region_entry(carrier, c, o, d);
                if (x.distance > 0 && x.distance < best) {
                    best = x.distance;
                    cell = c;
                }
            }
        } else if (!entries.empty()) {
            entry = entries[p];
            if (entry.cell >= 0) {
                cell = entry.cell;
            }
        }
        m.cell = cell;
        if (cell < 0) {
            return m;
        }
        const UnifiedCell& cc = asked ? asked(cell) : carrier.cell(cell);
        // A cell the line ends on (its faces are its visibility) and a cell met at its
        // face (it answers the line itself) are met where the line enters its region.
        if (ends_on_faces(cc) || meets_at_face(cc)) {
            if (cell != m.inside && map.mode == PencilMode::LINES) {
                entry = region_entry(carrier, cell, o, d);
            }
            if (cell != m.inside && entry.face >= 0) {
                m.entered = true;
                m.face = entry.face;
                m.distance = entry.distance;
                m.point = o + m.distance * d;
                m.st = cc.geometry.faces[static_cast<std::size_t>(m.face)].coords(cc.placement.to_local(m.point));
            }
            return m;
        }
        // The face by which the line entered the cell it meets: the crossing of that
        // cell nearest the meeting (a convex region is entered once).
        Real gap = INF;
        for (const PencilCrossing& x : map.crossings[0].of(static_cast<std::size_t>(p))) {
            if (x.cell == cell && x.entering && std::fabs(x.distance - hit.distance) < gap) {
                gap = std::fabs(x.distance - hit.distance);
                m.face = x.face;
            }
        }
        // A crossing names the plane. Reconstruct the same entry for both maps:
        // small differences in interpolated coordinates can change a later branch.
        if (gap < INF) {
            const auto& face = cc.geometry.faces[static_cast<std::size_t>(m.face)];
            const Vec3 normal = face.normal();
            const Real dn = dot(cc.placement.to_local_direction(d), normal);
            if (auto* counts = query_counts()) {
                ++counts->entry_plane.tests;
            }
            if (dn < 0) {
                const Real t = dot(face.origin - cc.placement.to_local(o), normal) / dn;
                if (t > 0 && std::isfinite(t)) {
                    const Vec3 point = o + t * d;
                    const Vec2 st = face.coords(cc.placement.to_local(point));
                    // The map and the reader round directions separately. A plane alone
                    // does not certify that the reader still enters through its polygon.
                    if (!(inside_margin(face.polygon, st) >= 0) ||
                        t - hit.distance > numerics().edge_depth_tolerance * std::max(t, hit.distance)) {
                        return m;
                    }
                    m.entered = true;
                    m.distance = t;
                    m.point = point;
                    m.st = st;
                    if (hit.cell == cell && hit.key_known && hit.kind == PencilHit::Kind::SURFACE) {
                        m.visibility_hint = hit.key;
                    }
                }
            }
        }
        return m;
    }

    CameraLines::CameraLines(const Carrier& carrier, const CarryCamera& camera, int lattice, PencilMode mode,
                             PencilMap& map, PencilCounts& counts, bool proves_sky)
        : carrier_(carrier), map_(map), fine(divided(camera, lattice)), cutter(carrier, fine) {
        if (mode == PencilMode::RASTER) {
            map = raster_camera(carrier, fine, &counts, &entries, proves_sky);
            return;
        }
        map = make_map(carrier, camera_pencil(fine), mode, &counts, true);
        for (int c = 0; c < carrier.count(); ++c) {
            if (carrier.cell(c).rays.present() && ends_on_faces(carrier.cell(c))) {
                field_only.push_back(c);
            }
        }
    }

    void CameraLines::prove_sky(const Reader& reader, ReadStats* stats) {
        sky = reader.certify_first_events(fine.width * fine.height, [&](int q) { return first_meeting(q); }, stats);
    }

    FirstMeeting CameraLines::uncut_meeting(int q, const CellAsked& asked) const {
        return meeting_of(carrier_, map_, field_only, entries, q, fine.position,
                          fine.direction(q % fine.width, q / fine.width), asked);
    }

    FirstMeeting CameraLines::first_meeting(int q, const CellAsked& asked) const {
        FirstMeeting m = uncut_meeting(q, asked);
        m.sky = sky.event(q);
        m.cut = cuts.empty() ? cutter.cut(q % fine.width, q / fine.width, asked) : cuts[static_cast<std::size_t>(q)];
        return m;
    }

    std::vector<int> CameraLines::make_cuts() {
        std::vector<int> lines;
        for (int q = 0; !cutter.empty() && q < fine.width * fine.height; ++q) {
            if (cutter.near(q % fine.width, q / fine.width)) {
                lines.push_back(q);
            }
        }
        cuts.assign(lines.empty() ? 0 : static_cast<std::size_t>(fine.width) * static_cast<std::size_t>(fine.height),
                    {});
        return lines;
    }

}  // namespace bolt
