// The sky that the solve's looks met, for the read's own draws (docs/gaze.md 7).
#include <algorithm>

#include "bolt/backend/read/entry_light.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/squares.hpp"
#include "../demand/entry_groups.hpp"

namespace bolt::gaze {

    std::unique_ptr<const front::SkySeen> seen_sky(const World& world, const Carrier& carrier, const Handed& handed,
                                                   const Region& region, const GazeCounts& counts) {
        const auto light = [](Colour c) { return c.x + c.y + c.z; };
        std::unordered_map<int, std::vector<front::SkySeen::Open>> open;
        const int side = counts.look_side;
        int most = 1;
        bool any = false;
        // One entry, with the part `share` of what the relation found.
        const auto add = [&](const Relation& relation, Port in, Real share) {
            const auto c = static_cast<std::size_t>(in.cell), entry = static_cast<std::size_t>(in.entry);
            const CellEntries& entries = handed.scene.cell_entries[c];
            const EntryRef ref = entries.in_ref[entry];
            Real known = 0;
            for (const SkySeen& s : relation.sky) {
                open[in.cell].push_back({ref.piece, s.direction, share * s.measure});
                known += share * s.measure * light(world.sky(s.direction));
            }
            any = any || !relation.sky.empty();
            const UnifiedCell& cell = carrier.cell(in.cell);
            const int K = cell.geometry.K;
            most = std::max(most, K);
            if (relation.by == Through::NONE || !(relation.through > 0)) {
                return;
            }
            // The sky through a cell it sees, whose way is not kept: over the whole square, and no more than the light
            // that arrives there and is not yet explained.
            const Real arrives = light(in_light(handed.solution, handed.scene.numbering, c, in.entry));
            const Real most_of_it = relation.by == Through::LINES ? share * light(relation.sky_by_lines)
                                                                  : std::max(arrives - known, Real(0));
            const bolt::Frame frame =
                cell.geometry.faces[static_cast<std::size_t>(entries.pieces[static_cast<std::size_t>(ref.piece)].face)]
                    .frame();
            std::vector<Vec3> ways;
            Real sky = 0;
            for (int b = 0; b < side; ++b) {
                for (int a = 0; a < side; ++a) {
                    const Vec2 u{
                        (static_cast<Real>(ref.square % K * side + a) + Real(0.5)) / static_cast<Real>(K * side),
                        (static_cast<Real>(ref.square / K * side + b) + Real(0.5)) / static_cast<Real>(K * side)};
                    ways.push_back(
                        cell.placement.to_world_direction(Real(-1) * face_square_direction(frame, u, false)));
                    sky += light(world.sky(ways.back())) / static_cast<Real>(side * side);
                }
            }
            const Real measure = sky > 0 ? std::min(share * relation.through, most_of_it / sky) : Real(0);
            if (measure > 0) {
                for (const Vec3 way : ways) {
                    open[in.cell].push_back({ref.piece, way, measure / static_cast<Real>(side * side)});
                }
            }
        };
        // The relations of a cell come one after the other.
        int grouped = -1;
        EntryGroups groups;
        for (const auto& [in, relation] : region.relations) {
            if (in.cell != grouped) {
                grouped = in.cell;
                groups = groups_of(region, in.cell, handed.scene.cell_entries[static_cast<std::size_t>(in.cell)]);
            }
            groups.over(in.entry, [&](int entry, Real share) { add(relation, {in.cell, entry}, share); });
        }
        if (!any) {
            return nullptr;
        }
        return std::make_unique<const front::SkySeen>(
            carrier, handed.scene.cell_entries, most * side, [open = std::move(open)](int cell) {
                const auto found = open.find(cell);
                return found == open.end() ? std::vector<front::SkySeen::Open>{} : found->second;
            });
    }

}  // namespace bolt::gaze
