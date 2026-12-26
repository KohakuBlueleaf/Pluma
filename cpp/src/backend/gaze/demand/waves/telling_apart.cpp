#include "telling_apart.hpp"

#include <optional>
#include <utility>

#include "../lamp_nodes.hpp"
#include "../operator_levels.hpp"

namespace bolt::gaze {

    Region find_region_apart(World& world, const Measurement& measurement, const GazeCounts& counts,
                             const std::map<int, CellCut>* fixed, const StandsStill& stands_still) {
        // By cell and entry whose row stands on a node: where its points stand.
        std::map<int, std::map<int, KeptLook>> kept;
        const auto keep = [&](const Looking& looking, std::vector<std::vector<Opening>>& openings,
                              const std::vector<Real>& measures) {
            const auto of = kept.find(looking.face.cell);
            for (std::size_t k = 0; k < looking.in.size(); ++k) {
                const int entry = looking.in[k].entry;
                if (!openings[k].empty()) {
                    kept[looking.face.cell][entry] = {
                        looking.level, measures[k], looking.demand[k], {}, std::move(openings[k])};
                } else if (of != kept.end()) {
                    of->second.erase(entry);
                }
            }
        };
        LookCounts looks;
        ApartTransport transport;
        transport.fixed = fixed;
        transport.asset = [&](int cell) -> const Asset& { return world.asset(cell); };
        transport.is_node = [&](int c) { return world.tree()->is_node(c); };
        transport.spans = [&](int cell, Vec3 middle, Real side) {
            return side > counts.pixel * length(world.cell(cell).placement.to_world(middle) - counts.eye);
        };
        transport.open = [&](const std::vector<int>& nodes) {
            std::vector<char> now = world.open_nodes();
            for (const int c : nodes) {
                now[static_cast<std::size_t>(c)] = 1;
            }
            world.open(now);
        };
        transport.look_out = [&](const std::vector<Looking>& asked, std::map<Port, Relation>* before) {
            std::vector<std::vector<std::vector<Opening>>> openings;
            std::vector<std::vector<Real>> measures;
            if (before->empty()) {
                std::vector<std::vector<Relation>> made = look_out(world, asked, counts, &looks, &openings, &measures);
                for (std::size_t n = 0; n < made.size(); ++n) {
                    keep(asked[n], openings[n], measures[n]);
                }
                return made;
            }
            std::vector<std::vector<Relation>> found(asked.size());
            std::vector<Looking> anew;
            std::vector<KeptLook*> on;
            std::vector<std::pair<std::size_t, std::size_t>> place, place_on;
            for (std::size_t n = 0; n < asked.size(); ++n) {
                found[n].resize(asked[n].in.size());
                Looking lacks{asked[n].face, {}, {}, asked[n].level};
                // (Only a cell that has a row on a node that opened has looks to go on with.)
                const auto rows = before->lower_bound({asked[n].face.cell, 0});
                const auto points_of = kept.find(asked[n].face.cell);
                const bool goes_on =
                    rows != before->end() && rows->first.cell == asked[n].face.cell && points_of != kept.end();
                for (std::size_t k = 0; k < asked[n].in.size(); ++k) {
                    const Port in = asked[n].in[k];
                    const auto row = goes_on ? before->find(in) : before->end();
                    const auto points =
                        goes_on ? points_of->second.find(in.entry) : std::map<int, KeptLook>::iterator{};
                    // (A block that was divided in the same wave looks out anew.)
                    if (row != before->end() && points != points_of->second.end() &&
                        points->second.level == asked[n].level) {
                        points->second.relation = std::move(row->second);
                        points->second.demand = asked[n].demand[k];
                        on.push_back(&points->second);
                        place_on.push_back({n, k});
                        continue;
                    }
                    lacks.in.push_back(in);
                    lacks.demand.push_back(asked[n].demand[k]);
                    place.push_back({n, k});
                }
                if (!lacks.in.empty()) {
                    anew.push_back(std::move(lacks));
                }
            }
            before->clear();
            look_on(world, on, [&](int c) { return !world.stands(c); }, counts, &looks);
            for (std::size_t k = 0; k < on.size(); ++k) {
                found[place_on[k].first][place_on[k].second] = std::move(on[k]->relation);
            }
            std::vector<std::vector<Relation>> made = look_out(world, anew, counts, &looks, &openings, &measures);
            std::size_t next = 0;
            for (std::size_t n = 0; n < made.size(); ++n) {
                keep(anew[n], openings[n], measures[n]);
                for (std::size_t k = 0; k < made[n].size(); ++k) {
                    const auto [a, b] = place[next++];
                    found[a][b] = std::move(made[n][k]);
                }
            }
            return found;
        };
        std::optional<LampNodes> lamps;
        if (fixed == nullptr && !measurement.receivers.empty()) {
            lamps.emplace(world, measurement);
            transport.lamp_nodes = [&] { return lamps->standing(); };
            transport.lamp_nodes_in = [&](int node) -> const std::vector<int>& { return lamps->inside(node); };
            transport.closed = [&](int node) { return lamps->closed(node); };
            transport.saving_nothing = [&]() -> const std::vector<int>& { return lamps->saving_nothing(); };
        }
        Region region = waves_apart(transport, measurement, counts, stands_still);
        region.looks = looks;
        return region;
    }

}  // namespace bolt::gaze
