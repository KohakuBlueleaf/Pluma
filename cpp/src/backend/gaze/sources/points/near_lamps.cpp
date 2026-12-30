#include "near_lamps.hpp"

#include <algorithm>

#include "bolt/core/squares.hpp"
#include "../../in_parallel.hpp"

namespace bolt::gaze {

    namespace {

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        Colour demand_of(const CellEntries& entries, std::size_t piece, const std::vector<Colour>& w) {
            const EntryGroup& group = entries.in_group[piece];
            Colour d{};
            for (int i = group.first; i < group.first + group.count; ++i) {
                d = d + entries.in_measure[static_cast<std::size_t>(i)] * w.at(static_cast<std::size_t>(i));
            }
            return d;
        }

        // The lamps near some pieces of a face taken together. Their assets are not asked for: such a lamp can stand
        // behind a wall.
        std::set<int> near_pieces(World& world, int cell, const std::vector<int>& pieces, Real span) {
            const std::vector<EntryPiece>& all = world.asset(cell).entries.pieces;
            const UnifiedCell& c = world.cell(cell);
            const FaceGeometry& g =
                c.geometry.faces[static_cast<std::size_t>(all[static_cast<std::size_t>(pieces.front())].face)];
            Vec3 lo{}, hi{};
            bool first = true;
            for (const int k : pieces) {
                for (const Polygon& polygon : all[static_cast<std::size_t>(k)].polygons) {
                    for (const Vec2& st : polygon) {
                        const Vec3 p = c.placement.to_world(g.point(st));
                        lo = first ? p : Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                        hi = first ? p : Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                        first = false;
                    }
                }
            }
            std::vector<World::SourceItem> found;
            world.sources_near(lo, hi, c.placement.to_world_direction(g.normal()), span, &found);
            std::set<int> near;
            for (const World::SourceItem& item : found) {
                if (item.cell != cell && world.cell(item.cell).geometry.has_region()) {
                    near.insert(item.cell);
                }
            }
            return near;
        }

    }  // namespace

    NearLamps::NearLamps(World& world, const Region& region, const GazeCounts& counts) : world_(world) {
        std::vector<std::vector<LitFace>> of_cell(region.cells.size());
        in_parallel(region.cells.size(), [&](std::size_t n) {
            const int c = region.cells[n];
            const auto held = region.demand.find(c);
            if (held == region.demand.end()) {
                return;
            }
            const CellEntries& entries = world.asset(c).entries;
            const Real span = counts.lamp_share * 2 * PI;
            // By the first piece of a block its pieces, and what is near them.
            std::map<int, std::vector<int>> blocks;
            std::vector<int> block_of(entries.pieces.size());
            for (std::size_t p = 0; p < entries.pieces.size(); ++p) {
                const Port row = region.row_of({c, entries.in_group[p].first});
                block_of[p] = entries.in_ref[static_cast<std::size_t>(row.entry)].piece;
                blocks[block_of[p]].push_back(static_cast<int>(p));
            }
            std::map<int, std::set<int>> near;
            std::map<int, std::pair<LitFace, Colour>> faces;
            for (std::size_t p = 0; p < entries.pieces.size(); ++p) {
                const Colour d = demand_of(entries, p, held->second.in);
                if (largest(d) > 0) {
                    auto& [lit, sum] = faces[entries.pieces[p].face];
                    sum = sum + d;
                    const auto [found, fresh] = near.try_emplace(block_of[p]);
                    if (fresh) {
                        found->second = near_pieces(world, c, blocks.at(block_of[p]), span);
                    }
                    lit.pieces.push_back({static_cast<int>(p), largest(d), found->second});
                }
            }
            for (auto& [f, found] : faces) {
                LitFace& lit = found.first;
                lit.face = {c, f};
                lit.asked = region.asked.count(lit.face) > 0;
                lit.demand = largest(found.second);
                of_cell[n].push_back(std::move(lit));
            }
        });
        for (std::vector<LitFace>& faces : of_cell) {
            for (LitFace& lit : faces) {
                for (const LitPiece& piece : lit.pieces) {
                    if (!piece.near.empty()) {
                        near_[{lit.face.cell, piece.piece}] = piece.near;
                    }
                }
                faces_.push_back(std::move(lit));
            }
        }
    }

    bool NearLamps::near(Port in, int lamp) const {
        const int piece = world_.asset(in.cell).entries.in_ref[static_cast<std::size_t>(in.entry)].piece;
        const auto found = near_.find({in.cell, piece});
        return found != near_.end() && found->second.count(lamp) > 0;
    }

}  // namespace bolt::gaze
