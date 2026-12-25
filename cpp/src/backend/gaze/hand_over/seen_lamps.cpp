// The lamps that the solve's looks and lines came upon, for the read's own draws (docs/gaze.md 7).
#include <algorithm>
#include <map>
#include <set>

#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::gaze {

    std::unordered_map<int, std::vector<int>> seen_lamps(const World& world, const Region& region) {
        std::vector<char> lit(static_cast<std::size_t>(world.carrier().count()));
        for (std::size_t c = 0; c < lit.size(); ++c) {
            lit[c] = world.cell(static_cast<int>(c)).source.present() ? 1 : 0;
        }
        // The entries of one cell stand side by side.
        std::vector<std::vector<int>> found(region.cells.size());
#pragma omp parallel for schedule(dynamic, 1)
        for (std::size_t k = 0; k < found.size(); ++k) {
            const int cell = region.cells[k];
            std::set<int> lamps;
            for (auto at = region.relations.lower_bound({cell, 0});
                 at != region.relations.end() && at->first.cell == cell; ++at) {
                // So do those of one cell seen.
                int last = -1;
                for (const Seen& s : at->second.seen) {
                    if (s.out.cell != last && lit[static_cast<std::size_t>(s.out.cell)] != 0) {
                        lamps.insert(s.out.cell);
                    }
                    last = s.out.cell;
                }
                for (const EmissionMet& met : at->second.emitted) {
                    if (!met.turned && met.cell >= 0) {
                        lamps.insert(met.cell);
                    }
                }
            }
            found[k].assign(lamps.begin(), lamps.end());
        }
        std::unordered_map<int, std::vector<int>> out;
        for (std::size_t k = 0; k < found.size(); ++k) {
            if (!found[k].empty()) {
                out[region.cells[k]] = std::move(found[k]);
            }
        }
        return out;
    }

    std::vector<OwnLamp> lamps_for_themselves(const World& world, const Frame& frame, int draws, Real near) {
        std::vector<Vec3> places;
        for (const FirstEvent& event : frame.measurement.events) {
            places.push_back(event.place);
        }
        return lamps_for_themselves(world, frame.sources.taken, places, draws, near);
    }

    std::vector<OwnLamp> lamps_for_themselves(const World& world, const std::set<int>& taken,
                                              const std::vector<Vec3>& places, int draws, Real near) {
        const SourceIndex& index = world.source_index();
        std::map<int, long> found;
        if (draws <= 0 || index.lamps() <= static_cast<std::size_t>(draws)) {
            for (const int lamp : taken) {
                found[lamp] = static_cast<long>(places.size());
            }
        } else {
#pragma omp parallel
            {
                std::vector<SourceItem> here;
                std::map<int, long> own;
#pragma omp for schedule(static)
                for (std::size_t k = 0; k < places.size(); ++k) {
                    here.clear();
                    index.near(places[k], places[k], {}, near * 2 * PI, &here);
                    for (const SourceItem& lamp : here) {
                        own[lamp.cell] += 1;
                    }
                }
#pragma omp critical(lamps_for_themselves)
                for (const auto& [lamp, times] : own) {
                    found[lamp] += times;
                }
            }
        }
        std::vector<OwnLamp> out;
        for (const auto& [lamp, times] : found) {
            if (index.holds(lamp) && taken.count(lamp) > 0) {
                out.push_back({lamp, times});
            }
        }
        return out;
    }

    PieceScale asked_pieces(const Handed& handed, const Region& region) {
        std::vector<Real> areas;
        bool first = true;
        Vec3 lo{}, hi{};
        for (std::size_t k = 0; k < region.cells.size(); ++k) {
            const UnifiedCell& cell = handed.bound[k];
            for (const EntryPiece& piece :
                 handed.scene.cell_entries[static_cast<std::size_t>(region.cells[k])].pieces) {
                if (piece.area > 0 && region.asked.count({region.cells[k], piece.face}) > 0) {
                    areas.push_back(piece.area);
                }
            }
            for (const FaceGeometry& face : cell.geometry.faces) {
                for (const Vec2 corner : face.polygon) {
                    const Vec3 at = cell.placement.to_world(face.point(corner));
                    lo = first ? at : Vec3{std::min(lo.x, at.x), std::min(lo.y, at.y), std::min(lo.z, at.z)};
                    hi = first ? at : Vec3{std::max(hi.x, at.x), std::max(hi.y, at.y), std::max(hi.z, at.z)};
                    first = false;
                }
            }
        }
        if (areas.empty()) {
            return {};
        }
        const auto middle = areas.begin() + static_cast<std::ptrdiff_t>(areas.size() / 2);
        std::nth_element(areas.begin(), middle, areas.end());
        return {*middle, Real(0.5) * length(hi - lo)};
    }

}  // namespace bolt::gaze
