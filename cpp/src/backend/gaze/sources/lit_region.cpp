#include "bolt/backend/gaze/lit_region.hpp"

#include <omp.h>

#include <algorithm>
#include <chrono>
#include <future>
#include <iterator>
#include <memory>

#include "../in_parallel.hpp"
#include "lamps/met_lamps.hpp"

namespace bolt::gaze {

    namespace {

        bool any(Colour c) {
            return c.x > 0 || c.y > 0 || c.z > 0;
        }

        // Whether an entry takes what comes through in the field from a cell that has joined since: connections had
        // brought the light of lamps and of the sky past it (docs/gaze.md 7), and now what leaves that cell brings it.
        bool passed_by_newcomer(Port in, const Region& before, const Region& region) {
            const Relation* const relation = region.relation_of(in);
            return relation != nullptr && relation->by == Through::FIELD &&
                   std::any_of(relation->seen.begin(), relation->seen.end(), [&](const Seen& s) {
                       return before.joined.count(s.out.cell) == 0 && region.joined.count(s.out.cell) > 0;
                   });
        }

        // The pieces of a cell in the solve that `lay_changed` speaks of.
        std::vector<int> changed_pieces(const Asset& asset, int cell, const Region& before, const Region& region) {
            const std::vector<Colour>& now = region.demand.at(cell).in;
            const auto held = before.demand.find(cell);
            const bool was_in = before.joined.count(cell) > 0 && held != before.demand.end();
            std::vector<char> asked_since(asset.face_in.size());
            for (std::size_t f = 0; f < asked_since.size(); ++f) {
                const Face face{cell, static_cast<int>(f)};
                asked_since[f] = region.asked.count(face) > before.asked.count(face);
            }
            const bool newcomers = region.joined.size() > before.joined.size();
            // Whether an entry stands in another block than before: its row is another.
            const auto regrouped = [&](int entry) {
                const Port in{cell, entry};
                return region.row_of(in).entry != before.row_of(in).entry || region.merged(in) != before.merged(in);
            };
            std::vector<int> changed;
            for (std::size_t p = 0; p < asset.entries.pieces.size(); ++p) {
                const EntryGroup& group = asset.entries.in_group[p];
                bool has = false, had_not = false, passed = false;
                for (int i = group.first; i < group.first + group.count; ++i) {
                    const auto at = static_cast<std::size_t>(i);
                    has = has || any(now[at]);
                    had_not = had_not || (any(now[at]) && !(was_in && any(held->second.in[at])));
                    had_not = had_not || (any(now[at]) && regrouped(i));
                    passed = passed || (newcomers && passed_by_newcomer({cell, i}, before, region));
                }
                if (has && (had_not || passed || asked_since[static_cast<std::size_t>(asset.entries.pieces[p].face)])) {
                    changed.push_back(static_cast<int>(p));
                }
            }
            return changed;
        }

        // Puts the light of some pieces' in-entries in the place of what they had.
        void replace(const Asset& asset, int cell, const std::vector<int>& pieces,
                     const std::map<int, CellSource>& anew, std::map<int, CellSource>* laid) {
            const auto found = anew.find(cell);
            const bool brings = found != anew.end() && !found->second.in.empty();
            if (!brings && laid->count(cell) == 0) {
                return;
            }
            CellSource& to = (*laid)[cell];
            for (std::vector<Colour> CellSource::* const of : {&CellSource::in, &CellSource::onward}) {
                std::vector<Colour>& at = to.*of;
                at.resize(static_cast<std::size_t>(asset.entries.in_count()));
                for (const int p : pieces) {
                    const EntryGroup& group = asset.entries.in_group[static_cast<std::size_t>(p)];
                    for (int i = group.first; i < group.first + group.count; ++i) {
                        const auto n = static_cast<std::size_t>(i);
                        at[n] = brings ? (found->second.*of)[n] : Colour{};
                    }
                }
            }
        }

        // The part of the region whose pieces `takes` names, by cell; its relations and blocks are lent by the whole
        // one until `give_back`.
        template <class Takes> long take_part(World& world, Region* whole, const Takes& takes, Region* part) {
            part->joined = whole->joined;  // which cells bring what they let through
            part->first_of_group.swap(whole->first_of_group);
            part->cuts.swap(whole->cuts);
            long pieces = 0;
            for (const int cell : whole->cells) {
                const std::vector<int>& of_cell = takes(cell);
                if (of_cell.empty()) {
                    continue;
                }
                const Asset& asset = world.asset(cell);
                pieces += static_cast<long>(of_cell.size());
                part->cells.push_back(cell);
                CellDemand& demand = part->demand.emplace(cell, no_demand(asset)).first->second;
                const std::vector<Colour>& all = whole->demand.at(cell).in;
                for (const int p : of_cell) {
                    const Face face{cell, asset.entries.pieces[static_cast<std::size_t>(p)].face};
                    if (whole->asked.count(face) > 0) {
                        part->asked.insert(face);
                    }
                    const EntryGroup& group = asset.entries.in_group[static_cast<std::size_t>(p)];
                    for (int i = group.first; i < group.first + group.count; ++i) {
                        demand.in[static_cast<std::size_t>(i)] = all[static_cast<std::size_t>(i)];
                        part->relations.insert(whole->relations.extract(part->row_of({cell, i})));
                    }
                }
            }
            return pieces;
        }

        void give_back(Region* part, Region* whole) {
            whole->relations.merge(part->relations);
            whole->first_of_group.swap(part->first_of_group);
            whole->cuts.swap(part->cuts);
        }

        // The pieces of a cell that `lay_changed` does not lay anew.
        std::vector<int> other_pieces(const Asset& asset, const std::vector<int>& changed) {
            std::vector<int> others;
            for (int p = 0; p < static_cast<int>(asset.entries.pieces.size()); ++p) {
                if (!std::binary_search(changed.begin(), changed.end(), p)) {
                    others.push_back(p);
                }
            }
            return others;
        }

        // Of `met` the lamps that `sources` did not know of: the light of these for all pieces but the changed, which
        // have been laid with them.
        void lay_late(World& world, Region* region, const std::map<int, std::vector<int>>& changed,
                      const std::set<int>& met, const GazeCounts& counts, Sources* sources) {
            std::set<int> late;
            std::set_difference(met.begin(), met.end(), sources->met.begin(), sources->met.end(),
                                std::inserter(late, late.end()));
            if (late.empty()) {
                return;
            }
            std::map<int, std::vector<int>> others;
            for (const int cell : region->cells) {
                if (region->demand.count(cell) > 0) {
                    others[cell] = other_pieces(world.asset(cell), changed.at(cell));
                }
            }
            const std::vector<int> none;
            Region rest;
            take_part(
                world, region,
                [&](int cell) -> const std::vector<int>& {
                    const auto found = others.find(cell);
                    return found == others.end() ? none : found->second;
                },
                &rest);
            add_late(world, rest, counts, late, sources);
            give_back(&rest, region);
        }

    }  // namespace

    long lay_changed(World& world, const Region& before, Region* region, const GazeCounts& counts, Sources* sources) {
        std::vector<std::vector<int>> changed(region->cells.size());
        in_parallel(region->cells.size(), [&](std::size_t k) {
            const int cell = region->cells[k];
            if (region->demand.count(cell) > 0) {
                changed[k] = changed_pieces(world.asset(cell), cell, before, *region);
            }
        });
        std::map<int, std::vector<int>> of_cell;
        for (std::size_t k = 0; k < changed.size(); ++k) {
            of_cell[region->cells[k]] = std::move(changed[k]);
        }
        // What the whole region has met now; it is known to the pieces laid anew, which may be near more.
        Sources so_far;
        so_far.lamps.line_worth = sources->lamps.line_worth;
        so_far.met = met_lamps(world.source_index(), *region, {});
        so_far.met.insert(sources->met.begin(), sources->met.end());
        Region part;
        const long pieces =
            take_part(world, region, [&](int cell) -> const std::vector<int>& { return of_cell.at(cell); }, &part);
        Sources anew;
        if (pieces > 0) {
            anew = entry_sources(world, part, counts, &so_far);
            sources->lamps.line_worth = anew.lamps.line_worth;
        }
        give_back(&part, region);
        lay_late(world, region, of_cell, pieces > 0 ? anew.met : so_far.met, counts, sources);
        if (pieces == 0) {
            return 0;
        }
        for (const auto& [cell, of] : of_cell) {
            if (of.empty()) {
                continue;
            }
            const Asset& asset = world.asset(cell);
            replace(asset, cell, of, anew.laid, &sources->laid);
            for (std::size_t h = 0; counts.history && h < SOLVED; ++h) {
                replace(asset, cell, of, anew.apart[h], &sources->apart[h]);
            }
        }
        sources->taken.insert(anew.taken.begin(), anew.taken.end());
        sources->by_lines.insert(anew.by_lines.begin(), anew.by_lines.end());
        sources->connections += anew.connections;
        sources->lamps.add(anew.lamps);
        sources->looks.add(anew.looks);
        return pieces;
    }

    LitRegion find_lit_region(World& world, const Measurement& measurement, const GazeCounts& counts) {
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        const auto seconds = [](Clock::time_point from) {
            return std::chrono::duration<Real>(Clock::now() - from).count();
        };
        const int threads = omp_get_max_threads();
        LitRegion lit;
        Region before;
        std::unique_ptr<World> beside;
        std::future<Sources> laid;  // it waits for its thread before the two above go
        lit.region = find_region(world, measurement, counts, [&](Region&& region) {
            before = std::move(region);
            lit.begun_at = before.waves;
            beside = world.beside();
            laid = std::async(threads > 1 ? std::launch::async : std::launch::deferred, [&, threads] {
                omp_set_num_threads(threads);  // a thread of its own begins with the program's count
                return entry_sources(*beside, before, counts, nullptr);
            });
        });
        lit.region_seconds = seconds(start);
        const auto ended = Clock::now();
        if (laid.valid()) {
            lit.sources = laid.get();
            for (const Port row : lit.region.gone_since) {
                before.relations.erase(row);
            }
            before.relations.merge(lit.region.relations);
            lit.region.relations.swap(before.relations);
            if (lit.region.opened_since) {
                // They were laid in a world that stands no more.
                lit.begun_at = -1;
                lit.sources = entry_sources(world, lit.region, counts, nullptr);
            } else {
                world.take(*beside);
                lit.pieces_anew = lay_changed(world, before, &lit.region, counts, &lit.sources);
            }
        } else {
            lit.sources = entry_sources(world, lit.region, counts, nullptr);
        }
        add_lines(world, lit.region, counts, &lit.sources);
        lit.sources_seconds = seconds(ended);
        return lit;
    }

}  // namespace bolt::gaze
