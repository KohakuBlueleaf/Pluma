#include "bolt/backend/gaze/sources.hpp"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <string>

#include "../drive/cell_sums.hpp"
#include "points/connections.hpp"
#include "../demand/entry_groups.hpp"
#include "../demand/operator_levels.hpp"
#include "../in_parallel.hpp"
#include "lamps/met_lamps.hpp"
#include "lines/narrow_lines.hpp"
#include "points/near_lamps.hpp"

namespace bolt::gaze {

    namespace {

        bool any(Colour c) {
            return c.x > 0 || c.y > 0 || c.z > 0;
        }

        // The relations a thread takes at once.
        constexpr std::size_t BLOCK = 256;
        // The lines a task sorts at once, and the unknowns one after the other that a task adds up.
        constexpr std::size_t LINES = 256;
        constexpr int STRETCH = 2048;

        class Laying {
        public:
            Laying(World& world, const Region& region, const GazeCounts& counts, Sources so_far)
                : world_(world), region_(region), history_(counts.history), turned_later_(counts.turned_later),
                  out_(std::move(so_far)) {}

            // What the asked entries see of sources with a field form: the emission of the near lamps, what
            // their lines met of those, what they met of any lamp after a turn, and the sky.
            void seen(const NearLamps& lamps) {
                // The relations of a cell come one after the other, and its entries are laid by nobody else.
                struct OfCell {
                    int cell = -1;
                    std::vector<const Relation*> relations;
                    std::vector<Brought> found;
                    EntryGroups groups;
                    std::set<int> taken, by_lines;
                    bool lays = false;
                };
                std::vector<OfCell> cells(region_.cells.size());
                in_parallel(cells.size(), [&](std::size_t n) {
                    OfCell& c = cells[n];
                    c.cell = region_.cells[n];
                    for (auto at = region_.relations.lower_bound({c.cell, 0});
                         at != region_.relations.end() && at->first.cell == c.cell; ++at) {
                        c.relations.push_back(&at->second);
                    }
                    c.found.resize(c.relations.size());
                    c.groups = groups_of(region_, c.cell, world_.asset(c.cell).entries);
                });
                std::vector<std::pair<OfCell*, std::size_t>> blocks;
                for (OfCell& c : cells) {
                    for (std::size_t k = 0; k < c.relations.size(); k += BLOCK) {
                        blocks.push_back({&c, k});
                    }
                }
                in_parallel(blocks.size(), [&](std::size_t n) {
                    const auto& [c, first] = blocks[n];
                    for (std::size_t k = first; k < std::min(c->relations.size(), first + BLOCK); ++k) {
                        c->found[k] = brought_by(*c->relations[k], lamps);
                    }
                });
                in_parallel(cells.size(), [&](std::size_t n) {
                    for (const Brought& found : cells[n].found) {
                        cells[n].taken.insert(found.taken.begin(), found.taken.end());
                        cells[n].by_lines.insert(found.by_lines.begin(), found.by_lines.end());
                        cells[n].lays = cells[n].lays || any(found.flux);
                    }
                });
                // (The places are made by one thread; what is laid there by the cell's own task.)
                std::vector<Places> places(cells.size());
                for (std::size_t n = 0; n < cells.size(); ++n) {
                    out_.taken.insert(cells[n].taken.begin(), cells[n].taken.end());
                    out_.by_lines.insert(cells[n].by_lines.begin(), cells[n].by_lines.end());
                    if (cells[n].lays) {
                        places[n] = places_of(cells[n].cell, cells[n].found);
                    }
                }
                in_parallel(cells.size(), [&](std::size_t n) {
                    for (std::size_t k = 0; cells[n].lays && k < cells[n].found.size(); ++k) {
                        const Brought& found = cells[n].found[k];
                        if (!any(found.flux)) {
                            continue;
                        }
                        cells[n].groups.over(cells[n].relations[k]->in.entry, [&](int entry, Real share) {
                            lay_at(places[n], {cells[n].cell, entry}, share, found);
                        });
                    }
                });
            }

            // What stands on a face that was not asked, an entry or a block, looks at its near lamps, and at nothing
            // else.
            void looked_at(const NearLamps& lamps, const GazeCounts& counts) {
                struct Looking {
                    Face face;
                    int level = 0;
                    std::vector<Port> in;
                    std::vector<const LitPiece*> pieces;
                };
                std::vector<Looking> looks;
                for (const LitFace& face : lamps.faces()) {
                    const CellEntries& of = world_.asset(face.face.cell).entries;
                    const std::vector<Colour>& w = region_.demand.at(face.face.cell).in;
                    if (face.asked) {
                        continue;
                    }
                    const std::vector<int> levels = levels_of_pieces(face.face.cell);
                    // A task is what stands on one face at one level with one direction square: all that share a
                    // raster.
                    std::map<std::pair<int, int>, Looking> here;
                    std::set<int> rows;
                    for (const LitPiece& piece : face.pieces) {
                        const EntryGroup& group = of.in_group[static_cast<std::size_t>(piece.piece)];
                        for (int i = group.first; i < group.first + group.count; ++i) {
                            const Port row = region_.row_of({face.face.cell, i});
                            if (!piece.near.empty() && any(w[static_cast<std::size_t>(i)]) &&
                                rows.insert(row.entry).second) {
                                const int level = levels.empty() ? 0 : levels[static_cast<std::size_t>(piece.piece)];
                                Looking& look = here[{level, of.in_ref[static_cast<std::size_t>(i)].square}];
                                look.face = face.face;
                                look.level = level;
                                look.in.push_back(row);
                                look.pieces.push_back(&piece);
                            }
                        }
                    }
                    for (auto& [square, look] : here) {
                        looks.push_back(std::move(look));
                    }
                }
                std::vector<std::vector<Relation>> found(looks.size());
                std::vector<LookCounts> done(looks.size());
                world_.in_parallel(looks.size(), [&](std::size_t k) {
                    done[k] = {};
                    found[k] = look_seen(world_, looks[k].face, looks[k].in, counts, &done[k], looks[k].level);
                });
                EntryGroups groups;
                int groups_cell = -1;
                for (std::size_t k = 0; k < looks.size(); ++k) {
                    out_.looks.add(done[k]);
                    for (std::size_t n = 0; n < looks[k].in.size(); ++n) {
                        Colour flux{};
                        Apart apart{};
                        for (const Seen& s : found[k][n].seen) {
                            if (looks[k].pieces[n]->near.count(s.out.cell) == 0) {
                                continue;
                            }
                            if (by_lines(s.out.cell)) {
                                out_.by_lines.insert(s.out.cell);
                            }
                            const Colour e = emission_of(s);
                            if (any(e)) {
                                flux = flux + e;
                                add_emission(s, &apart);
                                out_.taken.insert(s.out.cell);
                            }
                        }
                        if (!any(flux)) {
                            continue;
                        }
                        const Port in = looks[k].in[n];
                        if (groups_cell != in.cell) {
                            groups_cell = in.cell;
                            groups = groups_of(region_, in.cell, world_.asset(in.cell).entries);
                        }
                        groups.over(in.entry, [&](int entry, Real share) {
                            Apart part = apart;
                            for (Colour& c : part) {
                                c = share * c;
                            }
                            lay({in.cell, entry}, share * flux, {});
                            lay_apart({in.cell, entry}, part, {});
                        });
                    }
                }
            }

            // By piece of a cell the level of the block it stands in; empty where nothing of the region goes by blocks.
            std::vector<int> levels_of_pieces(int cell) const {
                const auto at = region_.cuts.find(cell);
                if (at == region_.cuts.end()) {
                    return {};
                }
                const PlaceTree& tree = levels_of(world_.asset(cell)).in;
                std::vector<int> levels(world_.asset(cell).entries.pieces.size());
                for (const int n : at->second->cut.in) {
                    const PlaceTree::Node& node = tree.nodes[static_cast<std::size_t>(n)];
                    for (const int p : node.places) {
                        levels[static_cast<std::size_t>(p)] = node.level;
                    }
                }
                return levels;
            }

            void connected(const NearLamps& lamps, const GazeCounts& counts, const Sources* so_far) {
                out_.met = met_lamps(world_.source_index(), region_, lamps.faces());
                if (so_far != nullptr) {
                    out_.met.insert(so_far->met.begin(), so_far->met.end());
                }
                const Real worth = so_far != nullptr ? so_far->lamps.line_worth : Real(0);
                lay_all(connect(world_, region_, lamps, out_.met, counts, worth));
            }

            void late(const NearLamps& lamps, const GazeCounts& counts, const std::set<int>& met) {
                lay_all(connect_late(world_, region_, lamps, met, counts, out_.lamps.line_worth));
                out_.met.insert(met.begin(), met.end());
                out_.met_late += static_cast<long>(met.size());
            }

            void narrow(const GazeCounts& counts) {
                // A source without extent can point at a mirror alone, whose cell need not be in the solve: which
                // of them reach something wanted is found by the lines.
                if (out_.by_lines.empty() && !world_.has_narrow_sources()) {
                    return;
                }
                const MetCells cells(world_, region_);
                NarrowLight light = narrow_lines(
                    world_, region_, [&](int c) { return cells.of(c); }, out_.by_lines, counts,
                    [&](int source, const std::vector<LightLine>& lines) { take(source, lines); });
                finish_lines();
                out_.lines = light.lines;
                out_.divided = light.divided;
                out_.segments = light.segments;
                out_.narrow.emitted = light.emitted;
                out_.unfound = std::move(light.unfound);
                out_.unfound_entered = std::move(light.unfound_entered);
            }

            // What the lines of the asked entries met of lamps after a turn, but for the light of the pairs.
            void met_after_turns(const TurnedPairs& pairs, bool mirror_images) {
                for (const int cell : region_.cells) {
                    EntryGroups groups;
                    bool grouped = false;
                    for (auto at = region_.relations.lower_bound({cell, 0});
                         at != region_.relations.end() && at->first.cell == cell; ++at) {
                        Colour flux{};
                        for (const EmissionMet& met : at->second.emitted) {
                            if (!left_for_later(met) || by_lines(met.cell) || !any(met.flux)) {
                                continue;
                            }
                            const front::Way way =
                                met.way == front::Way::ONE_FLAT_MIRROR && !mirror_images ? front::Way::SHARP : met.way;
                            if (!pairs.has(met.cell, met.turned_by, way)) {
                                flux = flux + met.flux;
                                out_.taken.insert(met.cell);
                            }
                        }
                        if (!any(flux)) {
                            continue;
                        }
                        if (!grouped) {
                            groups = groups_of(region_, cell, world_.asset(cell).entries);
                            grouped = true;
                        }
                        groups.over(at->second.in.entry, [&](int entry, Real share) {
                            Apart apart{};
                            apart[TURNED] = share * flux;
                            lay({cell, entry}, share * flux, share * flux);
                            lay_apart({cell, entry}, apart, apart);
                        });
                    }
                }
            }

            // The light of the pairs, where it landed.
            void landed(const FromLamps& light, const GazeCounts& counts) {
                const MetCells cells(world_, region_);
                const MetCellOf met = [&](int c) { return cells.of(c); };
                // By lamp, in their order.
                std::map<int, std::vector<LightLine>> lines;
                std::vector<const FromLamps::Landing*> on;
                for (const FromLamps::Landing& landing : light.landings) {
                    const MetCell* const cell = met(landing.at.cell);
                    if (cell != nullptr && cell->locator != nullptr && !by_lines(landing.lamp)) {
                        on.push_back(&landing);
                    }
                }
                std::vector<LightLine> laid(on.size());
                in_parallel((on.size() + BLOCK - 1) / BLOCK, [&](std::size_t n) {
                    for (std::size_t k = n * BLOCK; k < std::min(on.size(), (n + 1) * BLOCK); ++k) {
                        laid[k] = lay_turned(world_.carrier(), met, on[k]->at, on[k]->flux, counts.line_steps,
                                             counts.branch_target);
                    }
                });
                for (std::size_t k = 0; k < on.size(); ++k) {
                    lines[on[k]->lamp].push_back(std::move(laid[k]));
                }
                for (const FromLamps::Crossing& crossing : light.crossings) {
                    const MetCell* const cell = met(crossing.in.cell);
                    if (cell == nullptr || cell->locator == nullptr || by_lines(crossing.lamp)) {
                        continue;
                    }
                    std::vector<LightLine>& of = lines[crossing.lamp];
                    if (of.empty()) {
                        of.emplace_back();
                    }
                    of.back().laid.push_back({Laid::As::CROSSED,
                                              crossing.in.cell,
                                              {{SetKind::IN, 0}, crossing.in.entry},
                                              crossing.flux,
                                              TURNED});
                }
                // (The ledger is that of the lines of sources without extent.)
                const NarrowLedger ledger = out_.narrow;
                for (const auto& [lamp, of] : lines) {
                    take(lamp, of);
                }
                finish_lines();
                out_.narrow = ledger;
            }

            Sources take_all() { return std::move(out_); }

        private:
            void lay_all(const Connections& found) {
                for (const Connections::Laid& laid : found.laid) {
                    Apart sky{};
                    sky[DIRECT] = laid.sky;
                    lay(laid.in, laid.flux, laid.sky);
                    lay_apart(laid.in, laid.apart, sky);
                }
                out_.connections += found.tested;
                out_.lamps.line_worth = found.lamps.line_worth;
                out_.lamps.add(found.lamps);
                out_.taken.insert(found.taken.begin(), found.taken.end());
                out_.by_lines.insert(found.by_lines.begin(), found.by_lines.end());
            }

            // The cells of the world that a line may meet, and of those in the solve the places of their entries.
            class MetCells {
            public:
                MetCells(World& world, const Region& region) {
                    for (const int c : world.held()) {
                        cells_[c] = {&world.asset(c).rays, nullptr};
                    }
                    for (const int c : region.cells) {
                        const Asset& asset = world.asset(c);
                        const auto& locator = locators_[c] =
                            std::make_unique<EntryLocator>(world.cell(c).geometry, asset.entries);
                        cells_[c] = {&asset.rays, locator.get()};
                    }
                }
                const MetCell* of(int cell) const {
                    const auto found = cells_.find(cell);
                    return found == cells_.end() ? nullptr : &found->second;
                }

            private:
                std::map<int, std::unique_ptr<EntryLocator>> locators_;
                std::map<int, MetCell> cells_;
            };

            // Whether that emission may come from its lamp's side.
            static bool left_for_later(const EmissionMet& met) {
                return met.turned && (met.way == front::Way::SHARP || met.way == front::Way::ONE_LOBE ||
                                      met.way == front::Way::ONE_FLAT_MIRROR);
            }

            // The light of sources that one relation brings to its entry; the lamps it is of, and those met
            // whose light no entry holds.
            using Apart = std::array<Colour, SOLVED>;
            struct Brought {
                Colour flux{};
                Apart apart{};  // the same by its history (docs/gaze.md 11), where it is asked for
                // Of both what is not the straight light of lamps (CellSource::onward).
                Colour onward{};
                Apart onward_apart{};
                std::set<int> taken, by_lines;
            };

            Brought brought_by(const Relation& relation, const NearLamps& lamps) const {
                Brought out;
                const Colour sky = of_sky(relation);
                out.flux = relation.sky_by_lines + sky;
                out.apart[TURNED] = relation.sky_turned;
                out.apart[DIRECT] = sky + relation.sky_straight;
                out.onward = out.flux;
                out.onward_apart = out.apart;
                const Port in = relation.in;
                // Light that is taken here.
                const auto count = [&](int source, Colour e) {
                    if (any(e)) {
                        out.flux = out.flux + e;
                        out.taken.insert(source);
                    }
                };
                const auto keep = [&](History history, Colour e) { out.apart[history] = out.apart[history] + e; };
                for (const Seen& s : relation.seen) {
                    if (!world_.cell(s.out.cell).source.present()) {
                        continue;
                    }
                    if (by_lines(s.out.cell)) {
                        out.by_lines.insert(s.out.cell);
                    }
                    if (lamps.near(in, s.out.cell)) {
                        count(s.out.cell, emission_of(s));
                        add_emission(s, &out.apart);
                    }
                }
                for (const EmissionMet& met : relation.emitted) {
                    if (met.cell < 0) {
                        throw std::logic_error("gaze: an emission that a line met names no source");
                    }
                    if (by_lines(met.cell)) {
                        out.by_lines.insert(met.cell);
                    } else if (turned_later_ && !met.turned_at_home && left_for_later(met)) {
                        continue;
                    } else if (met.turned || lamps.near(in, met.cell)) {
                        if (met.turned_at_home) {
                            throw std::invalid_argument(
                                "gaze: cell " + std::to_string(met.cell) + " turns the light of its own lamp (a line " +
                                "met the lamp after a sharp event there) and gives that light on its entries, where " +
                                "it is not told apart from the straight light: it has to ask for its source's rays " +
                                "(Declaration::source)");
                        }
                        count(met.cell, met.flux);
                        keep(met.turned ? TURNED : DIRECT, met.flux);
                        if (met.turned) {
                            out.onward = out.onward + met.flux;
                            out.onward_apart[TURNED] = out.onward_apart[TURNED] + met.flux;
                        }
                    }
                }
                for (const LineEnd& end : relation.ends) {
                    if (world_.cell(end.cell).source.present() && (end.turned || lamps.near(in, end.cell))) {
                        const Colour own = own_light(end);
                        count(end.cell, own);
                        keep(SCATTERED, own);
                        if (end.turned) {
                            out.onward = out.onward + own;
                            out.onward_apart[SCATTERED] = out.onward_apart[SCATTERED] + own;
                        }
                    }
                }
                return out;
            }

            // The emission of the out-entry seen that comes to the entry.
            Colour emission_of(const Seen& seen) const {
                const Asset& lamp = world_.asset(seen.out.cell);
                const auto j = static_cast<std::size_t>(seen.out.entry);
                return (seen.measure / lamp.entries.out_measure[j]) * lamp.emitted_out[j];
            }

            // The same by the history it has when it leaves the lamp's cell.
            void add_emission(const Seen& seen, Apart* apart) const {
                const Asset& lamp = world_.asset(seen.out.cell);
                const auto j = static_cast<std::size_t>(seen.out.entry);
                for (std::size_t h = 0; history_ && h < SOLVED; ++h) {
                    const std::vector<Colour>& part = lamp.emitted_apart[h];
                    (*apart)[h] = part.empty() ? (*apart)[h]
                                               : (*apart)[h] + (seen.measure / lamp.entries.out_measure[j]) * part[j];
                }
            }

            // Whether what a lamp sends straight or turned is brought by its own lines. What its cell scatters of it is
            // in the emission of the asset like that of any lamp.
            bool by_lines(int source) const {
                return world_.cell(source).geometry.has_region() && world_.asset(source).emits_by_lines;
            }

            Colour of_sky(const Relation& relation) const {
                Colour flux{};
                for (const SkySeen& s : relation.sky) {
                    flux = flux + s.measure * world_.sky(s.direction);
                }
                return flux;
            }

            // What the row of a line's end reads of the light that the end's own cell put there from its source.
            Colour own_light(const LineEnd& end) const {
                const Asset& asset = world_.asset(end.cell);
                Colour light{};
                const auto read = [&light](const auto& row, const std::vector<std::vector<Colour>>& held) {
                    for (const auto& [unknown, weight] : row) {
                        if (unknown.set.kind == SetKind::PRIVATE && !held.empty()) {
                            light = light + weight * held.at(static_cast<std::size_t>(unknown.set.index))
                                                         .at(static_cast<std::size_t>(unknown.index));
                        }
                    }
                };
                read(end.row, asset.emitted_private);
                for (const std::vector<std::vector<Colour>>& incident : asset.own_incident) {
                    read(end.laid, incident);
                }
                return light;
            }

            // The lines in their order. A task sorts some lines by the place of what they laid; then a task adds up one
            // stretch of the unknowns of a cell, over all lines in turn, so that no sum depends on the tasks.
            void take(int source, const std::vector<LightLine>& lines) {
                // By stretch: the cell, how it is laid (LAID, INCIDENT, CROSSED), the set and the stretch of the
                // indices.
                using Stretch = std::array<int, 5>;
                struct OfStretch {
                    std::vector<const Laid*> laid;
                    std::array<bool, HISTORIES> of{};  // the histories it has light of
                };
                struct Sorted {
                    std::map<Stretch, OfStretch> laid;
                    NarrowLedger ledger;
                    bool brings = false;
                };
                std::vector<Sorted> blocks((lines.size() + LINES - 1) / LINES);
                in_parallel(blocks.size(), [&](std::size_t n) {
                    Sorted& block = blocks[n];
                    NarrowLedger& ledger = block.ledger;
                    Stretch last{};
                    OfStretch* to = nullptr;
                    for (std::size_t k = n * LINES; k < std::min(lines.size(), (n + 1) * LINES); ++k) {
                        const LightLine& line = lines[k];
                        ledger.elsewhere = ledger.elsewhere + line.elsewhere;
                        ledger.left = ledger.left + line.left;
                        ledger.cut = ledger.cut + line.cut;
                        ledger.lost = ledger.lost + line.lost;
                        ledger.unread = ledger.unread + line.unread;
                        ledger.home = ledger.home + line.home;
                        for (const Laid& laid : line.laid) {
                            const Stretch at{laid.cell, static_cast<int>(laid.as),
                                             static_cast<int>(laid.unknown.set.kind), laid.unknown.set.index,
                                             laid.unknown.index / STRETCH};
                            if (to == nullptr || at != last) {
                                to = &block.laid[at];
                                last = at;
                            }
                            to->laid.push_back(&laid);
                            to->of[laid.history] = true;
                            block.brings = block.brings || laid.as == Laid::As::LAID;
                            ledger.laid = laid.as == Laid::As::LAID ? ledger.laid + laid.flux : ledger.laid;
                        }
                    }
                });
                std::map<Stretch, std::vector<const OfStretch*>> stretches;
                for (const Sorted& block : blocks) {
                    add_to(block.ledger, &out_.narrow);
                    if (block.brings) {
                        out_.taken.insert(source);
                    }
                    for (const auto& [at, laid] : block.laid) {
                        stretches[at].push_back(&laid);
                    }
                }
                struct Summing {
                    CellSums* sums;
                    std::array<CellSums*, HISTORIES> apart;
                    const std::vector<const OfStretch*>* laid;
                    bool kept;
                };
                std::vector<Summing> tasks;
                for (const auto& [at, laid] : stretches) {
                    const int cell = at.front();
                    const Laid& one = *laid.front()->laid.front();
                    CellSums& sums = by_lines_of_.try_emplace(cell, world_.asset(cell), &out_.laid[cell]).first->second;
                    sums.open(one);
                    // (On the out-entries all of it is light that left.)
                    const bool kept = history_ && (one.as != Laid::As::LAID || one.unknown.set.kind != SetKind::OUT);
                    std::array<CellSums*, HISTORIES> apart{};
                    for (std::size_t h = 0; kept && h < HISTORIES; ++h) {
                        if (std::any_of(laid.begin(), laid.end(), [h](const OfStretch* some) { return some->of[h]; })) {
                            apart[h] = &apart_by_lines_[h]
                                            .try_emplace(cell, world_.asset(cell), &out_.apart[h][cell])
                                            .first->second;
                            apart[h]->open(one);
                        }
                    }
                    tasks.push_back({&sums, apart, &laid, kept});
                }
                in_parallel(tasks.size(), [&](std::size_t n) {
                    for (const OfStretch* const some : *tasks[n].laid) {
                        for (const Laid* const laid : some->laid) {
                            tasks[n].sums->add(*laid);
                            if (tasks[n].kept) {
                                tasks[n].apart[laid->history]->add(*laid);
                            }
                        }
                    }
                });
            }
            static void add_to(const NarrowLedger& some, NarrowLedger* all) {
                for (Colour NarrowLedger::* const of :
                     {&NarrowLedger::laid, &NarrowLedger::elsewhere, &NarrowLedger::left, &NarrowLedger::cut,
                      &NarrowLedger::lost, &NarrowLedger::unread, &NarrowLedger::home}) {
                    all->*of = all->*of + some.*of;
                }
            }
            void finish_lines() {
                for (auto& [cell, sums] : by_lines_of_) {
                    sums.finish();
                }
                for (auto& of_cell : apart_by_lines_) {
                    for (auto& [cell, sums] : of_cell) {
                        sums.finish();
                    }
                }
            }

            // Where the light of one cell is laid: all of it, and by its history where there is any of one.
            struct Places {
                CellSource* all = nullptr;
                std::array<CellSource*, SOLVED> apart{};
            };
            Places places_of(int cell, const std::vector<Brought>& found) {
                Places out;
                out.all = &out_.laid[cell];
                for (std::size_t h = 0; history_ && h < SOLVED; ++h) {
                    if (std::any_of(found.begin(), found.end(),
                                    [h](const Brought& b) { return any(b.flux) && any(b.apart[h]); })) {
                        out.apart[h] = &out_.apart[h][cell];
                    }
                }
                return out;
            }
            void lay_at(const Places& at, Port in, Real share, const Brought& found) const {
                lay(in, share * found.flux, share * found.onward, at.all);
                for (std::size_t h = 0; history_ && h < SOLVED; ++h) {
                    if (any(found.apart[h])) {
                        lay(in, share * found.apart[h], share * found.onward_apart[h], at.apart[h]);
                    }
                }
            }

            // Light that arrives at an entry; `onward`: what of it is not the straight light of lamps.
            void lay(Port in, Colour flux, Colour onward) { lay(in, flux, onward, &out_.laid[in.cell]); }
            void lay_apart(Port in, const Apart& apart, const Apart& onward) {
                for (std::size_t h = 0; history_ && h < SOLVED; ++h) {
                    if (any(apart[h])) {
                        lay(in, apart[h], onward[h], &out_.apart[h][in.cell]);
                    }
                }
            }
            void lay(Port in, Colour flux, Colour onward, CellSource* to) const {
                const auto count = static_cast<std::size_t>(world_.asset(in.cell).entries.in_count());
                const auto entry = static_cast<std::size_t>(in.entry);
                to->in.resize(count);
                to->onward.resize(count);
                to->in.at(entry) = to->in.at(entry) + flux;
                to->onward.at(entry) = to->onward.at(entry) + onward;
            }

            World& world_;
            const Region& region_;
            // Whether the light is kept apart by its history.
            const bool history_;
            // GazeCounts::turned_later.
            const bool turned_later_;
            Sources out_;
            std::map<int, CellSums> by_lines_of_;
            std::array<std::map<int, CellSums>, HISTORIES> apart_by_lines_;
        };

    }  // namespace

    Sources find_sources(World& world, const Region& region, const GazeCounts& counts) {
        Sources sources = entry_sources(world, region, counts, nullptr);
        add_lines(world, region, counts, &sources);
        return sources;
    }

    Sources entry_sources(World& world, const Region& region, const GazeCounts& counts, const Sources* so_far) {
        Laying laying(world, region, counts, {});
        const NearLamps lamps(world, region, counts);
        laying.seen(lamps);
        laying.looked_at(lamps, counts);
        laying.connected(lamps, counts, so_far);
        return laying.take_all();
    }

    void add_late(World& world, const Region& region, const GazeCounts& counts, const std::set<int>& late,
                  Sources* sources) {
        Laying laying(world, region, counts, std::move(*sources));
        laying.late(NearLamps(world, region, counts), counts, late);
        *sources = laying.take_all();
    }

    void add_lines(World& world, const Region& region, const GazeCounts& counts, Sources* sources) {
        Laying laying(world, region, counts, std::move(*sources));
        laying.narrow(counts);
        *sources = laying.take_all();
    }

    void add_turned(World& world, const Region& region, const GazeCounts& counts, const TurnedPairs& pairs,
                    bool mirror_images, const FromLamps& light, Sources* sources) {
        Laying laying(world, region, counts, std::move(*sources));
        laying.met_after_turns(pairs, mirror_images);
        laying.landed(light, counts);
        *sources = laying.take_all();
    }

}  // namespace bolt::gaze
