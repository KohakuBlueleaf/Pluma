#include "bolt/backend/gaze/gaze.hpp"

#include <algorithm>
#include <chrono>
#include <cstdarg>
#include <cstdio>
#include <set>

#include "demand/entry_groups.hpp"
#include "demand/operator_levels.hpp"

namespace bolt::gaze {

    namespace {

        // Appends one line to the text.
        void line(std::string* text, const char* format, ...) {
            char buffer[512];
            va_list arguments;
            va_start(arguments, format);
            std::vsnprintf(buffer, sizeof buffer, format, arguments);
            va_end(arguments);
            *text += buffer;
            *text += '\n';
        }

        double shown(Real v) {
            return static_cast<double>(v);
        }

    }  // namespace

    Frame solve_from(World& world, const CarryCamera& camera, const GazeCounts& counts) {
        using Clock = std::chrono::steady_clock;
        auto start = Clock::now();
        const auto lap = [&start] {
            const auto now = Clock::now();
            const Real seconds = std::chrono::duration<Real>(now - start).count();
            start = now;
            return seconds;
        };
        Measurement measurement = measure(world, camera, counts);
        const Real measured = lap();
        Frame frame = lit_frame(world, std::move(measurement), counts);
        frame.seconds.measure = measured;
        lap();
        frame.light = drive(world, frame.region, frame.sources, counts);
        frame.seconds.light = lap();
        return frame;
    }

    Frame lit_frame(World& world, Measurement&& measurement, const GazeCounts& counts) {
        Frame frame;
        frame.history = counts.history;
        frame.unfound_directions = counts.unfound_directions;
        frame.measurement = std::move(measurement);
        LitRegion lit = find_lit_region(world, frame.measurement, counts);
        frame.region = std::move(lit.region);
        frame.sources = std::move(lit.sources);
        frame.sources_begun_at = lit.begun_at;
        frame.pieces_anew = lit.pieces_anew;
        frame.seconds.region = lit.region_seconds;
        frame.seconds.sources = lit.sources_seconds;
        return frame;
    }

    namespace {
        using Sets = std::vector<std::vector<Colour>>;

        // (Empty: nothing.)
        void add_to(const Sets& from, Sets* to) {
            to->resize(std::max(to->size(), from.size()));
            for (std::size_t s = 0; s < from.size(); ++s) {
                (*to)[s].resize(std::max((*to)[s].size(), from[s].size()));
                for (std::size_t k = 0; k < from[s].size(); ++k) {
                    (*to)[s][k] = (*to)[s][k] + from[s][k];
                }
            }
        }
    }  // namespace

    Arrived arrived_in(const Asset& asset, const Frame& frame, int c, const CellLight& light) {
        Arrived at;
        at.leaving = asset.emitted_again;
        for (std::size_t s = 0; !light.sets.empty() && s < at.leaving.size(); ++s) {
            for (std::size_t k = 0; k < at.leaving[s].size(); ++k) {
                at.leaving[s][k] = at.leaving[s][k] + light.sets[s][k];
            }
        }
        for (std::size_t h = 0; h < HISTORIES; ++h) {
            if (h < SOLVED) {
                at.incident[h] = asset.own_incident[h];
                at.landed[h] = asset.own_landed[h];
                at.in[h] = light.apart[h];
            }
            const auto laid = frame.sources.apart[h].find(c);
            if (laid == frame.sources.apart[h].end()) {
                continue;
            }
            at.crossed[h] = laid->second.met;
            add_to(laid->second.incident, &at.incident[h]);
            add_to(laid->second.sets, &at.landed[h]);
        }
        return at;
    }

    std::map<int, Arrived> arrived(World& world, const Frame& frame) {
        std::map<int, Arrived> out;
        for (const int c : frame.region.cells) {
            const Asset& asset = world.asset(c);
            out[c] = arrived_in(asset, frame, c, light_on(asset, frame.light, c));
        }
        return out;
    }

    namespace {
        // Of uniform light that arrives, what the cell turns and no line of it found (Asset::turned_missed).
        Real missed_share(const Asset& asset) {
            Real turned = 0, all = 0;
            for (std::size_t i = 0; asset.broad.first_rays && i < asset.entries.in_measure.size(); ++i) {
                const Colour& w = (*asset.broad.first_rays)[i];
                turned += asset.entries.in_measure[i] * (w.x + w.y + w.z) / 3;
                all += asset.entries.in_measure[i];
            }
            return all > 0 ? asset.turned_missed * turned / all : Real(0);
        }
    }  // namespace

    namespace {

        // Why nodes are open, level by level from the widest, and what became of their children.
        std::string told_apart_by_level(const World& world, const Region& r) {
            const ScaleTree& tree = *world.tree();
            const std::set<int> demand(r.opened_by_demand.begin(), r.opened_by_demand.end()),
                lamps(r.opened_by_lamps.begin(), r.opened_by_lamps.end()), reached(r.reached.begin(), r.reached.end()),
                solved(r.cells.begin(), r.cells.end());
            struct Level {
                long nodes = 0, demand = 0, lamps = 0, children = 0, open = 0, solved = 0, reached = 0;
            };
            std::vector<Level> levels;
            const auto is_open = [&](int c) {
                return tree.is_node(c) && world.open_nodes()[static_cast<std::size_t>(c)] != 0;
            };
            for (int c = 0; c < world.carrier().count(); ++c) {
                std::size_t depth = 0;
                bool out = true;
                for (int p = tree.parent[static_cast<std::size_t>(c)]; p >= 0;
                     p = tree.parent[static_cast<std::size_t>(p)]) {
                    ++depth;
                    out = out && is_open(p);
                }
                if (!out) {
                    continue;
                }
                levels.resize(std::max(levels.size(), depth + 1));
                if (is_open(c)) {
                    Level& here = levels[depth];
                    ++here.nodes;
                    here.demand += demand.count(c) > 0 ? 1 : 0;
                    here.lamps += lamps.count(c) > 0 ? 1 : 0;
                }
                if (depth > 0) {
                    Level& of = levels[depth - 1];
                    ++of.children;
                    if (is_open(c)) {
                        ++of.open;
                    } else if (solved.count(c) > 0) {
                        ++of.solved;
                    } else if (reached.count(c) > 0) {
                        ++of.reached;
                    }
                }
            }
            std::string text;
            for (std::size_t l = 0; l < levels.size(); ++l) {
                const Level& of = levels[l];
                if (of.nodes > 0) {
                    line(&text,
                         "told apart, level %zu: %ld nodes open, %ld by the camera or without lamps, %ld by demand, "
                         "%ld by lamps; of %ld "
                         "children %ld open, %ld in the solve, %ld looked at, %ld not",
                         l, of.nodes, of.nodes - of.demand - of.lamps, of.demand, of.lamps, of.children, of.open,
                         of.solved, of.reached, of.children - of.open - of.solved - of.reached);
                }
            }
            return text;
        }

    }  // namespace

    std::string report(World& world, const Frame& frame) {
        const Measurement& m = frame.measurement;
        const Region& r = frame.region;
        const Sources& s = frame.sources;
        const Light& l = frame.light;
        long entries = 0, unknowns = 0, above_one = 0;
        Real largest_row = 0, missed = 0, shut_in = 0;
        for (const int c : r.cells) {
            const Asset& a = world.asset(c);
            entries += a.entries.in_count() + a.entries.out_count();
            for (const PrivateSet& set : a.broad.sets) {
                unknowns += set.count;
            }
            above_one += a.rows_above_one;
            largest_row = std::max(largest_row, a.largest_row);
            missed = std::max(missed, missed_share(a));
            shut_in = std::max(shut_in, a.shut_in);
        }
        long asked_entries = 0, merged_entries = 0, groups = 0, items = 0, by_lines = 0, by_field = 0, tried = 0,
             went_on = 0;
        Real lost = 0, asked_measure = 0;
        for (const auto& [port, relation] : r.relations) {
            ++asked_entries;
            by_lines += relation.by == Through::LINES ? 1 : 0;
            by_field += relation.by == Through::FIELD ? 1 : 0;
            tried += relation.tried;
            went_on += relation.went_on;
            lost += relation.lost;
            items += static_cast<long>(relation.seen.size());
            for (const LineEnd& end : relation.ends) {
                items += static_cast<long>(end.row.size());
            }
            if (!r.merged(port)) {
                asked_measure += world.asset(port.cell).entries.in_measure[static_cast<std::size_t>(port.entry)];
            }
        }
        for (const auto& [cell, first] : r.first_of_group) {
            const CellEntries& of = world.asset(cell).entries;
            const EntryGroups with_demand = groups_of(r, cell, of);
            merged_entries += with_demand.size();
            for (std::size_t i = 0; i < first.size(); ++i) {
                if (first[i] >= 0 && r.relations.count({cell, first[i]}) > 0) {
                    asked_measure += of.in_measure[i];
                    groups += first[i] == static_cast<int>(i) ? 1 : 0;
                }
            }
        }
        std::string text;
        line(&text, "measurement: %d beams, %ld lines, %ld segments, %zu events", m.beams, m.lines, m.segments,
             m.events.size());
        line(&text, "cells: %zu in the solve of %d, %zu with demand; %ld entries and %ld private unknowns in the solve",
             r.cells.size(), world.carrier().count(), r.demand.size(), entries, unknowns);
        line(&text, "faces: %zu asked, %zu stopped; %ld entries asked, by lines %ld, in the field %ld", r.asked.size(),
             r.stopped.size(), asked_entries, by_lines, by_field);
        line(&text, "demand: %d waves, %ld multiply-adds, rest %.3g, at the price %.3g in the end", r.waves,
             r.multiply_adds, shown(r.rest), shown(r.price));
        line(&text, "demand held: %.4g of %.4g beams (no estimate of the light missing: docs/gaze.md 6)", shown(r.held),
             shown(r.reads));
        line(&text,
             "looks: %ld, %ld directions of faces, %ld points, %ld regions drawn; measure lost %.3g of what was asked",
             r.looks.looks, r.looks.directions, r.looks.points, r.looks.regions_drawn,
             shown(asked_measure > 0 ? lost / asked_measure : Real(0)));
        line(
            &text,
            "merged: %ld of the looks are of groups, for %ld entries with demand; %zu faces of %zu asked; %ld items in "
            "the rows of all looks",
            groups, merged_entries, r.merged_faces, r.asked.size(), items);
        line(&text, "near lamps looked at by pieces not asked: %ld entries, %ld points", s.looks.looks, s.looks.points);
        line(&text, "faces the measurement names: %zu", r.named_faces);
        if (const ScaleTree* const tree = world.tree()) {
            long standing = 0, closed = 0, solved = 0;
            for (int c = 0; c < world.carrier().count(); ++c) {
                standing += world.stands(c) ? 1 : 0;
                closed += world.stands(c) && tree->is_node(c) ? 1 : 0;
            }
            for (const int c : r.cells) {
                solved += tree->is_node(c) ? 1 : 0;
            }
            line(&text,
                 "told apart: %td nodes open of %td; %ld cells stand, %ld of them closed nodes, %ld of these in the "
                 "solve; "
                 "%ld times a cell began again, %ld rows taken back; %ld entries looked on from an opened node, %ld "
                 "points",
                 std::count(world.open_nodes().begin(), world.open_nodes().end(), 1),
                 std::count(tree->node.begin(), tree->node.end(), 1), standing, closed, solved, r.begun_again,
                 r.taken_back, r.looks.went_on, r.looks.points_on);
            text += told_apart_by_level(world, r);
            std::set<const LazyLevels*> kept;  // one for all cells of one asset
            long by_blocks = 0;
            std::size_t tables = 0, records = 0, own = 0;
            for (const auto& [c, at] : r.cuts) {
                const Asset& asset = world.asset(c);
                by_blocks += at->by_unknown ? 0 : 1;
                if (kept.insert(asset.levels.get()).second) {
                    tables += levels_of(asset).bytes();
                    records += asset.levels->record.bytes();
                    own += operator_bytes(asset);
                }
            }
            line(&text,
                 "operators: %ld cells go by blocks, %zu by their own operator; of %zu assets the tables between "
                 "blocks hold "
                 "%.3f GB, the rows of the record %.3f GB, the operators as they are %.3f GB",
                 by_blocks, r.cuts.size() - static_cast<std::size_t>(by_blocks), kept.size(),
                 static_cast<double>(tables) / 1e9, static_cast<double>(records) / 1e9, static_cast<double>(own) / 1e9);
        }
        line(&text, "lines of the looks: %ld tried, %ld went on, %ld segments, %ld events", tried, went_on,
             r.looks.segments, r.looks.events);
        line(&text, "sources: %zu taken, %ld connections, %ld lines, %ld segments", s.taken.size(), s.connections,
             s.lines, s.segments);
        const auto percent = [](Real part, Real whole) { return whole > 0 ? shown(100 * part / whole) : 0; };
        line(&text, "sources: %zu lamps met of %zu, %ld of them after the sources had begun", s.met.size(),
             world.source_index().lamps(), s.met_late);
        line(&text,
             "sources: %ld lines of faces to lamps, %ld of them to lamps near their piece, each for at most %.3g; of "
             "the "
             "lamps' worth %.2f %% in branches with one line, %.2f %% at lamps to which none went",
             s.lamps.lines, s.lamps.near_lines, shown(s.lamps.line_worth), percent(s.lamps.shared, s.lamps.worth),
             percent(s.lamps.without, s.lamps.worth));
        // (The lines of sources without extent, a lamp's own among them, are always sent once, after the waves.)
        if (frame.sources_begun_at < 0) {
            line(&text, "sources: begun after the last wave of %d; 0 pieces of faces laid anew", r.waves);
        } else {
            line(&text, "sources: begun after wave %d of %d; %ld pieces of faces laid anew", frame.sources_begun_at,
                 r.waves, frame.pieces_anew);
        }
        line(&text, "light: %d waves, %ld multiply-adds, %ld unknowns touched in %zu cells, rest %.3g", l.waves,
             l.multiply_adds, l.unknowns_touched, l.cells.size(), shown(l.rest));
        text += "light: unknowns still changing by wave, %: " + still_changing(l) + "\n";
        line(&text, "rows: the largest of an asked entry %.6f of its measure; of a cell %.6f, %ld above 1",
             shown(r.looks.largest_row), shown(largest_row), above_one);
        line(
            &text,
            "cells: of what arrives, turned by sharp surfaces to where no line of it was found, unknown, %.3g at most; "
            "left out, for it could never leave, %.3g at most",
            shown(missed), shown(shut_in));
        // Equal cells have one asset, and one that is kept is not made again: assets are not counted by cell.
        const World::Counts w = world.counts();
        line(&text,
             "world: %ld cells met, %ld of them not in the solve; %ld assets made; regions tested %ld, sources "
             "tested %ld",
             w.cells_cut, w.cells_cut - static_cast<long>(r.cells.size()), w.assets, w.regions_tested,
             w.sources_tested);
        return text;
    }

}  // namespace bolt::gaze
