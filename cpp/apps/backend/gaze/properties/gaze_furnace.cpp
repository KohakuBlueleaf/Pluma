// Property: the white furnace as an instrument (docs/gaze.md 2, its sums).
//
// Every face of the scene, and the sky, sends radiance 1 in every direction; nothing is solved. Printed by cell, as
// distributions over its entries:
//
// (B1) What an in-entry receives over its measure, sum_j mu_ij + sky_i + lost_i: 1 where every line has one origin.
// With solve=full from the full solve's transport (the hand-over and the empty space's table: exact columns, rows that
// hold to the quadrature); with solve=gaze from the look of every in-entry (rows that hold by construction).
//
// (B2) phi_j, the part of an out-entry's light that came through, read on the column of its reversed in-entry, with the
// row (K nu)_j / nu_j beside it; r_j, the reflected share; their sum. The private unknowns hold m_p = S nu + M m_p,
// found by its sum; a part that declares a measure (FieldPart::quadrature) is held against it. With solve=full phi is
// the free passage of the KEPT blocks alone; with solve=gaze it is the asset's, light that is turned included.
//
// (B3) With solve=gaze, the weight of the ends of an entry's lines at radiance 1, over what comes through.
//
// Then r / (1 - phi), and how many out-entries have it above 1: there statement 3 of section 2 promises nothing.
//
// A distribution is given by the least value, the hundredth, the tenth, the middle, the ninetieth, the ninety-ninth and
// the largest; the mean is weighted by the measure.
//
// Usage: gaze_furnace SCENE|CASE [key=value ...]
//
// solve: full | gaze; n, K: the counts of the cells; rooms: the chains' panes; hm, tc: the hand-over's lattice and the
// table's tolerance; width, height: the scene's picture (its camera is not used); cells: the lines of at most so many
// cells (0: all).
//
// look, points, line_price, tries, branch, demand, stream: the gaze's counts, and the demand every entry is asked with.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "../../../common/arguments.hpp"
#include "../../../common/entry.hpp"
#include "../worlds.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/solve/operators.hpp"
#include "bolt/backend/solve/transport.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/backend/gaze/look.hpp"

using namespace bolt;

namespace {

    struct Weighted {
        Real value = 0.0, weight = 0.0;
        int entry = 0;
    };

    // What an entry is, for the line that names the worst.
    std::string place_of(const UnifiedCell& cell, const CellEntries& e, int entry, bool in) {
        const EntryRef r = (in ? e.in_ref : e.out_ref)[static_cast<std::size_t>(entry)];
        const EntryPiece& p = e.pieces[static_cast<std::size_t>(r.piece)];
        Vec2 middle{};
        for (const Vec2 v : p.polygons.front()) {
            middle = middle + (1.0 / static_cast<Real>(p.polygons.front().size())) * v;
        }
        const Vec3 x = cell.placement.to_world(cell.geometry.faces[static_cast<std::size_t>(p.face)].point(middle));
        char text[128];
        std::snprintf(text, sizeof text, "face %d, square %d, at (%.3f %.3f %.3f), area %.2e", p.face, r.square,
                      static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z),
                      static_cast<double>(p.area));
        return text;
    }

    // One line of a distribution; the values are sorted here.
    void print_line(const std::string& what, std::vector<Weighted> v) {
        if (v.empty()) {
            return;
        }
        std::sort(v.begin(), v.end(), [](const Weighted& a, const Weighted& b) { return a.value < b.value; });
        const auto at = [&](Real share) {
            return static_cast<double>(v[static_cast<std::size_t>(share * static_cast<Real>(v.size() - 1))].value);
        };
        Real sum = 0.0, weight = 0.0, off[3] = {0.0, 0.0, 0.0};
        const Real steps[3] = {0.001, 0.01, 0.1};
        for (const Weighted& w : v) {
            sum += w.value * w.weight;
            weight += w.weight;
            for (int k = 0; k < 3; ++k) {
                off[k] += w.value > 1.0 + steps[k] ? w.weight : Real(0.0);
            }
        }
        std::printf("  %-34s %8zu | mean %.6f | %.4f %.4f %.4f %.4f %.4f %.4f %.4f | measure above 1.001, 1.01, 1.1: "
                    "%.1e %.1e %.1e\n",
                    what.c_str(), v.size(), static_cast<double>(sum / weight), at(0.0), at(0.01), at(0.1), at(0.5),
                    at(0.9), at(0.99), at(1.0), static_cast<double>(off[0] / weight),
                    static_cast<double>(off[1] / weight), static_cast<double>(off[2] / weight));
    }

    Real most(Colour c) {
        return std::max({c.x, c.y, c.z});
    }

    // The shares of a cell's rows with radiance 1 arriving (B2).
    struct Shares {
        std::vector<Weighted> through, row, reflected, both, held;
        // r / (1 - phi) over the out-entries that reflect; one with phi of 1 has none and is counted.
        std::vector<Weighted> kappa;
        int closed = 0;
    };

    // Adds the part's blocks from `x` on the in-entries and `held` on the private unknowns to the three results.
    void add_blocks(const FieldPart& part, const std::vector<Colour>& x, const std::vector<std::vector<Colour>>& held,
                    std::vector<std::vector<Colour>>& next, std::vector<Colour>& kept, std::vector<Colour>& mixed) {
        for (const Block& b : part.blocks) {
            if (b.from.kind == SetKind::PRODUCT || b.to.kind == SetKind::PRODUCT) {
                continue;
            }
            const std::vector<Colour>& from =
                b.from.kind == SetKind::IN ? x : held.at(static_cast<std::size_t>(b.from.index));
            std::vector<Colour>& to = b.to.kind == SetKind::PRIVATE ? next.at(static_cast<std::size_t>(b.to.index))
                                      : b.arrival == Arrival::KEPT  ? kept
                                                                    : mixed;
            apply_block(b, from, to);
        }
    }

    // The free passage by the column: by out-entry, what the reversed in-entry's light keeps on its way out through the
    // cell, by the largest channel.
    std::vector<Real> column_shares(const FieldPart& part, const CellEntries& e, int K) {
        std::vector<Colour> column(static_cast<std::size_t>(e.in_count()));
        for (const Block& b : part.blocks) {
            if (b.arrival == Arrival::KEPT && b.from.kind == SetKind::IN && b.to.kind == SetKind::OUT) {
                const SparseBlock t = triplets_of(b);
                for (std::size_t k = 0; k < t.vals.size(); ++k) {
                    Colour& sum = column[static_cast<std::size_t>(t.cols[k])];
                    sum = sum + t.vals[k];
                }
            }
        }
        std::vector<Real> share;
        for (const EntryRef& r : e.out_ref) {
            const int in = e.in_group[static_cast<std::size_t>(r.piece)].first + reversed_square(r.square, K);
            share.push_back(most(column[static_cast<std::size_t>(in)]));
        }
        return share;
    }

    // `through`: phi by out-entry. The row (K nu)_j / nu_j is taken from the KEPT blocks of the part.
    Shares shares_of(const FieldPart& part, const CellEntries& e, const std::vector<Real>& through) {
        const std::size_t outs = static_cast<std::size_t>(e.out_count());
        std::vector<Colour> x(static_cast<std::size_t>(e.in_count()));
        for (std::size_t i = 0; i < x.size(); ++i) {
            x[i] = {e.in_measure[i], e.in_measure[i], e.in_measure[i]};
        }
        std::vector<std::vector<Colour>> held, none;
        for (const PrivateSet& set : part.sets) {
            none.emplace_back(static_cast<std::size_t>(set.count));
        }
        held = none;
        std::vector<Colour> kept, mixed;
        for (Real change = 1.0; change > 0.0;) {
            std::vector<std::vector<Colour>> next = none;
            kept.assign(outs, Colour{});
            mixed.assign(outs, Colour{});
            add_blocks(part, x, held, next, kept, mixed);
            // The sum has settled when the largest change is rounding's beside the largest value.
            Real largest = 0.0;
            change = 0.0;
            for (std::size_t k = 0; k < next.size(); ++k) {
                for (std::size_t u = 0; u < next[k].size(); ++u) {
                    largest = std::max(largest, most(next[k][u]));
                    change = std::max(change, most(next[k][u] - held[k][u]));
                }
            }
            change = change > numerics().solve_stop * largest ? change : Real(0.0);
            held = std::move(next);
        }
        Shares s;
        for (std::size_t o = 0; o < outs; ++o) {
            const Real nu = e.out_measure[o];
            const int entry = static_cast<int>(o);
            const Real phi = through[o];
            const Real r = most(mixed[o]) / nu;
            s.through.push_back({phi, nu, entry});
            s.row.push_back({most(kept[o]) / nu, nu, entry});
            s.reflected.push_back({r, nu, entry});
            s.both.push_back({phi + r, nu, entry});
            if (phi < 1.0) {
                s.kappa.push_back({r / (1.0 - phi), nu, entry});
            } else {
                ++s.closed;
            }
        }
        // An unknown that receives next to nothing from outside has no ratio worth reading.
        Real largest = 0.0;
        for (const std::vector<Colour>& set : held) {
            for (const Colour& v : set) {
                largest = std::max(largest, most(v));
            }
        }
        for (std::size_t k = 0; part.quadrature && k < std::min(held.size(), part.quadrature->sets.size()); ++k) {
            for (std::size_t u = 0; u < held[k].size(); ++u) {
                if (most(held[k][u]) > numerics().solve_stop * largest) {
                    s.held.push_back(
                        {most(part.quadrature->sets[k][u]) / most(held[k][u]), most(held[k][u]), static_cast<int>(u)});
                }
            }
        }
        return s;
    }

    // The distributions of one cell (or of all), kept until they are printed.
    struct Record {
        std::vector<Weighted> received, lost, through, row, reflected, both, kappa, held, ends;
        void add(const Record& o) {
            const auto join = [](std::vector<Weighted>& a, const std::vector<Weighted>& b) {
                a.insert(a.end(), b.begin(), b.end());
            };
            join(received, o.received);
            join(lost, o.lost);
            join(through, o.through);
            join(row, o.row);
            join(kappa, o.kappa);
            join(reflected, o.reflected);
            join(both, o.both);
            join(held, o.held);
            join(ends, o.ends);
        }
        void print() const {
            print_line("(B1) received", received);
            print_line("(B1) of it lost", lost);
            print_line("(B2) phi, by the column", through);
            print_line("(B2) the free passage by the row", row);
            print_line("(B2) r, reflected", reflected);
            print_line("(B2) phi + r", both);
            print_line("(2.3) r / (1 - phi)", kappa);
            print_line("(B2) declared m_p over the sum's", held);
            print_line("(B3) lines' weight over P", ends);
        }
    };

    // The extremes of a cell's distributions, each with its place.
    void print_extremes(const Record& r, const UnifiedCell& cell, const CellEntries& e) {
        const auto say = [&](const char* what, const std::vector<Weighted>& v, bool in, bool least) {
            if (v.empty()) {
                return;
            }
            const auto less = [](const Weighted& a, const Weighted& b) { return a.value < b.value; };
            const Weighted w =
                least ? *std::min_element(v.begin(), v.end(), less) : *std::max_element(v.begin(), v.end(), less);
            std::printf("  the %s %s: %.6f, %s\n", least ? "least" : "largest", what, static_cast<double>(w.value),
                        place_of(cell, e, w.entry, in).c_str());
        };
        say("received", r.received, true, true);
        say("received", r.received, true, false);
        say("phi + r", r.both, false, false);
    }

    // What the ends of an entry's lines give it when every unknown they read holds what it holds at radiance 1.
    Real ends_weight(gaze::World& world, const gaze::Relation& relation) {
        Colour sum{};
        for (const gaze::LineEnd& end : relation.ends) {
            const gaze::Asset& a = world.asset(end.cell);
            for (const auto& [unknown, weight] : end.row) {
                const std::size_t u = static_cast<std::size_t>(unknown.index);
                const Real nu = unknown.set.kind == SetKind::IN ? a.entries.in_measure[u] : Real(0.0);
                sum = sum + weight * (unknown.set.kind == SetKind::IN
                                          ? Colour{nu, nu, nu}
                                          : a.private_measure.at(static_cast<std::size_t>(unknown.set.index))[u]);
            }
        }
        return most(sum);
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    bolt::setup::Arguments taken;
    if (!bolt::setup::take_arguments(argc, argv,
                                     {"SCENE|CASE [key=value ...]",
                                      1,
                                      {"solve", "n", "K", "rooms", "hm", "tc", "cutside", "width", "height", "cells",
                                       "look", "points", "line_price", "demand", "tries", "branch", "stream"}},
                                     &taken)) {
        return 2;
    }
    if (taken.positional.size() != 1) {
        throw std::invalid_argument("a scene or a case of truth_cases.hpp is needed");
    }
    const auto text = [&](const char* key, const char* fallback) {
        const auto it = taken.keys.find(key);
        return it == taken.keys.end() ? std::string(fallback) : it->second;
    };
    const auto count = [&](const char* key, const char* fallback) { return std::atoi(text(key, fallback).c_str()); };
    const std::string name = taken.positional[0];
    const int n = count("n", "8"), K = count("K", "4");
    const FieldBuildCounts passage{1, 1, 512, static_cast<std::uint64_t>(count("stream", "11"))};

    truth::WorldCells w = truth::world_by_name(name, {n, K, 1, passage}, count("rooms", "5"), count("width", "480"),
                                               count("height", "270"));
    std::vector<UnifiedCell>& cells = w.cells;
    const std::vector<std::string>& names = w.names;

    std::map<int, Record> records;
    std::vector<const CellEntries*> entries(cells.size(), nullptr);
    int closed = 0;
    const std::string solve = text("solve", "full");
    const Real table_c = taken.keys.count("tc") ? parse_real(taken.keys["tc"].c_str(), nullptr) : EMPTY_TABLE_C_DEFAULT;
    AssembledScene scene;
    const auto take_shares = [&](Record& r, const Shares& s) {
        r.through = s.through;
        r.reflected = s.reflected;
        r.both = s.both;
        r.held = s.held;
        r.row = s.row;
        r.kappa = s.kappa;
        closed += s.closed;
    };
    std::unique_ptr<Carrier> carrier;
    gaze::AssetStore store;
    std::unique_ptr<gaze::World> world;
    if (solve == "full") {
        scene = assemble(cells, count("hm", "8"), 8, count("cutside", "24"), table_c);
        const Operators ops = prepare_operators(cells, scene, passage);
        const Transport transport = make_transport(scene);
        for (std::size_t c = 0; c < cells.size(); ++c) {
            if (!cells[c].geometry.has_region()) {
                continue;
            }
            const CellEntries& e = scene.cell_entries[c];
            entries[c] = &e;
            Record& r = records[static_cast<int>(c)];
            take_shares(r, shares_of(*ops.parts[c], e, column_shares(*ops.parts[c], e, cells[c].geometry.K)));
            for (int i = 0; i < e.in_count(); ++i) {
                const std::size_t g =
                    static_cast<std::size_t>(scene.numbering.in_global[c][static_cast<std::size_t>(i)]);
                Real sum = 0.0;
                for (int k = transport.H.start[g]; k < transport.H.start[g + 1]; ++k) {
                    sum += transport.H.vals[static_cast<std::size_t>(k)] *
                           scene.measure(transport.H.cols[static_cast<std::size_t>(k)]);
                }
                // The sky by the reversed out-entry's share that meets nothing (docs/implementation/empty_space.md 4).
                const EntryRef ref = e.in_ref[static_cast<std::size_t>(i)];
                const int back = e.out_group[static_cast<std::size_t>(ref.piece)].first +
                                 reversed_square(ref.square, cells[c].geometry.K);
                const std::size_t o =
                    static_cast<std::size_t>(scene.numbering.out_global[c][static_cast<std::size_t>(back)]);
                const Real nu = e.in_measure[static_cast<std::size_t>(i)];
                r.received.push_back({sum / nu + transport.sink[o], nu, i});
                r.lost.push_back({transport.lost[o], nu, i});
            }
        }
    } else if (solve == "gaze") {
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : cells) {
            pointers.push_back(&c);
        }
        carrier = std::make_unique<Carrier>(pointers);
        world = std::make_unique<gaze::World>(*carrier, passage, count("cutside", "24"), store);
        gaze::GazeCounts g;
        g.look_side = count("look", "4");
        g.look_points = count("points", "2");
        g.line_price = parse_real(text("line_price", "1").c_str(), nullptr);
        g.max_tries = count("tries", "64");
        g.line_steps = 4 * passage.max_events;
        g.branch_target = parse_real(text("branch", "0.001").c_str(), nullptr);
        g.stream = passage.stream;
        const Real demand = parse_real(text("demand", "1").c_str(), nullptr);
        gaze::LookCounts done;
        Real apart = 0.0;
        for (std::size_t c = 0; c < cells.size(); ++c) {
            if (!cells[c].geometry.has_region()) {
                continue;
            }
            const gaze::Asset& a = world->asset(static_cast<int>(c));
            entries[c] = &a.entries;
            Record& r = records[static_cast<int>(c)];
            FieldPart part = a.broad;
            Block passage_block;
            passage_block.from = {SetKind::IN, 0};
            passage_block.to = {SetKind::OUT, 0};
            passage_block.arrival = Arrival::KEPT;
            passage_block.payload = a.through;
            part.blocks.push_back(std::move(passage_block));
            take_shares(r, shares_of(part, a.entries, a.through_share));
            for (std::size_t o = 0; o < a.reflected_share.size(); ++o) {
                apart = std::max(apart, std::fabs(most(a.reflected_share[o]) - r.reflected[o].value));
            }
            // A face's entries look out together; each is asked with the same demand.
            std::vector<gaze::Relation> looked;
            for (std::size_t f = 0; f < a.face_in.size(); ++f) {
                std::vector<gaze::Port> in;
                for (const int i : a.face_in[f]) {
                    in.push_back({static_cast<int>(c), i});
                }
                for (gaze::Relation& rel : gaze::look_out(*world, {static_cast<int>(c), static_cast<int>(f)}, in,
                                                          std::vector<Real>(in.size(), demand), g, &done)) {
                    looked.push_back(std::move(rel));
                }
            }
            for (const gaze::Relation& rel : looked) {
                const int i = rel.in.entry;
                Real sum = rel.lost;
                for (const gaze::Seen& s : rel.seen) {
                    sum += s.measure;
                }
                for (const gaze::SkySeen& s : rel.sky) {
                    sum += s.measure;
                }
                const Real nu = a.entries.in_measure[static_cast<std::size_t>(i)];
                r.received.push_back({sum / nu, nu, i});
                r.lost.push_back({rel.lost / nu, nu, i});
                if (rel.by == gaze::Through::LINES) {
                    r.ends.push_back({ends_weight(*world, rel) / rel.through, rel.through, i});
                }
            }
        }
        std::printf("the asset's reflected share against the sums of its blocks: at most %.2e apart\n",
                    static_cast<double>(apart));
        std::printf("looks %ld, directions %ld, points %ld, regions drawn %ld, lines %ld, largest row %.3e\n",
                    done.looks, done.directions, done.points, done.regions_drawn, done.lines,
                    static_cast<double>(done.largest_row));
    } else {
        throw std::invalid_argument("solve is full or gaze");
    }

    std::printf("%s, n %d K %d, solve %s: %zu cells with entries\n", name.c_str(), n, K, solve.c_str(), records.size());
    std::printf("columns: entries | mean | least, .01, .1, .5, .9, .99, largest\n");
    Record all;
    for (const auto& [c, r] : records) {
        all.add(r);
    }
    std::printf("all cells\n");
    all.print();
    Real above = 0.0, reflecting = 0.0;
    long count_above = 0;
    for (const Weighted& w : all.kappa) {
        reflecting += w.weight;
        if (w.value > 1.0) {
            above += w.weight;
            ++count_above;
        }
    }
    std::printf("  r / (1 - phi) above 1: %ld of %zu out-entries, %.2e of their measure; with phi of 1 or more: %d\n",
                count_above, all.kappa.size(), static_cast<double>(above / reflecting), closed);
    // The cells with the widest rows first.
    std::vector<std::pair<Real, int>> order;
    for (const auto& [c, r] : records) {
        Real worst = 0.0;
        for (const Weighted& w : r.received) {
            worst = std::max(worst, std::fabs(w.value - 1.0));
        }
        order.push_back({-worst, c});
    }
    std::sort(order.begin(), order.end());
    const std::size_t shown = count("cells", "6") > 0 ? static_cast<std::size_t>(count("cells", "6")) : order.size();
    for (std::size_t k = 0; k < std::min(shown, order.size()); ++k) {
        const std::size_t c = static_cast<std::size_t>(order[k].second);
        std::printf("cell %zu %s\n", c, names[c].c_str());
        const Record& r = records[order[k].second];
        r.print();
        print_extremes(r, cells[c], *entries[c]);
    }
    return 0;
}

int main(int argc, char** argv) {
    return bolt::setup::run_program(program_main, argc, argv);
}
