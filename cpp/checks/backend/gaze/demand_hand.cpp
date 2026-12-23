// The waves of demand (docs/gaze.md 6) on systems made by hand and by numbers: closed forms, the
// transposes against the blocks applied forward, the end of the waves against the settled system, and
// the same bits on one thread and on many.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <map>
#include <string>
#include <tuple>

#include <omp.h>

#include "bolt/backend/gaze/demand.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr Colour ONE{1, 1, 1};
    const SetId IN{SetKind::IN, 0}, OUT{SetKind::OUT, 0}, PRIVATE{SetKind::PRIVATE, 0};

    struct Triplet {
        SetId from, to;
        int column = 0, row = 0;
        Colour value{};
        bool kept = false;
    };

    // A cell by its triplets, kept beside the asset made from them.
    struct HandCell {
        std::vector<Triplet> triplets;
        Asset asset;
    };

    struct System {
        std::map<int, HandCell> cells;
        std::map<Port, Relation> sees;
        std::vector<FirstEvent> camera;

        Transport transport() const {
            return {[this](int c) -> const Asset& { return cells.at(c).asset; },
                    [this](const std::vector<Looking>& looks) {
                        std::vector<std::vector<Relation>> found(looks.size());
                        for (std::size_t n = 0; n < looks.size(); ++n) {
                            for (const Port& port : looks[n].in) {
                                found[n].push_back(sees.at(port));
                            }
                        }
                        return found;
                    }};
        }
        Measurement measurement() const {
            Measurement m;
            m.beams = 1;
            m.events = camera;
            return m;
        }
    };

    // The unknowns of a system by (cell, part, set, index); part: 0 x, 1 y, 2 z, 3 p.
    using Place = std::tuple<int, int, int>;
    using Values = std::map<Place, Colour>;

    // `faces[i]`: the face of in-entry i; the measures nu are given, the private measures and the
    // shares follow from the triplets.
    HandCell hand_cell(std::vector<Real> in, std::vector<Real> out, int privates, std::vector<int> faces,
                       std::vector<Triplet> triplets) {
        HandCell c;
        c.triplets = std::move(triplets);
        Asset& a = c.asset;
        a.entries.in_measure = in;
        a.entries.out_measure = out;
        // A piece of its own for every in-entry.
        for (std::size_t i = 0; i < in.size(); ++i) {
            a.entries.pieces.emplace_back();
            a.entries.pieces.back().face = faces[i];
            a.entries.in_ref.push_back({static_cast<int>(i), 0});
        }
        a.entries.out_ref.resize(out.size());
        a.broad.sets.push_back({"held", privates, 1});
        a.face_in.resize(static_cast<std::size_t>(1 + *std::max_element(faces.begin(), faces.end())));
        for (std::size_t i = 0; i < faces.size(); ++i) {
            a.face_in[static_cast<std::size_t>(faces[i])].push_back(static_cast<int>(i));
        }
        std::map<std::pair<int, int>, SparseBlock> broad;
        for (const Triplet& t : c.triplets) {
            SparseBlock& b = t.kept ? a.through : broad[{static_cast<int>(t.from.kind), static_cast<int>(t.to.kind)}];
            b.rows.push_back(t.row);
            b.cols.push_back(t.column);
            b.vals.push_back(t.value);
        }
        for (auto& [ends, block] : broad) {
            a.broad.blocks.push_back({{static_cast<SetKind>(ends.first), 0},
                                      {static_cast<SetKind>(ends.second), 0},
                                      Arrival::MIXED,
                                      std::move(block)});
        }
        // m = S nu + M m from below, as many times as a private bounce can matter.
        std::vector<Colour> m(static_cast<std::size_t>(privates)), y(out.size()), z(out.size());
        const auto gather = [&](SetKind to, std::vector<Colour>* sum, bool kept) {
            for (const Triplet& t : c.triplets) {
                if (t.to.kind == to && t.kept == kept) {
                    const Colour from = t.from.kind == SetKind::IN ? in[static_cast<std::size_t>(t.column)] * ONE
                                                                   : m[static_cast<std::size_t>(t.column)];
                    Colour& s = (*sum)[static_cast<std::size_t>(t.row)];
                    s = s + t.value * from;
                }
            }
        };
        for (int k = 0; k < 1000; ++k) {
            std::vector<Colour> next(m.size());
            gather(SetKind::PRIVATE, &next, false);
            m = next;
        }
        gather(SetKind::OUT, &y, false);
        gather(SetKind::OUT, &z, true);
        for (std::size_t j = 0; j < out.size(); ++j) {
            a.reflected_share.push_back((1 / out[j]) * y[j]);
            a.through_share.push_back(std::max({z[j].x, z[j].y, z[j].z}) / out[j]);
        }
        a.private_measure.push_back(m);
        return c;
    }

    // One in-entry and one out-entry of measure 1, reflecting `r` through one private unknown,
    // letting `t` through.
    HandCell simple_cell(Real r, Real t) {
        return hand_cell({1}, {1}, 1, {0},
                         {{IN, PRIVATE, 0, 0, r * ONE}, {PRIVATE, OUT, 0, 0, ONE}, {IN, OUT, 0, 0, t * ONE, true}});
    }

    Relation sees_all_of(Port in, Port out, Through by) {
        Relation r;
        r.in = in;
        r.seen.push_back({out, 1});
        r.by = by;
        return r;
    }

    Values values_of(const Region& region) {
        Values v;
        for (const auto& [cell, d] : region.demand) {
            const auto put = [&, c = cell](int part, const std::vector<Colour>& x) {
                for (std::size_t k = 0; k < x.size(); ++k) {
                    v[{c, part, static_cast<int>(k)}] = x[k];
                }
            };
            put(0, d.in);
            put(1, d.out);
            put(2, d.through);
            put(3, d.sets.at(0));
        }
        return v;
    }

    // The settled demand of the transport a region ended with: w = c + A^T w written out from the
    // system's own triplets and relations, until no value changes.
    Values settled(const System& s, const Region& region) {
        std::vector<std::tuple<Place, Place, Colour>> links;  // demand of the first gives to the second
        for (const int c : region.cells) {
            const HandCell& cell = s.cells.at(c);
            for (const Triplet& t : cell.triplets) {
                const int to = t.to.kind == SetKind::PRIVATE ? 3 : (t.kept ? 2 : 1);
                links.push_back({{c, to, t.row}, {c, t.from.kind == SetKind::IN ? 0 : 3, t.column}, t.value});
            }
            for (std::size_t f = 0; f < cell.asset.face_in.size(); ++f) {
                if (!region.asked.contains({c, static_cast<int>(f)})) {
                    continue;
                }
                for (const int i : cell.asset.face_in[f]) {
                    const Relation& r = s.sees.at({c, i});
                    for (const Seen& seen : r.seen) {
                        const Real nu = s.cells.at(seen.out.cell)
                                            .asset.entries.out_measure.at(static_cast<std::size_t>(seen.out.entry));
                        const Colour w = (seen.measure / nu) * ONE;
                        links.push_back({{c, 0, i}, {seen.out.cell, 1, seen.out.entry}, w});
                        if (r.by == Through::FIELD) {
                            links.push_back({{c, 0, i}, {seen.out.cell, 2, seen.out.entry}, w});
                        }
                    }
                    for (const LineEnd& e : r.ends) {
                        for (const auto& [u, w] : e.row) {
                            links.push_back({{c, 0, i}, {e.cell, u.set.kind == SetKind::IN ? 0 : 3, u.index}, w});
                        }
                    }
                }
            }
        }
        Values start;
        for (const FirstEvent& e : s.camera) {
            for (const auto& [u, w] : e.row) {
                Colour& v = start[{e.cell, u.set.kind == SetKind::IN ? 0 : 3, u.index}];
                v = v + w;
            }
        }
        Values w = start;
        for (int k = 0; k < 4000; ++k) {
            Values next = start;
            for (const auto& [from, to, value] : links) {
                if (const auto found = w.find(from); found != w.end()) {
                    Colour& v = next[to];
                    v = v + value * found->second;
                }
            }
            if (k > 0 && next.size() == w.size() &&
                std::equal(next.begin(), next.end(), w.begin(), [](const auto& a, const auto& b) {
                    return a.second.x == b.second.x && a.second.y == b.second.y && a.second.z == b.second.z;
                })) {
                break;
            }
            w = std::move(next);
        }
        return w;
    }

    Colour at(const Values& v, Place p) {
        const auto found = v.find(p);
        return found == v.end() ? Colour{} : found->second;
    }

    Real largest(Colour c) {
        return std::max({c.x, c.y, c.z});
    }

    bool near(const char* what, Real got, Real expected, Real tolerance) {
        const bool ok = std::abs(got - expected) <= tolerance * std::max(std::abs(expected), Real(1));
        std::printf("  %-52s %.12g, expected %.12g%s\n", what, double(got), double(expected), ok ? "" : "  FAILS");
        return ok;
    }

    bool holds(const char* what, bool ok) {
        std::printf("  %-52s %s\n", what, ok ? "yes" : "FAILS");
        return ok;
    }

    // At one price that stays: anything may be held.
    GazeCounts counts_at(Real price) {
        GazeCounts c;
        c.price = price;
        c.held_most = std::numeric_limits<Real>::max();
        c.max_waves = 4096;
        c.still_waves = 2;
        return c;
    }

    // What the end of the waves promises, on the settled system: no face left out has D over the
    // price, no cell left out has T over it, and what the waves hold is at most the settled demand
    // and below it by no more than R allows.
    bool promises(const System& s, const Region& region, Real price) {
        const Values w = settled(s, region);
        Real face = 0, cell = 0;
        for (const auto& [c, d] : region.demand) {
            const Asset& a = s.cells.at(c).asset;
            if (region.joined.contains(c)) {
                for (std::size_t f = 0; f < a.face_in.size(); ++f) {
                    Colour sum{};
                    for (const int i : a.face_in[f]) {
                        sum = sum + a.entries.in_measure[static_cast<std::size_t>(i)] * at(w, {c, 0, i});
                    }
                    if (!region.asked.contains({c, static_cast<int>(f)})) {
                        face = std::max(face, largest(sum));
                    }
                }
                continue;
            }
            Colour sum{};
            for (int i = 0; i < a.entries.in_count(); ++i) {
                sum = sum + a.entries.in_measure[static_cast<std::size_t>(i)] * at(w, {c, 0, i});
            }
            for (int j = 0; j < a.entries.out_count(); ++j) {
                const auto k = static_cast<std::size_t>(j);
                sum = sum + a.entries.out_measure[k] *
                                (a.reflected_share[k] * at(w, {c, 1, j}) + a.through_share[k] * at(w, {c, 2, j}));
            }
            for (std::size_t k = 0; k < a.private_measure[0].size(); ++k) {
                sum = sum + a.private_measure[0][k] * at(w, {c, 3, static_cast<int>(k)});
            }
            cell = std::max(cell, largest(sum));
        }
        const Real round = numerics().check_read_exact;
        const bool ok = face <= price * (1 + round) && cell <= price * (1 + round);
        std::printf("    price %-8g cells %zu, faces %zu, waves %d, last ratio %.6f; settled: largest D left out %.6g, "
                    "largest T left out %.6g%s\n",
                    double(price), region.cells.size(), region.asked.size(), region.waves, double(region.ratios.back()),
                    double(face), double(cell), ok ? "" : "  FAILS");
        return ok;
    }

    bool settled_at_price_zero(const System& s) {
        const Region region = find_region(s.transport(), s.measurement(), counts_at(0));
        const Values w = settled(s, region), got = values_of(region);
        Real error = 0;
        for (const auto& [place, value] : w) {
            const Colour g = at(got, place);
            for (int h = 0; h < 3; ++h) {
                if (value[h] > 0) {
                    error = std::max(error, std::abs(g[h] - value[h]) / value[h]);
                }
            }
        }
        std::printf("    price 0: %zu cells, %d waves, largest relative difference from the settled demand %.3g\n",
                    region.cells.size(), region.waves, double(error));
        return holds("within the stop of the waves", error <= numerics().solve_stop + numerics().check_read_exact);
    }

    // A emits 1 and reflects .5, B reflects .4, the camera sees what leaves B. Demand is back at a
    // private unknown every fourth wave: windows of one and two waves prove nothing, that of four gives .2.
    bool two_cells() {
        std::printf("two cells facing each other\n");
        System s;
        s.cells[0] = simple_cell(Real(0.5), 0);
        s.cells[1] = simple_cell(Real(0.4), 0);
        s.sees[{0, 0}] = sees_all_of({0, 0}, {1, 0}, Through::NONE);
        s.sees[{1, 0}] = sees_all_of({1, 0}, {0, 0}, Through::NONE);
        s.camera.push_back({0, 1, {{{PRIVATE, 0}, ONE}}, 1});
        const Region region = find_region(s.transport(), s.measurement(), counts_at(0));
        const Values w = values_of(region);
        const Real stop = 2 * numerics().solve_stop;
        bool ok = near("w of what leaves B", at(w, {1, 3, 0}).x, Real(1.25), stop);
        ok &= near("w of what leaves A (the light on B is it times 1)", at(w, {0, 3, 0}).x, Real(0.5), stop);
        ok &= near("the ratio of windows of four waves", region.ratios.back(), Real(0.2), numerics().check_read_exact);
        ok &= near("cells", static_cast<Real>(region.cells.size()), 2, 0);
        return ok & settled_at_price_zero(s);
    }

    // Cell k sees cell k + 1 only; each reflects one half.
    bool chain() {
        std::printf("a chain of eight cells that reflect one half\n");
        System s;
        const int n = 8;
        for (int k = 0; k < n; ++k) {
            s.cells[k] = simple_cell(Real(0.5), 0);
            s.sees[{k, 0}] = k + 1 < n ? sees_all_of({k, 0}, {k + 1, 0}, Through::NONE) : Relation{};
            s.sees[{k, 0}].in = {k, 0};
        }
        s.camera.push_back({0, 0, {{{IN, 0}, ONE}}, 1});
        const Region all = find_region(s.transport(), s.measurement(), counts_at(0));
        bool ok =
            near("w of the light on the last cell", at(values_of(all), {n - 1, 0, 0}).x, std::ldexp(Real(1), 1 - n), 0);
        ok &= near("the bound of what is left", all.rest, 0, 0);
        // T of cell k is 2^-k, over .1 up to k = 3; the demand on what leaves cell 4 is held.
        const Region some = find_region(s.transport(), s.measurement(), counts_at(Real(0.1)));
        ok &= near("cells in the solve at the price .1", static_cast<Real>(some.cells.size()), 4, 0);
        ok &= near("the demand held on what leaves cell 4", at(values_of(some), {4, 1, 0}).x, Real(0.125), 0);
        ok &= near("faces asked", static_cast<Real>(some.asked.size()), 4, 0);
        // What the camera sees directly in a twentieth of a beam is asked at a twentieth of the price, what it
        // lights is not.
        System small = s;
        small.camera = {{0, 0, {{{IN, 0}, Real(0.05) * ONE}}, Real(0.05)}};
        const Region little = find_region(small.transport(), small.measurement(), counts_at(Real(0.1)));
        ok &= near("faces asked where the camera sees .05 of a beam", static_cast<Real>(little.asked.size()), 1, 0);
        ok &= near("cells in the solve then", static_cast<Real>(little.cells.size()), 1, 0);
        ok &= near("H, the T of the cell behind it", little.held, Real(0.025), numerics().check_read_exact);
        ok &= near("B, what the camera reads under radiance 1", little.reads, Real(0.05), numerics().check_read_exact);
        // H / B is 2^-(k + 1) with cells 0 to k in the solve: under a tenth from k = 3, at the price 2^-4.
        GazeCounts tenth = counts_at(1);
        tenth.held_most = Real(0.1);
        const Region part = find_region(s.transport(), s.measurement(), tenth);
        ok &= near("cells in the solve where a tenth of B may be held", static_cast<Real>(part.cells.size()), 4, 0);
        ok &= near("the price it ended at", part.price, Real(0.0625), 0);
        ok &= near("H there", part.held, Real(0.0625), 0);
        // Of each cell but the first, which the camera reads on its in-entry: out to private, private to in,
        // and the look that brought it.
        ok &= near("multiply-adds at the price 0", static_cast<Real>(all.multiply_adds), static_cast<Real>(3 * (n - 1)),
                   0);
        return ok & settled_at_price_zero(s);
    }

    // Three cells that each see the next one only, r on one patch each: demand is back after six waves, with
    // the factor r^3.
    bool ring(Real r) {
        std::printf("a one-way ring of three cells that reflect %g\n", double(r));
        System s;
        for (int k = 0; k < 3; ++k) {
            s.cells[k] = simple_cell(r, 0);
            s.sees[{k, 0}] = sees_all_of({k, 0}, {(k + 1) % 3, 0}, Through::NONE);
        }
        s.camera.push_back({0, 0, {{{PRIVATE, 0}, ONE}}, 1});
        const Region all = find_region(s.transport(), s.measurement(), counts_at(0));
        const Real first = 1 / (1 - r * r * r), stop = 2 * numerics().solve_stop;
        bool ok = near("w of what leaves the cell the camera sees", at(values_of(all), {0, 3, 0}).x, first, stop);
        ok &= near("w of what leaves the next", at(values_of(all), {1, 3, 0}).x, r * first, stop);
        std::printf("    price 0: %d waves, last ratio %.4f\n", all.waves, double(all.ratios.back()));
        for (const Real price : {Real(0.5), Real(0.03)}) {
            ok &= promises(s, find_region(s.transport(), s.measurement(), counts_at(price)), price);
        }
        return ok & settled_at_price_zero(s);
    }

    // Two walls that face each other, one patch each of albedo .5.
    bool two_walls() {
        std::printf("two walls of albedo .5, one patch each\n");
        System s;
        for (int k = 0; k < 2; ++k) {
            s.cells[k] = simple_cell(Real(0.5), 0);
            s.sees[{k, 0}] = sees_all_of({k, 0}, {1 - k, 0}, Through::NONE);
        }
        s.camera.push_back({0, 0, {{{PRIVATE, 0}, ONE}}, 1});
        const Region some = find_region(s.transport(), s.measurement(), counts_at(Real(0.03)));
        const Values w = values_of(find_region(s.transport(), s.measurement(), counts_at(0)));
        const Real stop = 2 * numerics().solve_stop;
        bool ok = near("w of the wall that is seen", at(w, {0, 3, 0}).x, Real(4) / 3, stop);
        ok &= near("w of the other", at(w, {1, 3, 0}).x, Real(2) / 3, stop);
        return ok & promises(s, some, Real(0.03)) & settled_at_price_zero(s);
    }

    // x = y + z, y = .4 x, z = .5 x: from one broad response to the next the factor is .4 / (1 - .5) = .8,
    // of one wave it is .9. A second face receives a hundredth of the demand that settles at 10.
    bool slow_loop() {
        std::printf("a loop through a broad and a passing part\n");
        System s;
        s.cells[0] = hand_cell({1, 1}, {1}, 0, {0, 1},
                               {{IN, OUT, 0, 0, Real(0.4) * ONE},
                                {IN, OUT, 0, 0, Real(0.5) * ONE, true},
                                {IN, OUT, 1, 0, Real(0.01) * ONE}});
        s.sees[{0, 0}] = sees_all_of({0, 0}, {0, 0}, Through::FIELD);
        s.sees[{0, 1}].in = {0, 1};
        s.camera.push_back({0, 0, {{{IN, 0}, ONE}}, 1});
        const Region all = find_region(s.transport(), s.measurement(), counts_at(0));
        const Values w = values_of(all);
        const Real stop = 2 * numerics().solve_stop;
        bool ok = near("w of the light on the first face", at(w, {0, 0, 0}).x, 10, stop);
        ok &= near("w of the light on the second", at(w, {0, 0, 1}).x, Real(0.1), stop);
        ok &= near("the ratio of windows of one wave (one response: .8)", all.ratios.back(), Real(0.9),
                   numerics().check_read_exact);
        const Region under = find_region(s.transport(), s.measurement(), counts_at(Real(0.099)));
        const Region over = find_region(s.transport(), s.measurement(), counts_at(Real(0.101)));
        ok &= near("faces asked at the price .099 (D settles at .1)", static_cast<Real>(under.asked.size()), 2, 0);
        ok &= near("faces asked at the price .101", static_cast<Real>(over.asked.size()), 1, 0);
        std::printf("    waves: %d at .099, %d at .101\n", under.waves, over.waves);
        ok &= promises(s, under, Real(0.099));
        ok &= promises(s, over, Real(0.101));
        return ok;
    }

    // Two private unknowns that light each other (.6 and .7) behind the only face: the inside is a loop
    // of its own, slower than the way in and out.
    bool private_loop() {
        std::printf("a loop inside a cell\n");
        System s;
        s.cells[0] = hand_cell({1}, {1}, 2, {0},
                               {{IN, PRIVATE, 0, 0, Real(0.3) * ONE},
                                {PRIVATE, PRIVATE, 0, 1, Real(0.6) * ONE},
                                {PRIVATE, PRIVATE, 1, 0, Real(0.7) * ONE},
                                {PRIVATE, OUT, 1, 0, Real(0.2) * ONE}});
        s.sees[{0, 0}] = sees_all_of({0, 0}, {0, 0}, Through::NONE);
        s.camera.push_back({0, 0, {{{PRIVATE, 1}, ONE}}, 1});
        // p0 = .3 x + .7 p1, p1 = .6 p0, x = y = .2 p1: w_p1 = 1 + .7 w_p0 + .2 w_y, w_p0 = .6 w_p1,
        // w_y = w_x = .3 w_p0.
        const Real p1 = 1 / (1 - Real(0.42) - Real(0.2) * Real(0.3) * Real(0.6));
        const Region all = find_region(s.transport(), s.measurement(), counts_at(0));
        const Values w = values_of(all);
        const Real stop = 2 * numerics().solve_stop;
        bool ok = near("w of the unknown the camera sees", at(w, {0, 3, 1}).x, p1, stop);
        ok &= near("w of the other", at(w, {0, 3, 0}).x, Real(0.6) * p1, stop);
        ok &= near("w of the light on the face", at(w, {0, 0, 0}).x, Real(0.18) * p1, stop);
        return ok & settled_at_price_zero(s);
    }

    // Beside a lit patch the camera sees two that light only each other (.99): no light from outside comes to
    // them, their demand never comes to an in-entry, and the waves do not wait for it.
    bool closed_inside() {
        std::printf("an inside that nothing from outside lights\n");
        System s;
        s.cells[0] = hand_cell({1}, {1}, 3, {0},
                               {{IN, PRIVATE, 0, 0, Real(0.5) * ONE},
                                {PRIVATE, OUT, 0, 0, ONE},
                                {PRIVATE, PRIVATE, 1, 2, Real(0.99) * ONE},
                                {PRIVATE, PRIVATE, 2, 1, Real(0.99) * ONE}});
        s.cells[1] = simple_cell(Real(0.5), 0);
        s.sees[{0, 0}] = sees_all_of({0, 0}, {1, 0}, Through::NONE);
        s.sees[{1, 0}] = sees_all_of({1, 0}, {0, 0}, Through::NONE);
        s.camera.push_back({0, 0, {{{PRIVATE, 0}, ONE}, {{PRIVATE, 1}, ONE}}, 1});
        const Region all = find_region(s.transport(), s.measurement(), counts_at(0));
        const Values w = values_of(all);
        std::printf("    price 0: %d waves\n", all.waves);
        return near("w of the patch that is lit", at(w, {0, 3, 0}).x, Real(4) / 3, 2 * numerics().solve_stop) &
               holds("ended as soon as two walls of .5 do", all.waves <= 47);
    }

    // Numbers keyed by the system and a count.
    class Numbers {
    public:
        explicit Numbers(std::uint64_t stream) : stream_(stream) {}
        Real next() { return keyed_uniform(stream_, count_++, 0, 0); }
        int below(int n) { return static_cast<int>(next() * static_cast<Real>(n)); }
        Colour colour() { return {next(), next(), next()}; }

    private:
        std::uint64_t stream_, count_ = 0;
    };

    // Cells with several faces, private unknowns and all blocks, entries that see several cells, both
    // ways of what comes through, and line ends.
    System random_system(std::uint64_t stream, int cells) {
        Numbers u(stream);
        System s;
        const int faces = 3, entries = 12, privates = 5;
        for (int c = 0; c < cells; ++c) {
            std::vector<Real> in, out;
            std::vector<int> face;
            std::vector<Triplet> t;
            for (int k = 0; k < entries; ++k) {
                in.push_back(Real(0.1) + u.next());
                out.push_back(Real(0.1) + u.next());
                face.push_back(k % faces);
            }
            // A row of `terms` values that takes the share `rho` of radiance 1.
            const auto fill = [&](const SetId& from, const SetId& to, int rows, int columns, int terms, Real rho,
                                  bool kept) {
                for (int r = 0; r < rows; ++r) {
                    for (int k = 0; k < terms; ++k) {
                        const int column = u.below(columns);
                        const Real measure = to.kind == SetKind::OUT ? out[static_cast<std::size_t>(r)] : Real(1);
                        const Real light = from.kind == SetKind::IN ? in[static_cast<std::size_t>(column)] : Real(1);
                        t.push_back({from, to, column, r, (rho * measure / (light * terms)) * u.colour(), kept});
                    }
                }
            };
            fill(IN, PRIVATE, privates, entries, 4, Real(0.6), false);
            fill(PRIVATE, PRIVATE, privates, privates, 2, Real(0.4), false);
            fill(PRIVATE, OUT, entries, privates, 2, Real(0.5), false);
            fill(IN, OUT, entries, entries, 2, Real(0.2), false);
            fill(IN, OUT, entries, entries, 1, Real(0.3), true);
            s.cells[c] = hand_cell(in, out, privates, face, t);
        }
        for (int c = 0; c < cells; ++c) {
            for (int i = 0; i < entries; ++i) {
                Relation r;
                r.in = {c, i};
                const Real nu = s.cells[c].asset.entries.in_measure[static_cast<std::size_t>(i)];
                r.by = u.next() < Real(0.5) ? Through::FIELD : Through::LINES;
                for (int k = 0; k < 4; ++k) {
                    r.seen.push_back({{u.below(cells), u.below(entries)}, nu * u.next() / 4});
                }
                if (r.by == Through::LINES) {
                    for (int k = 0; k < 2; ++k) {
                        LineEnd e;
                        e.cell = u.below(cells);
                        const Asset& a = s.cells[e.cell].asset;
                        const int j = u.below(entries), p = u.below(privates);
                        e.row.push_back(
                            {{IN, j}, (nu / (10 * a.entries.in_measure[static_cast<std::size_t>(j)])) * u.colour()});
                        e.row.push_back({{PRIVATE, p}, (nu / 10) * u.colour()});
                        r.ends.push_back(e);
                    }
                }
                s.sees[r.in] = r;
            }
        }
        s.camera.push_back({0, 0, {{{IN, 0}, u.colour()}, {{PRIVATE, 2}, u.colour()}}, 1});
        s.camera.push_back({1, cells / 2, {{{PRIVATE, 1}, u.colour()}}, 1});
        return s;
    }

    bool same_bits(const Region& a, const Region& b) {
        const Values va = values_of(a), vb = values_of(b);
        return a.cells == b.cells && a.asked == b.asked && a.waves == b.waves && va.size() == vb.size() &&
               std::equal(va.begin(), va.end(), vb.begin(), [](const auto& x, const auto& y) {
                   return x.first == y.first && x.second.x == y.second.x && x.second.y == y.second.y &&
                          x.second.z == y.second.z;
               });
    }

    // The region handed over while the waves go on: once at most, never more than the end has, its relations and
    // those returned together the end's; and the waves end as without it. How often it was handed over.
    int hands_over(const System& s, const GazeCounts& counts, const Region& plain, bool* ok) {
        int calls = 0;
        Region early;
        const Region rest = find_region(s.transport(), s.measurement(), counts, [&](Region&& region) {
            ++calls;
            early = std::move(region);
        });
        bool good = calls <= 1 && same_bits(rest, plain);
        std::set<Port> both;
        for (const Region* r : std::initializer_list<const Region*>{&early, &rest}) {
            for (const auto& [in, relation] : r->relations) {
                good = good && both.insert(in).second && relation.in == in;
            }
        }
        good = good && both.size() == plain.relations.size();
        good = good && std::includes(plain.asked.begin(), plain.asked.end(), early.asked.begin(), early.asked.end());
        good = good && early.cells.size() <= plain.cells.size() &&
               std::equal(early.cells.begin(), early.cells.end(), plain.cells.begin());
        const Values end = values_of(plain);
        for (const auto& [unknown, w] : values_of(early)) {
            const Colour most = at(end, unknown);
            good = good && w.x <= most.x && w.y <= most.y && w.z <= most.z;
        }
        if (!good) {
            *ok = holds("a region handed over before the end", false);
        }
        return calls;
    }

    bool random_systems() {
        std::printf("systems by numbers\n");
        bool ok = true;
        int early = 0, early_unasked = 0;
        for (std::uint64_t stream = 1; stream <= 3; ++stream) {
            const System s = random_system(stream, 24);
            ok &= settled_at_price_zero(s);
            // Over every demand there is: the waves go on in the cells that the camera sees.
            const GazeCounts nothing = counts_at(1 / numerics().check_two_level);
            const Region unasked = find_region(s.transport(), s.measurement(), nothing);
            ok &= unasked.relations.empty() || holds("nothing is asked at that price", false);
            early_unasked += hands_over(s, nothing, unasked, &ok);
            GazeCounts at_once = nothing;
            at_once.still_waves = 0;
            hands_over(s, at_once, unasked, &ok);
            for (const Real price : {Real(0.3), Real(0.1), Real(0.01), Real(0.001)}) {
                const Region many = find_region(s.transport(), s.measurement(), counts_at(price));
                ok &= promises(s, many, price);
                const int threads = omp_get_max_threads();
                omp_set_num_threads(1);
                const Region one = find_region(s.transport(), s.measurement(), counts_at(price));
                omp_set_num_threads(threads);
                if (!same_bits(one, many)) {
                    ok = holds("the same bits on one thread", false);
                }
                early += hands_over(s, counts_at(price), many, &ok);
                for (const int waves : {0, 1, 5}) {
                    GazeCounts sooner_or_later = counts_at(price);
                    sooner_or_later.still_waves = waves;
                    hands_over(s, sooner_or_later, many, &ok);
                }
            }
        }
        std::printf("    handed over before the end: %d of 12, and %d of 3 where nothing is asked\n", early, early_unasked);
        return ok & holds("some were handed over in both", early > 0 && early_unasked > 0);
    }

    // <w, A x> = <A^T w, x> for a cell whose blocks are held in every stored format.
    bool transposes() {
        std::printf("the transposes of the stored formats\n");
        Numbers u(7);
        const int in = 9, out = 11, held = 6;
        Asset a;
        a.entries.in_ref.resize(in);
        a.entries.out_ref.resize(out);
        a.broad.sets.push_back({"held", held, 1});
        const auto list = [&](int n, int step) {
            std::vector<int> v;
            for (int k = 0; k < n; k += step) {
                v.push_back(k);
            }
            return v;
        };
        const auto dense = [&](std::vector<int> rows, std::vector<int> cols) {
            DenseGroup g{std::move(rows), std::move(cols), {}};
            for (std::size_t k = 0; k < g.rows.size() * g.cols.size(); ++k) {
                g.values.push_back(u.colour());
            }
            return g;
        };
        LowRankGroup low{list(out, 2), list(held, 1), 3, {}, {}};
        for (std::size_t k = 0; k < low.rows.size() * 3; ++k) {
            low.left.push_back(u.colour());
        }
        for (std::size_t k = 0; k < low.cols.size() * 3; ++k) {
            low.right.push_back(u.colour());
        }
        SparseBlock sparse;
        for (int k = 0; k < 40; ++k) {
            sparse.rows.push_back(u.below(held));
            sparse.cols.push_back(u.below(in));
            sparse.vals.push_back(u.colour());
        }
        a.broad.blocks.push_back({IN, PRIVATE, Arrival::MIXED, sparse});
        a.broad.blocks.push_back(
            {PRIVATE, OUT, Arrival::MIXED, LowRankBlock{{low}, {dense(list(out, 3), list(held, 2))}}});
        a.broad.blocks.push_back({PRIVATE, PRIVATE, Arrival::MIXED, DenseBlock{{dense(list(held, 1), list(held, 1))}}});
        a.broad.blocks.push_back({IN, OUT, Arrival::MIXED, DenseBlock{{dense(list(out, 1), list(in, 2))}}});
        const auto fill = [&](std::vector<Colour>* v) {
            for (Colour& c : *v) {
                c = u.colour();
            }
        };
        CellDemand x = no_demand(a), w = no_demand(a), back = no_demand(a);
        fill(&x.in);
        fill(&x.sets[0]);
        fill(&w.out);
        fill(&w.sets[0]);
        std::vector<Colour> y(x.out.size()), p(x.sets[0].size());
        for (const Block& b : a.broad.blocks) {
            apply_block(b, b.from.kind == SetKind::IN ? x.in : x.sets[0], b.to.kind == SetKind::OUT ? y : p);
        }
        add_transposed(a, w, &back);
        const auto dot = [](const std::vector<Colour>& f, const std::vector<Colour>& g) {
            Colour sum{};
            for (std::size_t k = 0; k < f.size(); ++k) {
                sum = sum + f[k] * g[k];
            }
            return sum;
        };
        const Colour forward = dot(w.out, y) + dot(w.sets[0], p),
                     backward = dot(back.in, x.in) + dot(back.sets[0], x.sets[0]);
        return near("<A^T w, x> against <w, A x>", backward.y / forward.y, 1, numerics().check_read_exact);
    }

}  // namespace

int main() {
    bool ok = transposes();
    ok &= two_cells();
    ok &= chain();
    ok &= two_walls();
    ok &= ring(Real(0.5));
    ok &= ring(Real(0.95));
    ok &= slow_loop();
    ok &= private_loop();
    ok &= closed_inside();
    ok &= random_systems();
    std::printf("%s\n", ok ? "all hold" : "FAILS");
    return ok ? 0 : 1;
}
