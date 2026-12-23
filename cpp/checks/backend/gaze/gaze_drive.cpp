// The waves of light (docs/gaze.md 7) on systems made by hand, against their closed forms: two cells, a chain, a loop
// with a private unknown, a lamp behind a mirror taken in both ways of section 5, the narrow light a line's end reads,
// a pair of cells no light reaches, and a random system against elimination, at one thread and at many.
#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

#include "bolt/backend/gaze/drive.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int MAX_WAVES = 4000;
    const SetId IN{SetKind::IN, 0}, OUT{SetKind::OUT, 0}, PRIVATE{SetKind::PRIVATE, 0};

    Colour grey(Real v) {
        return {v, v, v};
    }

    // A cell of `n` entries a side of measure nu (a piece and a face each), and `m` private unknowns of measure 1.
    Asset cell_of(int n, int m, Real nu) {
        Asset a;
        for (int i = 0; i < n; ++i) {
            EntryPiece piece;
            piece.face = i;
            a.entries.pieces.push_back(piece);
            a.entries.in_group.push_back({i, 1});
            a.entries.out_group.push_back({i, 1});
            a.entries.in_ref.push_back({i, 0});
            a.entries.out_ref.push_back({i, 0});
        }
        a.entries.in_measure.assign(static_cast<std::size_t>(n), nu);
        a.entries.out_measure = a.entries.in_measure;
        if (m > 0) {
            a.broad.sets.push_back({"patches", m, 1});
            a.private_measure.push_back(std::vector<Colour>(static_cast<std::size_t>(m), grey(1)));
        }
        return a;
    }

    struct Triplet {
        int row, col;
        Colour value;
    };

    SparseBlock table(const std::vector<Triplet>& t, int columns) {
        std::vector<int> rows, cols, own(static_cast<std::size_t>(columns));
        std::vector<Colour> vals;
        for (const Triplet& e : t) {
            rows.push_back(e.row);
            cols.push_back(e.col);
            vals.push_back(e.value);
        }
        for (int c = 0; c < columns; ++c) {
            own[static_cast<std::size_t>(c)] = c;
        }
        return make_sparse_block(rows, cols, vals, own, columns);
    }

    void add_block(Asset* a, SetId from, SetId to, const std::vector<Triplet>& t) {
        const int columns = from == IN ? a->entries.in_count() : a->broad.sets[0].count;
        Block b;
        b.from = from;
        b.to = to;
        b.payload = table(t, columns);
        a->broad.blocks.push_back(std::move(b));
    }

    // Cells, and what each asked entry sees.
    struct System {
        std::vector<Asset> cells;
        gaze::Region region;
        Sources sources;

        int add(Asset a) {
            const int c = static_cast<int>(cells.size());
            if (a.through.rows.empty()) {
                a.through = table({}, a.entries.in_count());
            }
            cells.push_back(std::move(a));
            region.cells.push_back(c);
            region.joined[c] = 0;
            sources.laid[c];
            return c;
        }
        // A cell of one entry whose surface reflects rho.
        int wall(Colour rho) {
            Asset a = cell_of(1, 0, 1);
            add_block(&a, IN, OUT, {{0, 0, rho}});
            return add(std::move(a));
        }
        // The entry `to` sees the whole of the entry `from`.
        Relation& sees(Port to, Port from, Real measure = 1) {
            Relation& r = region.relations[to];
            r.in = to;
            r.seen.push_back({from, measure});
            return r;
        }
        void emit(int c, SetId set, int k, Colour e) {
            CellSource& s = sources.laid[c];
            const auto fill = [&](std::vector<Colour>* v, int n) {
                v->resize(static_cast<std::size_t>(n));
                (*v)[static_cast<std::size_t>(k)] = e;
            };
            const Asset& a = cells[static_cast<std::size_t>(c)];
            if (set == IN) {
                fill(&s.in, a.entries.in_count());
            } else if (set == OUT) {
                fill(&s.out, a.entries.out_count());
            } else {
                s.sets.resize(a.broad.sets.size());
                fill(&s.sets[0], a.broad.sets[0].count);
            }
        }
        Light solve() {
            for (auto it = sources.laid.begin(); it != sources.laid.end();) {
                const CellSource& s = it->second;
                it = s.in.empty() && s.out.empty() && s.sets.empty() && s.met.empty() && s.incident.empty() ? sources.laid.erase(it)
                                                                                    : std::next(it);
            }
            return drive([&](int c) -> const Asset& { return cells[static_cast<std::size_t>(c)]; }, region, sources,
                         MAX_WAVES);
        }
    };

    int failures = 0;

    void hold(const char* what, Real got, Real expected, Real allowed) {
        const Real error = std::abs(got - expected);
        const bool good = error <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-58s %.12f  expected %.12f  error %.1e  allowed %.1e%s\n", what, double(got), double(expected),
                    double(error), double(allowed), good ? "" : "  FAILED");
    }

    void count(const char* what, long got, long expected) {
        failures += got == expected ? 0 : 1;
        std::printf("%-58s %ld  expected %ld%s\n", what, got, expected, got == expected ? "" : "  FAILED");
    }

    // What a value may be off by: the run's own bound of the share left out, and rounding.
    Real left_out(const Light& light, Real value) {
        return light.rest * value + numerics().check_two_level;
    }

    // A emits 1 and reflects .5, B reflects .4: 1.25 leaves A, its own emission in it, and .5 leaves B.
    void two_cells() {
        System s;
        const int a = s.wall({0.5, 0.25, 0}), b = s.wall({0.4, 0.4, 0.4});
        s.sees({a, 0}, {b, 0});
        s.sees({b, 0}, {a, 0});
        s.emit(b, IN, 0, grey(1));
        const Light light = s.solve();
        const Colour ya = light.cells.at(a).out[0], yb = light.cells.at(b).out[0];
        hold("two cells: A emits 1, reflects .5, B .4: A", 1 + ya.x, 1.25, left_out(light, ya.x));
        hold("two cells: B", yb.x, 0.5, left_out(light, yb.x));
        hold("two cells, A reflects .25: A", 1 + ya.y, 1 / Real(0.9), left_out(light, ya.y));
        hold("two cells, A reflects 0: B", yb.z, 0.4, left_out(light, yb.z));
        hold("two cells: the ratio that ended the waves", light.by_wave.back().ratio, 0.2, numerics().check_two_level);
        std::printf("  waves %d, multiply-adds %ld\n", light.waves, light.multiply_adds);
    }

    void chain() {
        constexpr int N = 12;
        System s;
        for (int k = 0; k < N; ++k) {
            s.wall(grey(0.5));
        }
        for (int k = 1; k < N; ++k) {
            s.sees({k, 0}, {k - 1, 0});
        }
        s.emit(0, OUT, 0, grey(1));
        const Light light = s.solve();
        hold("a chain of 12 that reflect .5: the last", light.cells.at(N - 1).out[0].x, std::pow(Real(0.5), N - 1), 0);
        count("a chain of 12: waves until nothing changes", light.waves, N);
        bool one_each = true;
        for (int w = 0; w < N; ++w) {
            // The cell the front is in, and the one it has just left.
            one_each = one_each && light.by_wave[static_cast<std::size_t>(w)].cells <= 2;
        }
        count("a chain of 12: at most two cells work in a wave", one_each, 1);
    }

    void private_loop() {
        System s;
        Asset a = cell_of(1, 1, 1);
        add_block(&a, IN, PRIVATE, {{0, 0, grey(0.3)}});
        add_block(&a, PRIVATE, PRIVATE, {{0, 0, grey(0.5)}});
        add_block(&a, PRIVATE, OUT, {{0, 0, grey(0.6)}});
        const int c = s.add(std::move(a)), b = s.wall(grey(0.4));
        s.sees({c, 0}, {b, 0});
        s.sees({b, 0}, {c, 0});
        s.emit(c, PRIVATE, 0, grey(1));
        const Light light = s.solve();
        const Real p = 1 / (1 - Real(0.5) - Real(0.3) * Real(0.4) * Real(0.6));
        hold("a loop through a private unknown: p", light.cells.at(c).sets[0][0].x, p, left_out(light, p));
        hold("a loop through a private unknown: the other cell", light.cells.at(b).out[0].x, Real(0.24) * p,
             left_out(light, Real(0.24) * p));
    }

    // A lamp L, a mirror M of .9, a wall W of .5 that sees the lamp in the mirror only.
    void behind_a_mirror() {
        System field;
        const int lamp = field.wall(grey(0));
        Asset m = cell_of(1, 0, 1);
        m.through = table({{0, 0, grey(0.9)}}, 1);
        const int mirror = field.add(std::move(m)), wall = field.wall(grey(0.5));
        field.sees({mirror, 0}, {lamp, 0});
        field.sees({wall, 0}, {mirror, 0}).by = Through::FIELD;
        field.emit(lamp, OUT, 0, grey(1));
        const Light by_field = field.solve();
        hold("a lamp in a mirror of .9, in the field: the wall of .5", by_field.cells.at(wall).out[0].x, 0.45, 0);

        // By lines: the wall W reads in the mirror the arrivals of a wall B of .8 that sees the lamp, and
        // the narrow light that met B; B's own response to that narrow light is laid after it.
        System lines;
        Asset second = cell_of(1, 1, 1);
        add_block(&second, IN, OUT, {{0, 0, grey(0.8)}});
        const int l = lines.wall(grey(0)), b = lines.add(std::move(second)), w = lines.wall(grey(0.5));
        lines.sees({b, 0}, {l, 0}, 0.25);
        Relation& r = lines.sees({w, 0}, {b, 0}, 0);
        r.by = Through::LINES;
        r.ends.push_back({b, {{{IN, 0}, grey(Real(0.9) * Real(0.8))}}, {}});
        lines.emit(l, OUT, 0, grey(1));
        lines.sources.laid[b].met = {grey(2)};
        lines.emit(b, OUT, 0, grey(Real(0.8) * 2));
        const Light by_lines = lines.solve();
        const Real arrives = Real(0.9) * Real(0.8) * (Real(0.25) + 2);
        hold("a wall seen in the mirror by a line: what arrives", by_lines.cells.at(w).in[0].x, arrives,
             numerics().check_two_level);
        // The same light read by private unknown, of an end that names it: `met` is then not read.
        lines.sources.laid[b].incident = {{grey(2)}};
        r.ends[0].laid = {{{PRIVATE, 0}, grey(Real(0.9) * Real(0.8))}};
        hold("the same read by private unknown, once", lines.solve().cells.at(w).in[0].x, arrives,
             numerics().check_two_level);
        hold("the wall itself: lit once by each", by_lines.cells.at(b).out[0].x, Real(0.8) * (Real(0.25) + 2),
             numerics().check_two_level);
    }

    void dark_pair() {
        System s;
        const int a = s.wall(grey(0.5)), b = s.wall(grey(0.4)), c = s.wall(grey(0.5)), d = s.wall(grey(0.5));
        s.sees({a, 0}, {b, 0});
        s.sees({b, 0}, {a, 0});
        s.sees({c, 0}, {d, 0});
        s.sees({d, 0}, {c, 0});
        s.emit(a, OUT, 0, grey(1));
        const Light light = s.solve();
        count("two pairs, one with a lamp: cells light reached", static_cast<long>(light.cells.size()), 2);
        count("the dark pair was never touched", light.cells.count(c) + light.cells.count(d), 0);
        count("unknowns touched (x and y of two cells)", light.unknowns_touched, 4);
        int most = 0;
        for (const WaveCount& w : light.by_wave) {
            most = std::max(most, w.cells);
        }
        count("the most cells that worked in a wave", most, 2);
    }

    // A random system of cells with private unknowns, looks, field-through and line ends.
    struct Random {
        std::uint64_t next = 0;
        Real operator()() { return keyed_uniform(17, 0, next++, 1); }
        int below(int n) { return static_cast<int>((*this)() * static_cast<Real>(n)); }
    };

    System random_system() {
        constexpr int CELLS = 24, ENTRIES = 6, PATCHES = 4;
        Random u;
        System s;
        for (int c = 0; c < CELLS; ++c) {
            Asset a = cell_of(ENTRIES, PATCHES, Real(0.5) + u());
            std::vector<Triplet> sx, m, e, k;
            for (int i = 0; i < ENTRIES; ++i) {
                sx.push_back({u.below(PATCHES), i, {Real(0.6) * u(), Real(0.6) * u(), 0}});
                k.push_back({u.below(ENTRIES), i, grey(Real(0.3) * u())});
            }
            for (int p = 0; p < PATCHES; ++p) {
                m.push_back({u.below(PATCHES), p, grey(Real(0.3) * u())});
                e.push_back({u.below(ENTRIES), p, grey(Real(0.3) * u())});
                e.push_back({u.below(ENTRIES), p, grey(Real(0.3) * u())});
            }
            add_block(&a, IN, PRIVATE, sx);
            add_block(&a, PRIVATE, PRIVATE, m);
            add_block(&a, PRIVATE, OUT, e);
            a.through = table(k, ENTRIES);
            s.add(std::move(a));
        }
        for (int c = 0; c < CELLS; ++c) {
            for (int i = 0; i < ENTRIES; ++i) {
                const Port in{c, i};
                for (int n = 0; n < 3; ++n) {
                    s.sees(in, {u.below(CELLS), u.below(ENTRIES)}, Real(0.2) * u());
                }
                Relation& r = s.region.relations[in];
                r.by = i % 2 ? Through::FIELD : Through::LINES;
                if (r.by == Through::LINES) {
                    r.ends.push_back({u.below(CELLS), {{{IN, u.below(ENTRIES)}, grey(Real(0.1) * u())},
                                                       {{PRIVATE, u.below(PATCHES)}, grey(Real(0.1) * u())}}, {}});
                }
            }
        }
        s.emit(3, PRIVATE, 1, {1, 2, 3});
        s.emit(7, IN, 2, {Real(0.5), 0, 1});
        s.emit(11, OUT, 4, {0, 1, 0});
        return s;
    }

    // The same system as one matrix u = A u + b over (x, y, z, p) of all cells, by elimination, a channel.
    std::vector<Real> eliminated(const System& s, int channel) {
        std::vector<int> first;
        int n = 0;
        for (const Asset& a : s.cells) {
            first.push_back(n);
            n += 3 * a.entries.in_count() + a.broad.sets[0].count;
        }
        const auto at = [&](int c, int kind, int k) {
            return first[static_cast<std::size_t>(c)] + kind * s.cells[static_cast<std::size_t>(c)].entries.in_count() +
                   k;
        };
        std::vector<std::vector<Real>> M(static_cast<std::size_t>(n), std::vector<Real>(static_cast<std::size_t>(n) + 1));
        const auto put = [&](int row, int col, Real v) {
            M[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)] -= v;
        };
        for (int k = 0; k < n; ++k) {
            M[static_cast<std::size_t>(k)][static_cast<std::size_t>(k)] = 1;
        }
        const auto kind_of = [](const SetId& set) { return set == IN ? 0 : set == OUT ? 1 : 3; };
        for (std::size_t c = 0; c < s.cells.size(); ++c) {
            const Asset& a = s.cells[c];
            const int cell = static_cast<int>(c);
            for (const Block& b : a.broad.blocks) {
                const SparseBlock t = triplets_of(b);
                for (std::size_t k = 0; k < t.vals.size(); ++k) {
                    put(at(cell, kind_of(b.to), t.rows[k]), at(cell, kind_of(b.from), t.cols[k]), t.vals[k][channel]);
                }
            }
            for (std::size_t k = 0; k < a.through.vals.size(); ++k) {
                put(at(cell, 2, a.through.rows[k]), at(cell, 0, a.through.cols[k]), a.through.vals[k][channel]);
            }
        }
        for (const auto& [in, r] : s.region.relations) {
            const int row = at(in.cell, 0, in.entry);
            for (const Seen& e : r.seen) {
                const Real nu = s.cells[static_cast<std::size_t>(e.out.cell)].entries.out_measure[0];
                put(row, at(e.out.cell, 1, e.out.entry), e.measure / nu);
                if (r.by == Through::FIELD) {
                    put(row, at(e.out.cell, 2, e.out.entry), e.measure / nu);
                }
            }
            for (const LineEnd& end : r.ends) {
                for (const auto& [unknown, w] : end.row) {
                    put(row, at(end.cell, kind_of(unknown.set), unknown.index), w[channel]);
                }
            }
        }
        for (const auto& [c, source] : s.sources.laid) {
            const auto lay = [&](const std::vector<Colour>& v, int kind) {
                for (std::size_t k = 0; k < v.size(); ++k) {
                    M[static_cast<std::size_t>(at(c, kind, static_cast<int>(k)))][static_cast<std::size_t>(n)] =
                        v[k][channel];
                }
            };
            lay(source.in, 0);
            lay(source.out, 1);
            if (!source.sets.empty()) {
                lay(source.sets[0], 3);
            }
        }
        for (std::size_t p = 0; p < M.size(); ++p) {
            std::size_t best = p;
            for (std::size_t r = p + 1; r < M.size(); ++r) {
                best = std::abs(M[r][p]) > std::abs(M[best][p]) ? r : best;
            }
            std::swap(M[p], M[best]);
            for (std::size_t r = 0; r < M.size(); ++r) {
                if (r != p && M[r][p] != 0) {
                    const Real f = M[r][p] / M[p][p];
                    for (std::size_t c = p; c < M[r].size(); ++c) {
                        M[r][c] -= f * M[p][c];
                    }
                }
            }
        }
        std::vector<Real> u;
        for (std::size_t p = 0; p < M.size(); ++p) {
            u.push_back(M[p].back() / M[p][p]);
        }
        return u;
    }

    std::vector<Colour> laid_out(const System& s, const Light& light) {
        std::vector<Colour> u;
        for (std::size_t c = 0; c < s.cells.size(); ++c) {
            const auto found = light.cells.find(static_cast<int>(c));
            if (found == light.cells.end()) {
                u.resize(u.size() + 3 * s.cells[c].entries.in_ref.size() +
                         static_cast<std::size_t>(s.cells[c].broad.sets[0].count));
                continue;
            }
            for (const auto* v :
                 {&found->second.in, &found->second.out, &found->second.through, &found->second.sets[0]}) {
                u.insert(u.end(), v->begin(), v->end());
            }
        }
        return u;
    }

    // The largest error of an unknown against elimination, relative to its light.
    Real largest_error(const System& s, const std::vector<Colour>& u) {
        Real worst = 0;
        for (int channel = 0; channel < 3; ++channel) {
            const std::vector<Real> exact = eliminated(s, channel);
            for (std::size_t k = 0; k < u.size(); ++k) {
                const Real error = std::abs(u[k][channel] - exact[k]);
                // Elimination leaves rounding where there is no light.
                worst = std::max(worst, u[k][channel] > 0 ? error / u[k][channel] : error);
            }
        }
        return worst;
    }

    void random_against_elimination() {
        System s = random_system();
        omp_set_num_threads(1);
        const Light one = s.solve();
        const std::vector<Colour> u = laid_out(s, one);
        const Real worst = largest_error(s, u);
        hold("24 random cells: the largest error of an unknown, relative", worst, 0,
             one.rest + numerics().check_two_level);
        std::printf("  waves %d, the last ratio %.4f, the bound %.2e\n", one.waves, double(one.by_wave.back().ratio),
                    double(one.rest));
        omp_set_num_threads(12);
        const Light many = s.solve();
        const std::vector<Colour> v = laid_out(s, many);
        long different = many.waves == one.waves && many.multiply_adds == one.multiply_adds ? 0 : 1;
        for (std::size_t k = 0; k < u.size(); ++k) {
            different += u[k].x == v[k].x && u[k].y == v[k].y && u[k].z == v[k].z ? 0 : 1;
        }
        count("1 and 12 threads: values that differ in any bit", different, 0);
    }

    // Two slabs of .98 that see little but each other, among cells that settle fast: when all others are done the waves
    // go on for the two alone, and what was left out of the others stays within the bound here too.
    void a_slow_corner() {
        System s = random_system();
        const int others = static_cast<int>(s.cells.size());
        Asset slab = cell_of(1, 1, 1);
        add_block(&slab, IN, OUT, {{0, 0, grey(0.98)}});
        const int a = s.add(slab), b = s.add(std::move(slab));
        constexpr Real APART = 0.01;
        for (const auto& [to, from, other] : {std::array{a, b, 2}, std::array{b, a, others - 1}}) {
            s.sees({to, 0}, {from, 0}, 1 - APART);
            s.sees({to, 0}, {other, 1}, APART * s.cells[static_cast<std::size_t>(other)].entries.out_measure[0]);
            s.region.relations[{other, 0}].seen.push_back({{to, 0}, APART});
        }
        const Light light = s.solve();
        hold("two slow slabs among fast cells: the largest error, relative", largest_error(s, laid_out(s, light)), 0,
             light.rest + numerics().check_two_level);
        long lit = 0;
        for (const WaveCount& wave : light.by_wave) {
            lit += wave.unknowns;
        }
        std::printf("  waves %d, in the mean %.1f of %ld unknowns got light in a wave\n", light.waves,
                    double(lit) / double(light.by_wave.size()), light.unknowns_touched);
    }

    void refuses_to_grow() {
        System s;
        const int a = s.wall(grey(1.1)), b = s.wall(grey(1));
        s.sees({a, 0}, {b, 0});
        s.sees({b, 0}, {a, 0});
        s.emit(a, OUT, 0, grey(1));
        bool stopped = false;
        try {
            s.solve();
        } catch (const std::runtime_error& e) {
            stopped = true;
            std::printf("  a loop of gain 1.1: \"%s\"\n", e.what());
        }
        count("a loop that grows is stopped and says so", stopped, 1);

        // One way round nine cells: no window of eight waves ever has light in every one it is compared at.
        constexpr int RING = 9;
        System ring;
        for (int k = 0; k < RING; ++k) {
            ring.wall(grey(0.5));
        }
        for (int k = 0; k < RING; ++k) {
            ring.sees({(k + 1) % RING, 0}, {k, 0});
        }
        ring.emit(0, OUT, 0, grey(1));
        try {
            ring.solve();
            std::printf("  a one-way ring of nine cells: ended\n");
        } catch (const std::runtime_error& e) {
            std::printf("  a one-way ring of nine cells: \"%s\"\n", e.what());
        }
    }

    // Two facing slabs of .9: a piece lit by 1000 beside one that gets a 1e-5th of the other slab's lit piece only.
    void shadow_beside_a_lamp() {
        System s;
        constexpr Real SHARE = 1e-5, RHO = 0.9, BRIGHT = 1000;
        Asset slab = cell_of(2, 0, 1);
        add_block(&slab, IN, OUT, {{0, 0, grey(RHO)}, {1, 1, grey(RHO)}});
        const int a = s.add(slab), b = s.add(std::move(slab));
        for (const auto& [to, from] : {std::pair{a, b}, std::pair{b, a}}) {
            s.sees({to, 1}, {from, 1}, 1 - SHARE);
            s.sees({to, 1}, {from, 0}, SHARE);
            s.sources.laid[to].in = {grey(BRIGHT), grey(0)};
        }
        const Light light = s.solve();
        const Real exact = SHARE * RHO * BRIGHT / (1 - (1 - SHARE) * RHO);
        hold("the shadow beside a lamp of 1000", light.cells.at(a).in[1].x, exact, left_out(light, exact));
        std::printf("  waves %d\n", light.waves);
    }
}  // namespace

int main() {
    two_cells();
    chain();
    private_loop();
    behind_a_mirror();
    dark_pair();
    random_against_elimination();
    a_slow_corner();
    refuses_to_grow();
    shadow_beside_a_lamp();
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
