// The balance of a part of a cell's tables (frontend/formula/tables/balance/part_balance) against closed forms. Tables
// with a known scaling: a balanced table J with its rows as the measures, every edge divided by a factor of each of its
// ends; the balance has to come back to J, which is the only one
// (one element with a sink loses nothing under any factor, and stays as it was given). Tables that have no scaling: two sides of different
// measure, and elements that are met only by one that has too little for them; the balance has to end by its own rule and
// lose what must be lost and hardly more. Of every table the hand-out is made here again: it is symmetric, no element gives
// more than its measure, and what is refused is what the balance says. Shared passes give the same bits.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "../../../src/frontend/formula/tables/balance/part_balance.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/frontend/formula/formula_constants.hpp"

namespace {

    using namespace bolt;
    using detail::tables::PartBalance;
    using detail::tables::PartTable;

    constexpr Real EPS = std::numeric_limits<Real>::epsilon(), NEG = -std::numeric_limits<Real>::infinity();

    int failures = 0;
    void hold(const std::string& what, Real value, Real most) {
        const bool good = value <= most;
        failures += good ? 0 : 1;
        std::printf("    %-66s %.3e (at most %.3e) %s\n", what.c_str(), double(value), double(most), good ? "" : "FAILED");
    }

    // A symmetric table by element: its edges by their other end, and its sink.
    struct Table {
        std::vector<std::map<int, Real>> edges;
        std::vector<Real> sink;
        explicit Table(int n) : edges(static_cast<std::size_t>(n)), sink(static_cast<std::size_t>(n), Real(0)) {}
        std::size_t size() const { return sink.size(); }
        void edge(int a, int b, Real w) {
            edges[static_cast<std::size_t>(a)][b] = w;
            edges[static_cast<std::size_t>(b)][a] = w;
        }
        std::vector<Real> rows() const {
            std::vector<Real> out = sink;
            for (std::size_t a = 0; a < size(); ++a) {
                for (const auto& [b, w] : edges[a]) {
                    out[a] += w;
                }
            }
            return out;
        }
    };

    // A number of (0, 1) that depends on the two alone.
    Real drawn(int a, int b) {
        return keyed_uniform(7, 0, static_cast<std::uint64_t>(std::min(a, b)), static_cast<std::uint64_t>(std::max(a, b)));
    }

    // The table with every edge over the factors of its ends, and the measures.
    PartTable given(const Table& t, const std::vector<Real>& measure, const std::vector<Real>& factor) {
        PartTable out;
        for (std::size_t a = 0; a < t.size(); ++a) {
            for (const auto& [b, w] : t.edges[a]) {
                out.to.push_back(b);
                out.log_edge.push_back(std::log(w) - (std::log(factor[a]) + std::log(factor[static_cast<std::size_t>(b)])));
            }
            out.start.push_back(static_cast<int>(out.to.size()));
            out.log_sink.push_back(t.sink[a] > 0 ? std::log(t.sink[a]) - std::log(factor[a]) : NEG);
            out.log_measure.push_back(std::log(measure[a]));
        }
        return out;
    }

    std::vector<Real> factors(std::size_t n) {
        std::vector<Real> out;
        for (std::size_t a = 0; a < n; ++a) {
            out.push_back(std::exp(3 * drawn(static_cast<int>(a), -1) - Real(1.5)));
        }
        return out;
    }

    // The candidate that stands: its edges and its sinks.
    struct Standing {
        std::vector<Real> edges, sinks;
        Standing(const PartTable& table, const PartBalance& balance)
            : edges(balance.kept_given() ? table.log_edge : balance.kept_edges()),
              sinks(balance.kept_given() ? table.log_sink : balance.kept_sinks()) {}
        bool operator==(const Standing&) const = default;
    };

    // What the hand-out makes of the candidate that stands.
    void hold_hand_out(const Table& t, const std::vector<Real>& measure, const PartBalance& balance, const Standing& stands) {
        const std::size_t n = t.size();
        std::vector<std::map<int, Real>> kept(n);
        std::vector<Real> row(n);
        std::size_t edge = 0, most_terms = 0;
        for (std::size_t a = 0; a < n; ++a) {
            row[a] = std::exp(stands.sinks[a]);
            for (const auto& [b, w] : t.edges[a]) {
                row[a] += kept[a][b] = std::exp(stands.edges[edge++]);
            }
            most_terms = std::max(most_terms, t.edges[a].size() + 1);
        }
        const Real rounding = 4 * static_cast<Real>(most_terms) * EPS;
        Real over = 0, apart = 0, refused = 0, all = 0;
        for (std::size_t a = 0; a < n; ++a) {
            Real sent = measure[a] * std::exp(stands.sinks[a]) / row[a], held = sent;
            for (const auto& [b, w] : kept[a]) {
                const auto to = static_cast<std::size_t>(b);
                const Real there = measure[a] * w / row[a], back = measure[to] * kept[to][static_cast<int>(a)] / row[to];
                held += std::min(there, back);
                sent += there;
                apart = std::max(apart, std::abs(w - kept[to][static_cast<int>(a)]) / w);
            }
            over = std::max(over, held / measure[a] - 1);
            refused += sent - held;
            all += measure[a];
        }
        hold("an element hands out more than its measure, by", over, rounding);
        hold("an edge and its other end are apart, over it", apart, rounding);
        hold("the loss it says and the loss there is, apart over the measure", std::abs(refused - balance.loss()) / all, rounding);
    }

    // `t` balanced, its rows the measures: found again from what the factors make of it.
    void known(const char* name, const Table& t, bool two_sided) {
        const std::vector<Real> measure = t.rows();
        const PartTable table = given(t, measure, factors(t.size()));
        PartBalance balance(table, false), shared(table, true);
        // (To the rounding: until a round brings nothing.)
        balance.balance(0);
        shared.balance(0);
        const Standing stands(table, balance);
        std::printf("  %s: %zu elements, %zu edges, %d rounds\n", name, t.size(), table.to.size(), balance.rounds());
        // (Of the kept candidate what an element gives by its own row: a table that loses nothing is not scaled.)
        Real off = 0, all = 0;
        std::size_t edge = 0;
        for (std::size_t a = 0; a < t.size(); ++a) {
            std::vector<Real> has(1, std::exp(stands.sinks[a])), wanted(1, t.sink[a]);
            for (const auto& [b, w] : t.edges[a]) {
                has.push_back(std::exp(stands.edges[edge++]));
                wanted.push_back(w);
            }
            const Real row = std::accumulate(has.begin(), has.end(), Real(0));
            for (std::size_t k = 0; k < has.size(); ++k) {
                off += std::abs(measure[a] * has[k] / row - wanted[k]);
            }
            all += measure[a];
        }
        const Real root = std::sqrt(static_cast<Real>(t.size()));
        hold("the loss, over the measure", balance.loss() / all, 16 * EPS);
        hold("its distance from the table known, over the measure", off / all, 64 * root * EPS);
        hold("it is taken for two-sided wrongly (0: no)", balance.two_sided() == two_sided ? 0 : 1, 0);
        hold("shared passes give other bits (0: no)",
             stands == Standing(table, shared) ? 0 : 1, 0);
        hold_hand_out(t, measure, balance, stands);
    }

    // One element with a sink: whatever its factor is, nothing is refused, and the candidate of least loss is the table
    // as it was given.
    void lossless(const char* name, const Table& t) {
        const std::vector<Real> measure = t.rows();
        const PartTable table = given(t, measure, factors(t.size()));
        PartBalance balance(table, false);
        balance.balance(0);
        const Standing stands(table, balance);
        std::printf("  %s: %zu elements, %d rounds\n", name, t.size(), balance.rounds());
        hold("the loss, over the measure", balance.loss() / measure[0], 0);
        hold("the table as it was given is left (0: no)", balance.kept_given() ? 0 : 1, 0);
        hold_hand_out(t, measure, balance, stands);
    }

    // No scaling of `t` has the measures; `least`: what any hand-out loses.
    void none(const char* name, const Table& t, const std::vector<Real>& measure, Real least, bool two_sided) {
        const Real share = formula_constants::ROUND_GAIN;
        const PartTable table = given(t, measure, factors(t.size()));
        PartBalance balance(table, false);
        balance.balance(share);
        const Standing stands(table, balance);
        Real all = 0;
        for (const Real e : measure) {
            all += e;
        }
        std::printf("  %s: %zu elements, %d rounds, loss %.6f of %.6f\n", name, t.size(), balance.rounds(),
                    double(balance.loss()), double(all));
        hold("less is lost than must be, by", (least - balance.loss()) / all, 16 * EPS);
        hold("more is lost than must be, by", (balance.loss() - least) / all, 10 * share);
        hold("it is taken for two-sided wrongly (0: no)", balance.two_sided() == two_sided ? 0 : 1, 0);
        hold_hand_out(t, measure, balance, stands);
    }

}  // namespace

int main() {
    std::printf("tables with a known scaling\n");
    Table alone(1);
    alone.edge(0, 0, 4);
    known("one element that sees itself", alone, false);
    alone.sink[0] = 3;
    lossless("the same with a sink", alone);
    Table two(2);
    two.edge(0, 1, 2);
    // (It loses nothing as it is given, so its sides are not looked for.)
    known("two elements", two, false);
    two.sink[1] = 1;
    known("two elements, one with a sink", two, false);
    // A chain is what turns are slow in: light passes it from element to element.
    Table chain(64);
    for (int a = 0; a + 1 < 64; ++a) {
        chain.edge(a, a + 1, Real(0.5) + drawn(a, a + 1));
    }
    known("a chain", chain, true);
    chain.sink[0] = Real(0.25);
    known("a chain with a sink at its end", chain, false);
    Table net(300);
    for (int a = 0; a < 300; ++a) {
        net.edge(a, (a + 1) % 300, Real(0.01) + drawn(a, a + 1));
        for (int b = a; b < 300; ++b) {
            if (drawn(b, a + 1000) < Real(0.05)) {
                net.edge(a, b, drawn(a, b + 2000) + Real(0.01));
            }
        }
        net.sink[static_cast<std::size_t>(a)] = a % 7 == 0 ? drawn(a, 5000) : Real(0);
    }
    known("a net with sinks", net, false);

    std::printf("tables without one\n");
    Table unequal(2);
    unequal.edge(0, 1, 1);
    none("two elements of measures 1 and 2", unequal, {1, 2}, 1, true);
    // Elements 0 and 1 are met by 3 alone, which has no more than one of them; 2 has all of 3's and 4's.
    Table few(5);
    few.edge(0, 3, 1);
    few.edge(1, 3, 1);
    few.edge(2, 3, 1);
    few.edge(2, 4, 1);
    none("two sides of one measure, two elements met too seldom", few, {1, 1, 1, 1, 2}, 2, true);
    // The same with an edge inside a side and a sink that is too far away to help.
    few.edge(2, 2, Real(0.5));
    none("the same, not two-sided", few, {1, 1, 1, 1, 2}, 2, false);
    std::printf(failures == 0 ? "PASS\n" : "%d FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}
