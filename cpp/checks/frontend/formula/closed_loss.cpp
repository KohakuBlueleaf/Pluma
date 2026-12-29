// The loss of the balance closed by more lines for the elements that lose (docs/implementation/unified_cell.md 5.5 H,
// frontend/formula/operator/formula_closed): the tables of every cell of a scene with round bodies, made with one line a side,
// with the loss closed, and with nine times the places and nine times the directions as their truth. Held of the closed
// tables, whose elements have different numbers of lines: they are reciprocal pair by pair in the elements' measures;
// what an element sends, its sink and its loss add up to one; no element receives more than one of a uniform light; the
// cells that asked lose a fifth of what they lost at the most, together (one that lost as little as is let pass may stay there); and what the cells let through is nearer to the truth than with the
// loss open. A cell that does not ask has the tables it had, to the bit.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <memory>
#include <vector>

#include "../../../src/frontend/formula/operator/formula_closed.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/named_scenes.hpp"

namespace {
    using namespace bolt;

    constexpr int FINE = 3;
    // Units of the last place for each term of a sum.
    constexpr Real ULPS = 8;
    // The part of the cells' loss that may be left, and of its error in what it lets through.
    constexpr Real LEFT = Real(0.2), NEARER = Real(0.5);

    int failures = 0;

    void hold(const char* what, Real value, Real allowed) {
        const bool good = value <= allowed;
        failures += good ? 0 : 1;
        std::printf("  %-66s %.3e (allowed %.1e)%s\n", what, double(value), double(allowed), good ? "" : "  FAILED");
    }

    // One cell's elements and what its tables say of them.
    struct Cell {
        const detail::PatchSet* set;
        const CellEntries* entries;
        int K;
        int reverse_out(int i) const {
            const EntryRef r = entries->in_ref[static_cast<std::size_t>(i)];
            return entries->out_group[static_cast<std::size_t>(r.piece)].first + reversed_square(r.square, K);
        }
        int reverse_in(int o) const {
            const EntryRef r = entries->out_ref[static_cast<std::size_t>(o)];
            return entries->in_group[static_cast<std::size_t>(r.piece)].first + reversed_square(r.square, K);
        }
    };

    struct Worst {
        Real pair = 0, sum = 0, received = 0;
        long pairs = 0;
    };

    // The largest deviation of a pair from its reverse over the larger, of a sum from one over its rounding, and the
    // most that an element receives of a uniform light, above one, over its rounding.
    void tables(const Cell& c, const detail::Tau& tau, Worst* worst) {
        const int nin = c.entries->in_count(), nl = c.set->leaving_count();
        std::map<std::pair<int, int>, Real> sent;  // by element from and to
        std::vector<Real> received(static_cast<std::size_t>(nin + nl), 0), terms(received);
        const auto column = [&](int e) -> const detail::Column& {
            return e < nin ? tau.in_columns[static_cast<std::size_t>(e)] : tau.leave_columns[static_cast<std::size_t>(e - nin)];
        };
        for (int e = 0; e < nin + nl; ++e) {
            const detail::Column& from = column(e);
            if (!(from.nu > 0)) {
                continue;
            }
            Real sum = from.sink + from.loss;
            const auto send = [&](int to, Real share) {
                sum += share;
                sent[{e, to}] += share * from.nu;
                received[static_cast<std::size_t>(to)] += share * from.nu;
                terms[static_cast<std::size_t>(to)] += 1;
            };
            for (std::size_t k = 0; k < from.arrive.size(); ++k) {
                send(nin + c.set->leaving_of(from.arrive[k]), from.arrive_tau[k]);
            }
            for (std::size_t k = 0; k < from.out.size(); ++k) {
                send(c.reverse_in(from.out[k]), from.out_tau[k]);
            }
            const Real rounding = ULPS * static_cast<Real>(from.arrive.size() + from.out.size() + 4) *
                                  std::numeric_limits<Real>::epsilon();
            worst->sum = std::max(worst->sum, std::abs(sum - 1) / rounding);
        }
        for (const auto& [pair, flux] : sent) {
            const auto back = sent.find({pair.second, pair.first});
            const Real other = back == sent.end() ? Real(0) : back->second;
            const Real larger = std::max(flux, other);
            worst->pair = std::max(worst->pair, larger > 0 ? std::abs(flux - other) / larger : Real(0));
            ++worst->pairs;
        }
        for (int e = 0; e < nin + nl; ++e) {
            const Real nu = column(e).nu;
            if (nu > 0) {
                const Real rounding = ULPS * (terms[static_cast<std::size_t>(e)] + 4) * std::numeric_limits<Real>::epsilon();
                worst->received = std::max(worst->received, (received[static_cast<std::size_t>(e)] / nu - 1) / rounding);
            }
        }
    }

    // The share of the entries' measure that goes through the cell untouched.
    Real passes(const detail::Tau& tau) {
        Real sum = 0, all = 0;
        for (const detail::Column& c : tau.in_columns) {
            all += c.nu;
            for (const Real share : c.out_tau) {
                sum += share * c.nu;
            }
        }
        return all > 0 ? sum / all : Real(0);
    }

    bool same(const detail::Tau& a, const detail::Tau& b) {
        const auto equal = [](const std::vector<detail::Column>& x, const std::vector<detail::Column>& y) {
            return std::equal(x.begin(), x.end(), y.begin(), y.end(), [](const detail::Column& p, const detail::Column& q) {
                return p.arrive == q.arrive && p.out == q.out && p.arrive_tau == q.arrive_tau && p.out_tau == q.out_tau &&
                       p.sink == q.sink && p.loss == q.loss;
            });
        };
        return equal(a.in_columns, b.in_columns) && equal(a.leave_columns, b.leave_columns);
    }
}  // namespace

int main() {
    auto scene = std::make_shared<const Scene>(load_scene("blog_spheres", 96, 54));
    KindChoice choice;
    choice.formula = false;  // the line-built cells, which the tables are made over
    UnifiedScene u = unified_scene(scene, 8, 4, {}, choice);
    const AssembledScene assembled = assemble(u.cells, 8, 8, 1);
    const Ownership own = own_scene(*scene);
    Worst worst;
    int cells = 0, asked = 0;
    Real lost = 0, left = 0, open_error = 0, closed_error = 0;
    bool untouched = true;
    for (std::size_t c = 0; c < scene->regions.size(); ++c) {
        const UnifiedCell& cu = u.cells[c];
        std::vector<Piece> pieces;
        for (Piece pc : own.cells[c]) {
            for (Vec3& p : pc.p) {
                p = p - cu.placement.origin;
            }
            const Material& m = scene->materials[static_cast<std::size_t>(pc.material)];
            pc.two_sided = pc.two_sided || (m.gltf && m.transmission > 0.0) || m.opacity.partial();
            pieces.push_back(pc);
        }
        if (pieces.empty()) {
            continue;
        }
        const CellEntries& entries = assembled.cell_entries[c];
        const detail::PatchSet set(*scene, pieces, cu.placement.origin, cu.geometry, entries, nullptr, false);
        const auto made = [&](int side, int rounds) {
            FormulaCounts counts;
            counts.l_p = counts.l_d = side;
            counts.loss_rounds = rounds;
            return detail::closed_tau(cu, *scene, set, pieces, entries, counts, nullptr, nullptr);
        };
        const detail::ClosedTau open = made(1, 0), closed = made(1, FormulaCounts{}.loss_rounds);
        ++cells;
        tables({&set, &entries, cu.geometry.K}, closed.tau, &worst);
        if (closed.rounds == 0) {
            untouched = untouched && same(open.tau, closed.tau);
            continue;
        }
        ++asked;
        const Real first = detail::balance_loss(open.tau), last = detail::balance_loss(closed.tau);
        const Real through = passes(made(FINE, 0).tau);
        std::printf("  cell %zu: %ld of %ld elements asked; loss %.3e, then %.3e; lets through %.5f, then %.5f, in truth %.5f\n", c,
                    closed.asked, closed.elements, double(first), double(last), double(passes(open.tau)),
                    double(passes(closed.tau)), double(through));
        lost += open.tau.quad_loss;
        left += closed.tau.quad_loss;
        open_error += std::abs(passes(open.tau) - through);
        closed_error += std::abs(passes(closed.tau) - through);
    }
    std::printf("%d cells, %d with elements that asked, %ld pairs\n", cells, asked, worst.pairs);
    hold("a pair and its reverse, over the larger", worst.pair, ULPS * 4 * std::numeric_limits<Real>::epsilon());
    hold("what an element sends, sinks and loses, from one, over its rounding", worst.sum, 1);
    hold("what an element receives of a uniform light above one, the same", worst.received, 1);
    hold("the loss that is left in the cells that asked, over the first", left / lost, LEFT);
    hold("the error of what the cells let through, over the one before", closed_error / open_error, NEARER);
    hold("cells that did not ask and changed (0: none)", untouched ? 0 : 1, 0);
    hold("no cell asked (0: some did)", asked > 0 ? 0 : 1, 0);
    std::printf(failures == 0 ? "PASS\n" : "%d FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}
