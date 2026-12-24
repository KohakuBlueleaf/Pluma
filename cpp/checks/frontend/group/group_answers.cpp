// The kind of cell `group` (docs/cells.md, "The group"): what goes straight through and what is scattered against the
// closed forms for one convex body (of even light that enters a convex box the share S_body / S_box meets it), the same
// lines counted into what comes out and what stays, the table's reciprocity, white bodies that keep nothing, and the
// answer to a line against the table.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/frontend/handmade/box.hpp"
#include "bolt/frontend/handmade/lambert_box.hpp"

namespace {
    using namespace bolt;

    constexpr int N = 2, K = 4;
    constexpr Real STANDARD_ERRORS = 4;
    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-74s %.8f  expected %.8f  allowed %.1e%s\n", what.c_str(), double(got), double(expected),
                    double(allowed), good ? "" : "  FAILED");
    }

    UnifiedCell body(Vec3 lo, Vec3 hi, Real albedo) {
        LambertFaces f;
        f.lit.fill(true);
        f.reflect = {albedo, albedo, albedo};
        HandmadeCell h = lambert_box(Real(0.5) * (hi - lo), 2, 2, f);
        h.cell.placement.origin = Real(0.5) * (lo + hi);
        return std::move(h.cell);
    }
    Real surface(Vec3 d) { return 2 * (d.x * d.y + d.y * d.z + d.z * d.x); }

    class Rows : public Receiver {
    public:
        void add(const Unknown& u, Colour w) override { items.push_back({u.index, w.x}); }
        std::vector<std::pair<int, Real>> items;
        Real sum() const {
            Real s = 0;
            for (const auto& [k, w] : items) {
                s += w;
            }
            return s;
        }
    };

    std::vector<std::vector<Real>> dense(const Block& b, int rows, int cols) {
        std::vector<std::vector<Real>> m(static_cast<std::size_t>(rows), std::vector<Real>(static_cast<std::size_t>(cols)));
        const SparseBlock t = triplets_of(b);
        for (std::size_t k = 0; k < t.vals.size(); ++k) {
            m[static_cast<std::size_t>(t.rows[k])][static_cast<std::size_t>(t.cols[k])] += t.vals[k].x;
        }
        return m;
    }

    void group_of(const std::string& name, std::vector<UnifiedCell> members, Vec3 hi, Real straight, Real scattered,
                  bool white) {
        const GroupCounts counts{N, K, 8, 8, 32, 4096, 5};
        GroupMade made;
        const UnifiedCell cell = group_cell(std::move(members), {0, 0, 0}, hi, counts, &made);
        const Real noise = STANDARD_ERRORS * std::sqrt(Real(0.25) / static_cast<Real>(made.lines));
        std::printf("%s: %ld lines\n", name.c_str(), made.lines);
        hold("  straight, scattered, absorbed and cut together",
             made.straight + made.scattered + made.absorbed + made.cut, 1, numerics().check_two_level);
        if (straight >= 0) {
            hold("  straight through, by the closed form", made.straight, straight, noise);
            hold("  scattered, by the closed form", made.scattered, scattered, noise);
        }
        if (white) {
            hold("  white bodies keep nothing", made.absorbed + made.cut, 0, numerics().check_two_level);
        }
        const CellEntries e = box_entries(cell.geometry);
        const FieldPart part = cell.callbacks.express(e);
        const int size = e.in_count(), held = part.sets[0].count;
        const auto through = dense(part.blocks[0], size, size), in = dense(part.blocks[1], held, size),
                   leave = dense(part.blocks[2], size, held);
        // (On the group's own entries each private unknown leaves by one out-entry.)
        std::vector<int> out_of(static_cast<std::size_t>(held), -1), from(static_cast<std::size_t>(size), -1);
        for (int o = 0; o < size; ++o) {
            for (int k = 0; k < held; ++k) {
                if (leave[static_cast<std::size_t>(o)][static_cast<std::size_t>(k)] > 0) {
                    out_of[static_cast<std::size_t>(k)] = o;
                    from[static_cast<std::size_t>(o)] = k;
                }
            }
        }
        const auto reversed = [&](int i) { return i - i % (K * K) + reversed_square(i % (K * K), K); };
        Real apart = 0, largest = 0, flux_in = 0, flux_out = 0;
        for (int i = 0; i < size; ++i) {
            const auto a = static_cast<std::size_t>(i);
            flux_in += e.in_measure[a];
            for (int o = 0; o < size; ++o) {
                const auto b = static_cast<std::size_t>(o);
                const Real there = in[static_cast<std::size_t>(from[b])][a] * e.in_measure[a];
                const int back_in = reversed(o), back_out = reversed(i);
                const Real back = in[static_cast<std::size_t>(from[static_cast<std::size_t>(back_out)])]
                                    [static_cast<std::size_t>(back_in)] * e.in_measure[static_cast<std::size_t>(back_in)];
                apart = std::max(apart, std::abs(there - back));
                largest = std::max(largest, there);
                flux_out += there + through[b][a] * e.in_measure[a];
            }
        }
        hold("  the scattered table against its reverse, over its largest", largest > 0 ? apart / largest : Real(0), 0,
             numerics().check_two_level);
        hold("  even light through the operator", flux_out / flux_in, made.straight + made.scattered,
             numerics().check_two_level);
        // Lines of light, evenly over the box: the mean of what each leaves.
        Real passed = 0, landed = 0, drawn = 0;
        const int lines = 200000;
        for (int l = 0; l < lines; ++l) {
            const auto u = [l](std::uint64_t p) { return keyed_uniform(3, 0, static_cast<std::uint64_t>(l), p); };
            Real at = u(1) * surface(hi);
            Line line;
            line.face = 0;
            while (line.face < 5 && at >= cell.geometry.faces[static_cast<std::size_t>(line.face)].scale()) {
                at -= cell.geometry.faces[static_cast<std::size_t>(line.face)].scale();
                ++line.face;
            }
            line.st = {u(2), u(3)};
            line.direction = face_square_direction(cell.geometry.faces[static_cast<std::size_t>(line.face)].frame(),
                                                   {u(4), u(5)}, false);
            line.key = static_cast<std::uint64_t>(l);
            Rows row, none;
            passed += cell.rays.answer(line, row).weight.x;
            landed += row.sum();
            line.rows = false;
            const Answer a = cell.rays.answer(line, none);
            drawn += a.kind == Answer::Kind::PASS ? a.weight.x : cell.rays.line(a.handle, 0, {u(6), u(7)}).weight.x;
        }
        const Real few = STANDARD_ERRORS * std::sqrt(Real(0.25) / lines);
        hold("  lines with rows: straight", passed / lines, made.straight, few);
        hold("  lines with rows: scattered", landed / lines, made.scattered, few);
        hold("  lines without rows, both", drawn / lines, made.straight + made.scattered, few);
    }

}  // namespace

int main() {
    const Vec3 box{1, 0.8, 1.2}, lo{0.3, 0.2, 0.4}, hi{0.7, 0.6, 0.7};
    const Real meets = surface(hi - lo) / surface(box);
    group_of("one black body", {body(lo, hi, 0)}, box, 1 - meets, 0, false);
    group_of("one body that reflects half", {body(lo, hi, 0.5)}, box, 1 - meets, meets / 2, false);
    std::vector<UnifiedCell> many;
    for (int k = 0; k < 27; ++k) {
        const Vec3 at{Real(0.05) + Real(0.32) * (k % 3), Real(0.05) + Real(0.25) * (k / 3 % 3), Real(0.1) + Real(0.38) * (k / 9)};
        many.push_back(body(at, at + Vec3{0.2, 0.15, 0.22}, 1));
    }
    group_of("27 white bodies", std::move(many), box, -1, 0, true);
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
