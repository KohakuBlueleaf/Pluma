// The pieces of a face that a slit parts (docs/implementation/interface.md 3, common pieces): a long flat cell and a small one
// stand on each other, and the long one holds an opaque strip across the whole of the face they share. Whether
// what lies on the two sides of the strip touches is a matter of rounding, and each cell rounds in coordinates of
// its own face, whose sides differ a hundred times. At every width of the strip, from none to a third of the small
// cell, the two sides must have the same pieces: each piece has one twin, the twins have one area, and all the pieces
// make up the open part. The same with all but a strip opaque: an opening that one side can hold and the other cannot
// is on neither.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <vector>

#include "bolt/backend/interface/interface.hpp"
#include "bolt/core/numerics.hpp"

namespace {
    using namespace bolt;

    constexpr Real LONG = 23, HIGH = 11, SMALL = 0.22, AT = 13.83;
    constexpr int WIDTHS = 60;
    // What a sum of areas in single precision may be off.
    constexpr Real ALLOWED = 1e-4;

    AssemblyCell box(const char* name, Vec3 lo, Vec3 hi, int n) {
        AssemblyCell c;
        c.region = {name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)};
        c.n = n;
        c.K = 2;
        c.blocked.resize(6);
        return c;
    }

    // Two cells with a strip of this width (a share of the small cell's) on the long one's upper face, opaque or the
    // only opening. It slants, as a wall's cut by a triangle.
    std::vector<AssemblyCell> scene(Real width, bool opening) {
        std::vector<AssemblyCell> cells{box("long", {0, 0, -1}, {LONG, HIGH, 0}, 8),
                                        box("small", {AT, 0, 0}, {AT + SMALL, HIGH, 1}, 5)};
        if (width > 0) {
            const Real x = AT + Real(0.55) * SMALL, wide = width * SMALL, slant = Real(0.02) * SMALL;
            const Interface bare = build_interface(cells, 1);
            const PlaneCoords top = bare.plane(0, 5);
            const auto quad = [&](Real from, Real to, Real slant_from, Real slant_to) {
                Polygon p;
                for (const Vec3 x : {Vec3{from, 0, 0}, Vec3{to, 0, 0}, Vec3{to + slant_to, HIGH, 0},
                                     Vec3{from + slant_from, HIGH, 0}}) {
                    p.push_back(top.coords(x));
                }
                return p;
            };
            const Real end = x + wide;
            if (opening) {
                // (In triangles, as a cell gives what its content covers.)
                for (const Polygon& q : {quad(0, x, 0, slant), quad(end, LONG, slant, 0)}) {
                    cells[0].blocked[5].push_back({q[0], q[1], q[2]});
                    cells[0].blocked[5].push_back({q[0], q[2], q[3]});
                }
            } else {
                cells[0].blocked[5] = {quad(x, end, slant, slant)};
            }
        }
        return cells;
    }

    // The number of widths at which the two sides do not have the same pieces, or not the open part.
    int wrong_widths(bool opening) {
        // The narrowest strip or opening that the long cell can hold, of the small cell's width: a narrower one is not
        // there.
        const Real held = numerics().polygon_vertex_merge * LONG / SMALL;
        const char* what = opening ? "an opening" : "a strip";
        int failures = 0, pieces_least = 1 << 30, pieces_most = 0;
        for (int k = opening ? 1 : 0; k <= WIDTHS; ++k) {
            const Real width = k == 0 ? Real(0) : Real(0.33) * std::pow(Real(10), -7 * Real(WIDTHS - k) / WIDTHS);
            try {
                const Interface itf = build_interface(scene(width, opening), 1);
                Real sum[2] = {0, 0};
                int count = 0;
                bool twins = true;
                for (std::size_t i = 0; i < itf.pieces.size(); ++i) {
                    const PositionPiece& p = itf.pieces[i];
                    if (!itf.parts[static_cast<std::size_t>(p.part)].shared) {
                        continue;
                    }
                    const int j = itf.twin[i];
                    twins = twins && j >= 0 && itf.twin[static_cast<std::size_t>(j)] == static_cast<int>(i) &&
                            itf.pieces[static_cast<std::size_t>(j)].cell != p.cell &&
                            itf.pieces[static_cast<std::size_t>(j)].area == p.area && !p.polygons.empty();
                    sum[p.cell] += p.area;
                    count += p.cell;
                }
                const Real all = SMALL * HIGH, open = all * (opening ? width : 1 - width);
                const Real off = std::max(std::fabs(sum[0] - open), std::fabs(sum[1] - open)) / all;
                pieces_least = std::min(pieces_least, count);
                pieces_most = std::max(pieces_most, count);
                if (!twins || off > ALLOWED + held) {
                    std::printf("%s of %.3e of the small cell: %d pieces, twins %s, the area off by %.3e\n", what,
                                static_cast<double>(width), count, twins ? "right" : "WRONG", static_cast<double>(off));
                    ++failures;
                }
            } catch (const std::exception& e) {
                std::printf("%s of %.3e of the small cell: %s\n", what, static_cast<double>(width), e.what());
                ++failures;
            }
        }
        std::printf("%s: %d to %d pieces, %d widths wrong\n", what, pieces_least, pieces_most, failures);
        return failures + (pieces_least == pieces_most ? 1 : 0);
    }
}  // namespace

int main() {
    return wrong_widths(false) + wrong_widths(true) > 0;
}
