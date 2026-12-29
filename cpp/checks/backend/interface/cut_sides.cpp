// The two sides of the cuts (docs/implementation/interface.md 3, cuts and the raster): two cells stand on each other,
// and walls cross the face they share. What lies behind the nearest cut has an area in closed form: beside a wall across
// the face, beside one that ends in the open, between two that look one way, in a wedge so sharp that the normals at its
// end nearly cancel (one of its walls given by both cells, as a wall that both own is), and nothing at two sheets back
// to back. The area found is within what the squares on the border can be off, at every raster and in every unit of
// length; nothing of the face is lost; and one square a side divides nothing.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "bolt/backend/interface/interface.hpp"
#include "bolt/core/numerics.hpp"

namespace {
    using namespace bolt;

    constexpr Real WIDE = 1.5, HIGH = 1;
    // What a sum of areas in single precision may be off, as a share of the face.
    constexpr Real ALLOWED = 1e-4;

    // A wall in the shared face: its ends, the way it looks, and which cells give it.
    struct Wall {
        Vec2 a, b, front;
        bool lower = true, upper = false;
    };

    struct Case {
        const char* name;
        std::vector<Wall> walls;
        Real area;    // behind
        Vec2 border;  // the border's length along x and along y, summed over its stretches
        Vec2 inside;  // a place behind
    };

    AssemblyCell box(const char* name, Vec3 lo, Vec3 hi) {
        AssemblyCell c;
        c.region = {name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)};
        c.n = 3;
        c.K = 2;
        c.cuts.resize(6);
        return c;
    }

    Vec2 unit(Vec2 v) {
        return (1 / std::sqrt(dot(v, v))) * v;
    }

    int wrong(const Case& c, Real scale, int side, bool alone) {
        std::vector<AssemblyCell> cells{box("lower", {0, 0, -scale}, {scale * WIDE, scale * HIGH, 0})};
        if (!alone) {
            cells.push_back(box("upper", {0, 0, 0}, {scale * WIDE, scale * HIGH, scale}));
        }
        const Interface bare = build_interface(cells, 1);
        // The faces that look at each other: the lower cell's upper one and the upper cell's lower one.
        const auto put = [&](int cell, const Wall& w) {
            for (int f = 0; f < 6; ++f) {
                const RegionFace face = bare.regions[static_cast<std::size_t>(cell)].face(f);
                if (face.normal.z * static_cast<Real>(cell == 0 ? 1 : -1) < Real(0.5)) {
                    continue;
                }
                const PlaneCoords plane = bare.plane(cell, f);
                const auto at = [&](Vec2 p) { return plane.coords({scale * p.x, scale * p.y, 0}); };
                const Vec3 n{w.front.x, w.front.y, 0};
                cells[static_cast<std::size_t>(cell)].cuts[static_cast<std::size_t>(f)].push_back(
                    {at(w.a), at(w.b), {dot(n, normalize(plane.eu)), dot(n, normalize(plane.ev))}});
            }
        };
        for (const Wall& w : c.walls) {
            if (w.lower || alone) {
                put(0, w);
            }
            if (w.upper && !alone) {
                put(1, w);
            }
        }
        const Interface itf = build_interface(cells, side);
        const Real whole = scale * scale * WIDE * HIGH;
        Real behind = 0, pieces = 0;
        std::size_t classes = 0;
        bool twins = true;
        for (std::size_t k = 0; k < itf.parts.size(); ++k) {
            const Part& p = itf.parts[k];
            const RegionFace face = itf.regions[static_cast<std::size_t>(p.cell_a)].face(p.face_a);
            if (p.cell_a != 0 || face.normal.z < Real(0.5)) {
                continue;
            }
            classes = p.classes.size();
            const PlaneCoords plane = itf.plane(p.cell_a, p.face_a);
            const Vec2 inside = plane.coords({scale * c.inside.x, scale * c.inside.y, 0});
            for (const ConvexSet& s : p.classes) {
                if (std::any_of(s.begin(), s.end(), [&](const Polygon& q) { return holds_half_open(q, inside); })) {
                    behind = area(s) * length(plane.eu) * length(plane.ev);
                }
            }
            for (std::size_t i = 0; i < itf.pieces.size(); ++i) {
                if (itf.pieces[i].part == static_cast<int>(k) && itf.pieces[i].cell == 0) {
                    pieces += itf.pieces[i].area;
                    twins = twins && (alone || itf.twin[i] >= 0);
                }
            }
        }
        // Each square on the border is on the wrong side by half of itself at most.
        const Real n = static_cast<Real>(side);
        const Real squares = c.border.x / WIDE * n + c.border.y / HIGH * n + 2 * static_cast<Real>(c.walls.size());
        const Real off = std::fabs(behind / (scale * scale) - c.area);
        const Real most = Real(0.5) * squares * WIDE * HIGH / (n * n) + ALLOWED;
        const bool divided = side > 1 && c.area > 0;
        const bool good = (divided ? classes == 2 && off <= most : classes == 0) &&
                          std::fabs(pieces - whole) <= ALLOWED * whole && twins;
        std::printf("%-28s %-6s unit %-6g raster %3d: %zu classes, behind %.5f of %.5f (at most %.5f off), pieces %.6f of "
                    "the face%s\n",
                    c.name, alone ? "alone" : "shared", static_cast<double>(scale), side, classes,
                    static_cast<double>(behind / (scale * scale)), static_cast<double>(c.area), static_cast<double>(most),
                    static_cast<double>(pieces / whole), good ? "" : "  WRONG");
        return good ? 0 : 1;
    }
}  // namespace

int main() {
    const Vec2 slant = unit({1, Real(-0.4)});
    const Vec2 up = unit({Real(-0.1), 1}), down = unit({Real(-0.1), -1});
    const std::vector<Case> cases{
        {"a wall across", {{{Real(0.3), 0}, {Real(0.7), 1}, slant}}, Real(0.5), {Real(0.4), 1}, {Real(0.1), Real(0.5)}},
        {"a wall that ends in the open",
         {{{Real(0.6), Real(0.35)}, {Real(0.6), Real(0.7)}, {1, 0}}},
         Real(0.6),
         {0, 1},
         {Real(0.1), Real(0.5)}},
        // Behind the first, and past the middle between the two behind the second.
        {"two that look one way",
         {{{Real(0.25), 0}, {Real(0.25), 1}, {1, 0}}, {{Real(1.15), 0}, {Real(1.15), 1}, {1, 0}, false, true}},
         Real(0.7),
         {0, 3},
         {Real(1.1), Real(0.5)}},
        {"a sharp wedge",
         {{{Real(0.2), Real(0.5)}, {Real(1.2), Real(0.6)}, up, true, true},
          {{Real(1.2), Real(0.4)}, {Real(0.2), Real(0.5)}, down},
          {{Real(1.2), Real(0.6)}, {Real(1.2), Real(0.4)}, {1, 0}, false, true}},
         Real(0.1),
         {2, Real(0.4)},
         {Real(1.1), Real(0.5)}},
        {"two sheets back to back",
         {{{Real(0.8), 0}, {Real(0.8), 1}, {1, 0}}, {{Real(0.8), 1}, {Real(0.8), 0}, {-1, 0}}},
         0,
         {0, 0},
         {Real(0.1), Real(0.5)}},
    };
    int failures = 0;
    for (const Case& c : cases) {
        for (const Real scale : {Real(1), Real(1e-3), Real(1e3)}) {
            for (const int side : {1, 12, 24, 96}) {
                for (const bool alone : {false, true}) {
                    failures += wrong(c, scale, side, alone);
                }
            }
        }
    }
    return failures > 0;
}
