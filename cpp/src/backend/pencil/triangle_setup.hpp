// A triangle made ready for the lattice of a view (docs/implementation/read.md 7.2): its edge functions, its plane and
// the lattice points its lines can reach. For the lent triangles (raster.cpp) and for the faces of the regions
// (face_crossings.cpp).
#pragma once

#include <array>
#include <cstdint>

#include "bolt/backend/pencil/pencil.hpp"
#include "bolt/unified/unified_cell.hpp"

namespace bolt {

    struct TriangleSetup {
        // The edge functions E_k(a, b) = e0 + a ex + b ey (not made positive by the
        // orientation), and which edge owns a lattice point it passes through.
        Real e0[3]{}, ex[3]{}, ey[3]{};
        bool owned[3]{};
        // The sign the edge functions have inside the triangle.
        Real sign = 1.0;
        // The triangle's normal n = (p1 - p0) x (p2 - p0), and the distance's
        // numerator and denominator: PERSPECTIVE dist = |D| n0 / S(a, b) with
        // S = s0 + a sx + b sy = n . D; PARALLEL t = (n0 - a nx - b ny) / s0.
        Vec3 normal{};
        // The triangle's plane: the unit normal and n . x = off, and the scale its
        // rounding is taken against (the largest coordinate of its first corner).
        Vec3 unit{};
        Real off = 0.0, scale = 0.0;
        Real n0 = 0.0, nx = 0.0, ny = 0.0, s0 = 0.0, sx = 0.0, sy = 0.0;
        int cell = -1;
        std::uint64_t key = 0;
        bool two_sided = false;
        Real cover = 1.0;
        bool varies = false;
        // The surface (connected same-facing component) it belongs to, and which of its
        // edges are a boundary or a silhouette.
        int comp = -1;
        std::uint8_t cut = 0;
        // The lattice points whose lines can meet it (inclusive).
        int i0 = 0, i1 = -1, j0 = 0, j1 = -1;
        bool valid = false;
    };

    // Of a triangle by its corners in the world; what is not of its geometry is left to whoever asks. `valid` false: no
    // line of the lattice meets it, or it is edge-on.
    TriangleSetup make_setup(const PencilView& v, const std::array<Vec3, 3>& corners);

    // The side of its plane the origin (or the direction) is on, +1 or -1, or 0 for a triangle edge-on to it.
    int facing_of(const PencilView& v, const Placement& placement, const LentTriangle& triangle);

    // The corners of a triangle of a cell, in the world.
    inline std::array<Vec3, 3> in_world(const Placement& placement, const LentTriangle& t) {
        return {placement.to_world(t.p[0]), placement.to_world(t.p[1]), placement.to_world(t.p[2])};
    }

    // Whether the region of the cell may meet the view's lattice lines: its corners in the lattice coordinates (a bound
    // that never misses: a corner behind the origin keeps the cell, a region wholly behind or wholly outside the
    // lattice leaves it out).
    bool region_meets_view(const UnifiedCell& cell, const PencilView& v);

}  // namespace bolt
