// The crossings of the faces of the cells that carry light, by lattice point (PencilMap::crossings): the faces'
// polygons are fans of triangles drawn into the lattice by the same edge functions as the lent triangles (one tie rule,
// the distance exact), every lattice point a triangle covers a crossing ahead of the origin, whichever way it is
// crossed.
#include <algorithm>
#include <cmath>
#include <vector>

#include "realisations.hpp"
#include "triangle_setup.hpp"

namespace bolt {

    namespace {

        struct FaceTriangle {
            TriangleSetup setup;
            // Its corners run against the outward normal.
            bool flip = false;
        };

        // Rows that one thread takes: fewer than of the triangles, for the faces of the regions reach over much of the
        // lattice.
        constexpr int ROWS = 4;

        bool before(const PencilCrossing& p, const PencilCrossing& q) {
            if (p.distance != q.distance) {
                return p.distance < q.distance;
            }
            return p.cell < q.cell || (p.cell == q.cell && p.face < q.face);
        }

    }  // namespace

    PencilCrossings cross_faces(const Carrier& carrier, const PencilView& v, const std::vector<int>& met,
                                PencilCounts* counts) {
        std::vector<std::vector<FaceTriangle>> by_cell(met.size());
        long triangles = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : triangles)
        for (std::size_t n = 0; n < met.size(); ++n) {
            const UnifiedCell& cell = carrier.cell(met[n]);
            // Only the cells a line crosses unasked: those that are no meeting at their face.
            if (!cell.rays.present() || cell.declaration.gives == Gives::FIELD_ONLY || meets_at_face(cell)) {
                continue;
            }
            for (std::size_t f = 0; f < cell.geometry.faces.size(); ++f) {
                const FaceGeometry& fg = cell.geometry.faces[f];
                if (fg.polygon.size() < 3) {
                    continue;
                }
                const Vec3 outward = cell.placement.to_world_direction(fg.normal());
                for (std::size_t k = 1; k + 1 < fg.polygon.size(); ++k) {
                    ++triangles;
                    const std::array<Vec3, 3> p{cell.placement.to_world(fg.point(fg.polygon[0])),
                                                cell.placement.to_world(fg.point(fg.polygon[k])),
                                                cell.placement.to_world(fg.point(fg.polygon[k + 1]))};
                    FaceTriangle t;
                    t.setup = make_setup(v, p);
                    if (!t.setup.valid) {
                        continue;
                    }
                    t.setup.cell = met[n];
                    t.setup.key = static_cast<std::uint64_t>(f);
                    t.flip = dot(cross(p[1] - p[0], p[2] - p[0]), outward) < 0.0;
                    by_cell[n].push_back(t);
                }
            }
        }
        counts->face_triangles += triangles;

        const bool perspective = v.kind == PencilKind::PERSPECTIVE;
        const Real xx = dot(v.ax, v.ax), yy = dot(v.ay, v.ay);
        const int bands = (v.height + ROWS - 1) / ROWS;
        PencilCrossings out;
        out.band_points = static_cast<std::size_t>(ROWS) * static_cast<std::size_t>(v.width);
        out.band.resize(static_cast<std::size_t>(bands));
        out.end.resize(static_cast<std::size_t>(v.width) * static_cast<std::size_t>(v.height));
        long tested = 0, covered = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : tested, covered)
        for (int band = 0; band < bands; ++band) {
            const int row_lo = band * ROWS, row_hi = std::min(v.height, row_lo + ROWS) - 1;
            // In the order of the cells first, with the point of each; then by point.
            std::vector<PencilCrossing> mine;
            std::vector<int> point;
            const auto draw = [&](const FaceTriangle& t) {
                const TriangleSetup& s = t.setup;
                const UnifiedCell& cell = carrier.cell(s.cell);
                const FaceGeometry& fg = cell.geometry.faces[static_cast<std::size_t>(s.key)];
                for (int j = std::max(s.j0, row_lo); j <= std::min(s.j1, row_hi); ++j) {
                    const Real b = v.coord_b(j);
                    for (int i = s.i0; i <= s.i1; ++i) {
                        ++tested;
                        const Real a = v.coord_a(i);
                        bool inside = true;
                        for (int k = 0; k < 3 && inside; ++k) {
                            const Real e = s.e0[k] + a * s.ex[k] + b * s.ey[k];
                            inside = e == 0.0 ? s.owned[k] : s.sign * e > 0.0;
                        }
                        if (!inside) {
                            continue;
                        }
                        Real distance, denominator;
                        if (perspective) {
                            denominator = s.s0 + a * s.sx + b * s.sy;
                            if (!(s.sign * denominator > 0.0)) {
                                continue;
                            }
                            distance = std::sqrt(1.0 + a * a * xx + b * b * yy) * (s.n0 / denominator);
                        } else {
                            denominator = s.s0;
                            distance = (s.n0 - a * s.nx - b * s.ny) / denominator;
                            if (!(distance > 0.0)) {
                                continue;
                            }
                        }
                        ++covered;
                        PencilCrossing x;
                        x.cell = s.cell;
                        x.face = static_cast<int>(s.key);
                        // The outward normal against the line: the line enters.
                        x.entering = (t.flip ? -denominator : denominator) < 0.0;
                        x.distance = distance;
                        x.st = fg.coords(cell.placement.to_local(v.start(i, j) + distance * v.direction(i, j)));
                        mine.push_back(x);
                        point.push_back((j - row_lo) * v.width + i);
                    }
                }
            };
            for (const std::vector<FaceTriangle>& of_cell : by_cell) {
                for (const FaceTriangle& t : of_cell) {
                    if (t.setup.j0 <= row_hi && t.setup.j1 >= row_lo) {
                        draw(t);
                    }
                }
            }
            const auto points = static_cast<std::size_t>(row_hi - row_lo + 1) * static_cast<std::size_t>(v.width);
            int* const end = out.end.data() + static_cast<std::size_t>(row_lo) * static_cast<std::size_t>(v.width);
            std::vector<int> next(points + 1, 0);
            for (const int p : point) {
                ++next[static_cast<std::size_t>(p) + 1];
            }
            for (std::size_t p = 0; p < points; ++p) {
                next[p + 1] += next[p];
                end[p] = next[p + 1];
            }
            std::vector<PencilCrossing>& to = out.band[static_cast<std::size_t>(band)];
            to.resize(mine.size());
            for (std::size_t k = 0; k < mine.size(); ++k) {
                to[static_cast<std::size_t>(next[static_cast<std::size_t>(point[k])]++)] = mine[k];
            }
            for (std::size_t p = 0; p < points; ++p) {
                std::sort(to.begin() + (p == 0 ? 0 : end[p - 1]), to.begin() + end[p], before);
            }
        }
        counts->face_points_tested += tested;
        counts->face_points_covered += covered;
        return out;
    }

}  // namespace bolt
