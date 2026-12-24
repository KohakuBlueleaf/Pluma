#include <algorithm>
#include <cmath>

#include "build_stages.hpp"
#include "plane_sets.hpp"
#include "bolt/core/numerics.hpp"

namespace bolt::interface_build {

    // For every touching cell (a shared part's other cell), the planes of its faces that run along its
    // contact (to 1e-9 of the face's (s, t), which are relative); the contacts of all cells on one line
    // taken together, the line cut from the first contact to the last (the openings between them included),
    // measured where the contacts lie on the line.
    std::vector<ContactLine> contact_lines(const Interface& itf, CellFace face, const std::vector<const Part*>& parts) {
        const int c = face.cell, f = face.face;
        const PlaneCoords pc = itf.plane(c, f);
        struct Line {
            Vec2 n;
            Real c;  // n . st + c = 0, |n| = 1
            Real lo, hi;
            Vec2 dir, base;
            int first, at_lo, at_hi;  // the cells that made it, and that reach farthest
            void reach(Real from, Real to, int from_cell, int to_cell) {
                if (from < lo) {
                    lo = from;
                    at_lo = from_cell;
                }
                if (to > hi) {
                    hi = to;
                    at_hi = to_cell;
                }
            }
        };
        std::vector<Line> lines;
        for (const Part* part : parts) {
            const Part& p = *part;
            if (!p.shared) {
                continue;
            }
            const int other = p.cell_a == c ? p.cell_b : p.cell_a;
            const ConvexSet contact =
                (p.cell_a == c && p.face_a == f) ? p.region : carry(p.region, itf.plane(p.cell_a, p.face_a), pc);
            for (int g = 0; g < itf.face_count(other); ++g) {
                const RegionFace rg = itf.regions[other].face(g);
                // n_g . (origin + s eu + t ev - o_g) = 0 in face coordinates.
                Vec2 n{dot(pc.eu, rg.normal), dot(pc.ev, rg.normal)};
                Real cc = dot(pc.origin - rg.origin, rg.normal);
                const Real len = std::sqrt(dot(n, n));
                // (n is in the length of the face's axes: parallel is a share of them.)
                if (len <= numerics().cut_plane_parallel * std::sqrt(dot(pc.eu, pc.eu) + dot(pc.ev, pc.ev))) {
                    continue;  // parallel to the face
                }
                n = (1.0 / len) * n;
                cc /= len;
                const Vec2 dir{-n.y, n.x}, base = (-cc) * n;
                // The contact's points on the line: its vertices there.
                Real lo = INFINITY, hi = -INFINITY;
                for (const Polygon& poly : contact) {
                    for (const Vec2 v : poly) {
                        if (std::fabs(dot(n, v) + cc) <= numerics().cut_on_contact) {
                            lo = std::min(lo, dot(dir, v - base));
                            hi = std::max(hi, dot(dir, v - base));
                        }
                    }
                }
                if (!(hi - lo > numerics().cut_stretch_length)) {
                    continue;  // the plane does not run along this contact
                }
                bool merged = false;
                for (Line& l : lines) {
                    if (std::fabs(l.n.x - n.x) + std::fabs(l.n.y - n.y) < numerics().cut_same_line &&
                        std::fabs(l.c - cc) < numerics().cut_same_line) {
                        l.reach(lo, hi, other, other);
                        merged = true;
                    } else if (std::fabs(l.n.x + n.x) + std::fabs(l.n.y + n.y) < numerics().cut_same_line &&
                               std::fabs(l.c + cc) < numerics().cut_same_line) {
                        // the same line, the other orientation
                        l.reach(-hi, -lo, other, other);
                        merged = true;
                    }
                }
                if (!merged) {
                    lines.push_back({n, cc, lo, hi, dir, base, other, other, other});
                }
            }
        }
        std::vector<ContactLine> out;
        for (const Line& l : lines) {
            out.push_back({{{l.n, l.base}, l.base + l.lo * l.dir, l.base + l.hi * l.dir}, {l.first, l.at_lo, l.at_hi}});
        }
        return out;
    }

    std::vector<std::vector<FaceCut>> cut_lines(const Interface& itf) {
        std::vector<std::vector<FaceCut>> cuts(itf.face_total());
        for (int c = 0; c < static_cast<int>(itf.regions.size()); ++c) {
            for (int f = 0; f < itf.face_count(c); ++f) {
                const int fi = itf.face_index(c, f);
                std::vector<const Part*> parts;
                for (const int pid : itf.face_parts[fi]) {
                    parts.push_back(&itf.parts[pid]);
                }
                for (const ContactLine& l : contact_lines(itf, {c, f}, parts)) {
                    cuts[fi].push_back(l.cut);
                }
            }
        }
        return cuts;
    }

}  // namespace bolt::interface_build

namespace bolt {

    std::vector<ContactLine> lines_of_face(const std::vector<AssemblyCell>& cells, CellFace face) {
        Interface itf;
        interface_build::place_cells(itf, cells);
        std::vector<Part> parts;
        for (int c = 0; c < static_cast<int>(cells.size()); ++c) {
            for (int g = 0; c != face.cell && g < itf.face_count(c); ++g) {
                Part p;
                const CellFace other{c, g};
                if (interface_build::shared_part(itf, cells, c < face.cell ? other : face, c < face.cell ? face : other,
                                                 &p)) {
                    parts.push_back(std::move(p));
                }
            }
        }
        std::vector<const Part*> of;
        for (const Part& p : parts) {
            of.push_back(&p);
        }
        return interface_build::contact_lines(itf, face, of);
    }

}  // namespace bolt
