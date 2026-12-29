#include "world_entries.hpp"

#include <algorithm>
#include <bit>
#include <map>
#include <set>
#include <tuple>

#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/backend/interface/interface.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/geometry/polygon.hpp"

namespace bolt::gaze {

    namespace {

        // The interface's pieces of one face in the cell's own order (CellEntries: the grid cell, then
        // the piece's rank).
        std::vector<int> pieces_of_face(const Interface& f, int cell, int face) {
            std::vector<int> ids;
            for (const std::vector<int>& here : f.grid[static_cast<std::size_t>(f.face_index(cell, face))]) {
                ids.insert(ids.end(), here.begin(), here.end());
            }
            return ids;
        }

        std::vector<EntryNeighbour> own_numbers(const std::vector<Neighbour>& of, const std::map<int, int>& local) {
            std::vector<EntryNeighbour> out;
            for (const Neighbour& n : of) {
                out.push_back({local.at(n.piece), n.length});
            }
            std::sort(out.begin(), out.end(),
                      [](const EntryNeighbour& a, const EntryNeighbour& b) { return a.piece < b.piece; });
            return out;
        }

        // The box of what a face covers of another, in the other's (s, t), and the grid cells that hold it.
        class Covered {
        public:
            Covered(const UnifiedCell& cell, int f, const UnifiedCell& other, const FaceGeometry& face) {
                Polygon shadow;
                for (const Vec2 st : cell.geometry.faces[static_cast<std::size_t>(f)].polygon) {
                    shadow.push_back(face.coords(other.placement.to_local(
                        cell.placement.to_world(cell.geometry.faces[static_cast<std::size_t>(f)].point(st)))));
                }
                bounds(shadow, lo_, hi_);
                const auto widen = [](Real* lo, Real* hi, int n, Real* grid_lo, Real* grid_hi) {
                    // (A line on the border can be taken for one through it by the rounding of either.)
                    const Real pad = WIDER * (numerics().cut_same_line + numerics().cut_on_contact);
                    *lo = std::max(Real(0), *lo) - pad;
                    *hi = std::min(Real(1), *hi) + pad;
                    *grid_lo = static_cast<Real>(interval_of(*lo, n)) / static_cast<Real>(n) - pad;
                    *grid_hi = static_cast<Real>(interval_of(*hi, n) + 1) / static_cast<Real>(n) + pad;
                };
                widen(&lo_.x, &hi_.x, face.grid.nu, &grid_lo_.x, &grid_hi_.x);
                widen(&lo_.y, &hi_.y, face.grid.nv, &grid_lo_.y, &grid_hi_.y);
            }

            // Whether the line can cut a piece there: it passes through the box, and its stretch meets a grid cell
            // that holds a part of it. A superset.
            bool cut_by(const FaceCut& l) const {
                const Vec2 along = l.b - l.a;
                const Real off[4] = {cross(along, lo_ - l.a), cross(along, Vec2{hi_.x, lo_.y} - l.a),
                                     cross(along, hi_ - l.a), cross(along, Vec2{lo_.x, hi_.y} - l.a)};
                if (*std::min_element(off, off + 4) > 0 || *std::max_element(off, off + 4) < 0) {
                    return false;
                }
                Real from = 0, to = 1;
                const auto within = [&](Real at, Real by, Real lo, Real hi) {
                    if (by == 0) {
                        return at >= lo && at <= hi;
                    }
                    from = std::max(from, std::min((lo - at) / by, (hi - at) / by));
                    to = std::min(to, std::max((lo - at) / by, (hi - at) / by));
                    return from <= to;
                };
                return within(l.a.x, along.x, grid_lo_.x, grid_hi_.x) && within(l.a.y, along.y, grid_lo_.y, grid_hi_.y);
            }

        private:
            static constexpr Real WIDER = 2;  // than the interface's own tests, so that it never decides
            Vec2 lo_, hi_, grid_lo_, grid_hi_;
        };

    }  // namespace

    FaceContacts contacts_of(const Carrier& carrier, const SpaceIndex& space, CellFace face) {
        FaceContacts out;
        space.facing(face.cell, face.face, &out.cells);
        std::vector<int> world = out.cells;
        world.insert(std::lower_bound(world.begin(), world.end(), face.cell), face.cell);
        std::vector<AssemblyCell> cells;
        for (const int c : world) {
            cells.push_back(assembly_cell(carrier.cell(c)));
        }
        const int self = static_cast<int>(std::lower_bound(world.begin(), world.end(), face.cell) - world.begin());
        out.lines = lines_of_face(cells, {self, face.face});
        for (ContactLine& l : out.lines) {
            for (int& c : l.cells) {
                c = world[static_cast<std::size_t>(c)];
            }
        }
        return out;
    }

    std::vector<int> cells_that_cut(const Carrier& carrier, int cell,
                                    const std::function<const FaceContacts&(CellFace)>& contacts) {
        std::set<int> used{cell};
        const CellGeometry& mine = carrier.cell(cell).geometry;
        const int faces = static_cast<int>(mine.faces.size());
        for (int f = 0; f < faces; ++f) {
            for (const int b : contacts({cell, f}).cells) {
                used.insert(b);
                const UnifiedCell& other = carrier.cell(b);
                for (int g = 0; g < static_cast<int>(other.geometry.faces.size()); ++g) {
                    const FaceContacts& theirs = contacts({b, g});
                    if (!std::binary_search(theirs.cells.begin(), theirs.cells.end(), cell)) {
                        continue;
                    }
                    const FaceGeometry& face = other.geometry.faces[static_cast<std::size_t>(g)];
                    const Covered covered(carrier.cell(cell), f, other, face);
                    for (const ContactLine& l : theirs.lines) {
                        if (covered.cut_by(l.cut)) {
                            used.insert(l.cells.begin(), l.cells.end());
                        }
                    }
                }
            }
        }
        return {used.begin(), used.end()};
    }

    std::array<std::uint64_t, 2> placed_geometry(const UnifiedCell& cell) {
        std::array<std::uint64_t, 2> out{0x706c616365645f31ULL, 0x706c616365645f32ULL};
        const auto word = [&out](std::uint64_t w) { out = {mix64(out[0] ^ w), mix64(out[1] + mix64(~w))}; };
        const auto number = [&word](Real r) { word(std::bit_cast<std::uint64_t>(static_cast<double>(r))); };
        const auto vector = [&number](Vec3 v) {
            number(v.x);
            number(v.y);
            number(v.z);
        };
        const auto set = [&](const ConvexSet& s) {
            word(s.size());
            for (const Polygon& p : s) {
                word(p.size());
                for (const Vec2 v : p) {
                    number(v.x);
                    number(v.y);
                }
            }
        };
        vector(cell.placement.origin);
        for (const Vec3 a : cell.placement.axis) {
            vector(a);
        }
        word(static_cast<std::uint64_t>(cell.geometry.K));
        word(cell.geometry.faces.size());
        for (const FaceGeometry& f : cell.geometry.faces) {
            const auto& [origin, eu, ev, hand, polygon, grid, blocked, footprint, cuts] = f;
            for (const Vec3 v : {origin, eu, ev}) {
                vector(v);
            }
            for (const int i : {hand, grid.nu, grid.nv}) {
                word(static_cast<std::uint64_t>(i));
            }
            set({polygon});
            set(blocked);
            set(footprint);
            word(cuts.size());
            for (const SurfaceCut& c : cuts) {
                for (const Vec2 v : {c.a, c.b, c.front}) {
                    number(v.x);
                    number(v.y);
                }
            }
        }
        return out;
    }

    CutCell cut_by(const Carrier& carrier, int cell, const std::vector<int>& world, int cut_side) {
        const int faces = static_cast<int>(carrier.cell(cell).geometry.faces.size());
        std::vector<AssemblyCell> cells;
        for (const int c : world) {
            cells.push_back(assembly_cell(carrier.cell(c)));
        }
        const Interface f = build_interface(cells, cut_side);
        const int self = static_cast<int>(std::lower_bound(world.begin(), world.end(), cell) - world.begin());

        CutCell out;
        out.cells_used = static_cast<int>(world.size());
        std::vector<int> ids;
        for (int k = 0; k < faces; ++k) {
            const std::vector<int> here = pieces_of_face(f, self, k);
            ids.insert(ids.end(), here.begin(), here.end());
        }
        std::map<int, int> local;
        for (std::size_t i = 0; i < ids.size(); ++i) {
            local[ids[i]] = static_cast<int>(i);
        }
        const std::vector<std::vector<Neighbour>> neighbours = piece_neighbours(f), across = piece_neighbours_across(f);
        CellEntries& e = out.entries;
        const int squares = f.squares_of(self);
        // By part of the small interface: the rank of each piece of its other side.
        std::map<int, std::map<int, int>> ranks;
        std::set<int> touching;
        for (std::size_t i = 0; i < ids.size(); ++i) {
            const PositionPiece& q = f.pieces[static_cast<std::size_t>(ids[i])];
            EntryPiece p;
            p.face = q.face;
            p.iu = q.iu;
            p.iv = q.iv;
            p.polygons = q.polygons;
            p.area = q.area;
            e.pieces.push_back(std::move(p));
            e.in_group.push_back({e.in_count(), squares});
            e.out_group.push_back({e.out_count(), squares});
            for (int k = 0; k < squares; ++k) {
                e.in_ref.push_back({static_cast<int>(i), k});
                e.out_ref.push_back({static_cast<int>(i), k});
                e.in_measure.push_back(f.measure(f.entry(ids[i], SIDE_IN, k)));
                e.out_measure.push_back(f.measure(f.entry(ids[i], SIDE_OUT, k)));
            }
            e.neighbours.push_back(own_numbers(neighbours[static_cast<std::size_t>(ids[i])], local));
            e.across.push_back(own_numbers(across[static_cast<std::size_t>(ids[i])], local));
            OtherSide other;
            const int twin = f.twin[static_cast<std::size_t>(ids[i])];
            if (twin >= 0) {
                const PositionPiece& t = f.pieces[static_cast<std::size_t>(twin)];
                std::map<int, int>& rank = ranks[q.part];
                if (rank.empty()) {
                    int next = 0;
                    for (const int id : pieces_of_face(f, t.cell, t.face)) {
                        if (f.pieces[static_cast<std::size_t>(id)].part == q.part) {
                            rank[id] = next++;
                        }
                    }
                }
                other = {world[static_cast<std::size_t>(t.cell)], t.face, rank.at(twin)};
                out.shared_pieces[{q.face, other.cell, other.face}].push_back(static_cast<int>(i));
            }
            out.across.push_back(other);
        }
        for (const Part& p : f.parts) {
            if (p.shared && (p.cell_a == self || p.cell_b == self)) {
                touching.insert(world[static_cast<std::size_t>(p.cell_a == self ? p.cell_b : p.cell_a)]);
            }
        }
        out.touching.assign(touching.begin(), touching.end());
        std::vector<char> shared;
        for (const OtherSide& o : out.across) {
            shared.push_back(o.cell >= 0 ? 1 : 0);
        }
        out.places = PieceGrid(carrier.cell(cell).geometry, e, std::move(shared));
        return out;
    }

}  // namespace bolt::gaze
