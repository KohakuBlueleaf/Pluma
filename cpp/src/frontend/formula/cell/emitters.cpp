#include "emitters.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <set>
#include <utility>

#include "../law/formula_law.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::detail {

    bool sends_narrow_lines(const FormulaState& state) {
        struct Discard : Receiver {
            void add(const Unknown&, Colour) override {}
        } discard;
        const int K = state.lines.geometry.K;
        std::set<int> asked;
        for (std::size_t i = 0; i < state.pieces.size(); ++i) {
            const Piece& pc = state.pieces[i];
            const Material& m = state.scene->materials[static_cast<std::size_t>(pc.material)];
            if (PatchSet::uniform_surface(*state.scene, m,
                                          state.scene->triangles[static_cast<std::size_t>(pc.triangle)]) ||
                !asked.insert(pc.material).second) {
                continue;
            }
            const Real reach = 0.25 * std::sqrt(0.5 * length(cross(pc.p[1] - pc.p[0], pc.p[2] - pc.p[0])));
            const Vec3 centroid = (1.0 / 3.0) * (pc.p[0] + pc.p[1] + pc.p[2]);
            // (the table's lines fall anywhere in a square: 3 x 3 points of it, near its corners and its middle)
            for (int at = 0; at < 9 * K * K; ++at) {
                const int square = at / 9, sub = at % 9;
                const Real sx = (static_cast<Real>(sub % 3) + 0.5) / 3, sy = (static_cast<Real>(sub / 3) + 0.5) / 3;
                const Vec3 up = face_square_direction(
                    pc.frame, {(static_cast<Real>(square % K) + sx) / K, (static_cast<Real>(square / K) + sy) / K},
                    true);
                Line probe;
                probe.carries = Line::Carries::LIGHT;
                probe.weight = {1.0, 1.0, 1.0};
                if (pc.face >= 0) {
                    probe.start = Line::Start::ENTER;
                    probe.face = pc.face;
                    probe.st = state.lines.geometry.faces[static_cast<std::size_t>(pc.face)].coords(centroid);
                } else {
                    probe.start = Line::Start::INSIDE;
                    probe.origin = centroid + reach * up;
                }
                probe.direction = -1.0 * up;
                const Answer met = state.lines.rays.answer(probe, discard);
                if (met.kind != Answer::Kind::EVENT || static_cast<int>(met.visibility.key) != static_cast<int>(i)) {
                    continue;
                }
                int narrow_count = 0;
                respond_by_scale(state.lines.rays, met.handle, met.lines, state.counts.l_u, K, pc.frame.m, nullptr,
                                 nullptr, &narrow_count, nullptr);
                if (narrow_count > 0) {
                    return true;
                }
            }
        }
        return false;
    }

    namespace {

        bool emits(const Material& m) {
            return m.emitted.x > 0.0 || m.emitted.y > 0.0 || m.emitted.z > 0.0;
        }

        // The sides that emit: every front, and the back of a two-sided triangle where it is this cell's (the
        // condition of the emitters' lines, region_emitters.cpp), wound the other way round.
        struct EmittingSide {
            Piece piece;
            std::function<Line(Vec3)> leaving;
        };

        std::vector<EmittingSide> emitting_sides(const FormulaState& state, const CellGeometry& geometry) {
            std::vector<EmittingSide> sides;
            for (std::size_t number = 0; number < state.pieces.size(); ++number) {
                const Piece& pc = state.pieces[number];
                if (!emits(state.scene->materials[static_cast<std::size_t>(pc.material)])) {
                    continue;
                }
                std::function<Line(Vec3)> from;
                if (pc.face >= 0) {
                    from = [face = pc.face, in = geometry.faces[static_cast<std::size_t>(pc.face)]](Vec3 x) {
                        Line line;
                        line.start = Line::Start::INSIDE;
                        line.origin = x;
                        line.face = face;
                        line.st = in.coords(x);
                        return line;
                    };
                } else if (state.start) {
                    // (The handle of a line that starts on a surface names no side of it.)
                    from = [handle = state.start(static_cast<int>(number))](Vec3 x) {
                        Line line;
                        line.start = Line::Start::LEAVE;
                        line.origin = x;
                        line.handle = handle;
                        return line;
                    };
                }
                sides.push_back({pc, from});
                if (pc.triangle >= 0 && state.scene->triangles[static_cast<std::size_t>(pc.triangle)].two_sided &&
                    (pc.face < 0 || (pc.two_sided && !pc.back_across))) {
                    sides.push_back({pc, from});
                    Piece& back = sides.back().piece;
                    std::swap(back.p[1], back.p[2]);
                    back.frame.m = -1.0 * pc.frame.m;
                }
            }
            return sides;
        }

        // THE POINTS OF A PIECE: the centres of the p^2 congruent triangles of its edge
        // subdivision, each a Lambert point (the whole hemisphere about the normal to
        // the horizon, the cosine law, its power exactly pi x the strength). The count p
        // is declared at its least (`emitter_points`) and a GENERATOR for any other p is
        // kept with the piece: the back end sets p from the geometry the piece's own
        // pilot raster sees (backend/lamp/emitter_points.hpp), since the penumbra's
        // first-order ramp that joins neighbouring points needs their spacing small
        // against the distance to the nearest blocker.
        std::vector<SourcePencil> points_of(const Piece& piece, Colour emitted, int p) {
            const Vec3 normal = piece.frame.m;
            const Real piece_area = 0.5 * length(cross(piece.p[1] - piece.p[0], piece.p[2] - piece.p[0]));
            const Real point_area = piece_area / static_cast<Real>(p * p);
            const auto point_at = [&](Real b1, Real b2) {
                return piece.p[0] + (b1 / static_cast<Real>(p)) * (piece.p[1] - piece.p[0]) +
                       (b2 / static_cast<Real>(p)) * (piece.p[2] - piece.p[0]);
            };
            // The spacing of the lattice of points: the longest edge of the piece over p
            // (the distance between neighbouring points of the edge subdivision).
            const Real spacing = std::max({length(piece.p[1] - piece.p[0]), length(piece.p[2] - piece.p[1]),
                                           length(piece.p[0] - piece.p[2])}) /
                                 static_cast<Real>(p);
            std::vector<SourcePencil> out;
            const auto declare = [&](Vec3 origin) {
                SourcePencil pencil;
                pencil.shape = SourcePencil::Shape::HEMISPHERE;
                pencil.origin = origin;
                pencil.axis = normal;
                // The default HEMISPHERE law declares the cosine exactly.
                pencil.strength = point_area * emitted;
                pencil.power = PI * pencil.strength;
                // The point stands for the patch of the emitter between the lattice's
                // points: its spacing, the width of the penumbra's ramp.
                pencil.spacing = spacing;
                out.push_back(std::move(pencil));
            };
            for (int i = 0; i < p; ++i) {
                for (int j = 0; i + j < p; ++j) {
                    declare(point_at(i + 1.0 / 3.0, j + 1.0 / 3.0));
                    if (i + j + 1 < p) {
                        declare(point_at(i + 2.0 / 3.0, j + 2.0 / 3.0));
                    }
                }
            }
            return out;
        }

    }  // namespace

    void declare_pencils(const FormulaState& state, UnifiedCell* cell) {
        for (const Piece& pc : state.pieces) {
            const Material& m = state.scene->materials[static_cast<std::size_t>(pc.material)];
            if (emits(m) && !PatchSet::uniform_surface(*state.scene, m,
                                                       state.scene->triangles[static_cast<std::size_t>(pc.triangle)])) {
                return;
            }
        }
        if (state.counts.emitter_points < 1) {
            return;
        }
        // Every emitter of the cell is a pencil's: there is no part of the source that is not a
        // pencil (`emit_rest` empty, `rest_power` 0). `emit` stays the whole of the same
        // emitters' lines (the base cell's), for the back end that does not take pencils.
        cell->source.emit_rest = nullptr;
        cell->source.rest_power = Colour{};
        for (const EmittingSide& side : emitting_sides(state, cell->geometry)) {
            const Piece& pc = side.piece;
            const Colour emitted = state.scene->materials[static_cast<std::size_t>(pc.material)].emitted;
            const auto points = [piece = pc, emitted](int p) { return points_of(piece, emitted, p); };
            EmitterGroup group;
            group.first = cell->source.pencils.size();
            group.longest = std::max({length(pc.p[1] - pc.p[0]), length(pc.p[2] - pc.p[1]), length(pc.p[0] - pc.p[2])});
            group.centre = (1.0 / 3.0) * (pc.p[0] + pc.p[1] + pc.p[2]);
            group.axis = pc.frame.m;
            group.points = points;
            group.leaving = side.leaving;
            for (SourcePencil& pencil : points(state.counts.emitter_points)) {
                cell->source.pencils.push_back(std::move(pencil));
            }
            group.count = cell->source.pencils.size() - group.first;
            cell->source.emitter_groups.push_back(std::move(group));
        }
    }

}  // namespace bolt::detail
