#include "connection_start.hpp"

#include <cmath>

#include "bolt/core/squares.hpp"
#include "bolt/geometry/polygon.hpp"

namespace bolt::gaze {

    namespace {

        // A point of a piece, uniform in its area: a triangle of its polygons by the number t.
        Vec2 point_of(const EntryPiece& piece, Real t, Vec2 u) {
            Real whole = 0;
            for (const Polygon& p : piece.polygons) {
                whole += area(p);
            }
            Real left = t * whole;
            Vec2 a, b, c;
            for (const Polygon& p : piece.polygons) {
                for (std::size_t k = 1; k + 1 < p.size(); ++k) {
                    a = p[0];
                    b = p[k];
                    c = p[k + 1];
                    const Real size = std::abs(cross(b - a, c - a)) / 2;
                    if (left < size) {
                        const Real s = std::sqrt(u.x);
                        return (1 - s) * a + (s * (1 - u.y)) * b + (s * u.y) * c;
                    }
                    left -= size;
                }
            }
            return (Real(1) / 3) * (a + b + c);
        }

    }  // namespace

    StartFace start_face(World& world, const LitFace& lit) {
        StartFace from;
        from.lit = &lit;
        from.cell = &world.cell(lit.face.cell);
        from.asset = &world.asset(lit.face.cell);
        const Placement& to = from.cell->placement;
        const Frame f = from.cell->geometry.faces[static_cast<std::size_t>(lit.face.face)].frame();
        from.outward = {to.to_world_direction(f.t1), to.to_world_direction(f.t2), to.to_world_direction(f.m)};
        return from;
    }

    StartPoint start_point(const StartFace& face, const LitPiece& lit, Real t, Vec2 u) {
        const EntryPiece& piece = face.asset->entries.pieces[static_cast<std::size_t>(lit.piece)];
        StartPoint p{lit.piece, piece.face, piece.area, point_of(piece, t, u), {}, {}};
        p.local = face.cell->geometry.faces[static_cast<std::size_t>(piece.face)].point(p.st);
        p.x = face.cell->placement.to_world(p.local);
        return p;
    }

    LineSegment leaving(const StartFace& face, const StartPoint& from, Vec3 d, Real length, Port* in) {
        LineSegment segment;
        segment.origin = from.local;
        segment.direction = face.cell->placement.to_local_direction(d);
        segment.length = length;
        segment.face = from.face;
        segment.st = from.st;
        const FaceGeometry& g = face.cell->geometry.faces[static_cast<std::size_t>(from.face)];
        const int square = face_square_of(g.frame(), -segment.direction, face.cell->geometry.K);
        *in = {face.lit->face.cell, face.asset->entries.in_group[static_cast<std::size_t>(from.piece)].first + square};
        return segment;
    }

    bool in_the_field(const Region& region, const LitFace& face, Port in) {
        const Relation* const relation = face.asked ? region.relation_of(in) : nullptr;
        return relation != nullptr && relation->by == Through::FIELD;
    }

    int first_met(const World& world, const StartFace& face, Vec3 x, Vec3 d, std::uint64_t key) {
        const Face own = face.lit->face;
        const Across across = world.carrier().across(own.cell, own.face, x, key);
        CarrierHit hit;
        return across.cell >= 0 ? across.cell : world.carrier().first_region(x, d, own.cell, key, &hit) ? hit.cell : -1;
    }

}  // namespace bolt::gaze
