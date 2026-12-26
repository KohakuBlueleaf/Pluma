#include "places.hpp"

#include "bolt/core/squares.hpp"

namespace bolt::detail::tables {

    namespace {

        Vec2 polygon_centroid(const Polygon& poly, Real* weight) {
            Vec2 sum{};
            Real total = 0.0;
            for (std::size_t i = 1; i + 1 < poly.size(); ++i) {
                const Real at = 0.5 * std::abs(cross(poly[i] - poly[0], poly[i + 1] - poly[0]));
                sum = sum + at * (1.0 / 3.0) * (poly[0] + poly[i] + poly[i + 1]);
                total += at;
            }
            *weight = total;
            return total > 0.0 ? (1.0 / total) * sum : Vec2{};
        }

    }  // namespace

    Places::Places(const TabledCell& cell)
        : cell_(cell), piece_ref_(cell.entries.pieces.size()), piece_centroid_(cell.entries.pieces.size()) {
        for (const FaceGeometry& f : cell_.geometry.faces) {
            face_frame_.push_back(f.frame());
        }
        for (std::size_t p = 0; p < cell_.entries.pieces.size(); ++p) {
            const EntryPiece& pc = cell_.entries.pieces[p];
            const FaceGeometry& face = cell_.geometry.faces[static_cast<std::size_t>(pc.face)];
            Vec2 sum{}, centroid{};
            Real total = 0.0, area_total = 0.0;
            for (const Polygon& poly : pc.polygons) {
                for (const Vec2& v : poly) {
                    sum = sum + v;
                    total += 1.0;
                }
                Real a = 0.0;
                const Vec2 c = polygon_centroid(poly, &a);
                centroid = centroid + a * c;
                area_total += a;
            }
            piece_ref_[p] = total > 0.0 ? (1.0 / total) * sum : Vec2{};
            const Vec2 rel = (area_total > 0.0 ? (1.0 / area_total) * centroid : piece_ref_[p]) - piece_ref_[p];
            piece_centroid_[p] = {Real(rel.x * length(face.eu)), Real(rel.y * length(face.ev))};
        }
    }

    Moment Places::in_moment(int in, Vec3 point, Vec3 inward, Real w) const {
        const EntryRef r = cell_.entries.in_ref[static_cast<std::size_t>(in)];
        const EntryPiece& pc = cell_.entries.pieces[static_cast<std::size_t>(r.piece)];
        const FaceGeometry& face = cell_.geometry.faces[static_cast<std::size_t>(pc.face)];
        const Frame& f = face_frame_[static_cast<std::size_t>(pc.face)];
        const Vec2 rel = face.coords(point) - piece_ref_[static_cast<std::size_t>(r.piece)];
        const Vec2 sq = disc_to_square({dot(inward, f.t1), dot(inward, f.t2)});
        const int iu = r.square % cell_.K, iv = r.square / cell_.K;
        const Real inv = 1.0 / static_cast<Real>(cell_.K);
        return Moment{Real(w * rel.x * length(face.eu)), Real(w * rel.y * length(face.ev)),
                      Real(w * (sq.x - (iu + 0.5) * inv)), Real(w * (sq.y - (iv + 0.5) * inv)), Real(0.0)};
    }

    Moment Places::leave_moment(int leaving, Vec3 point, Vec3 away, Real w) const {
        const int pi = cell_.patches.patch_of_leaving(leaving);
        const Patch& P = cell_.patches.patch(pi);
        const Vec3 rel = point - P.centroid;
        Moment m{};
        if (P.box) {
            m[0] = w * rel.x;
            m[1] = w * rel.y;
            m[2] = w * rel.z;
        } else {
            m[0] = w * dot(rel, P.frame.t1);
            m[1] = w * dot(rel, P.frame.t2);
        }
        if (!P.uniform) {
            static const Frame up{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
            static const Frame down{{1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, -1.0}};
            const int s = leaving - cell_.patches.leaving_first(pi);
            const int local = s % (cell_.K * cell_.K);
            const Frame& f = P.box ? (s < cell_.K * cell_.K ? up : down) : P.frame;
            const Vec2 sq = disc_to_square({dot(away, f.t1), dot(away, f.t2)});
            const Real inv = 1.0 / static_cast<Real>(cell_.K);
            m[3] = Real(w * (sq.x - (local % cell_.K + 0.5) * inv));
            m[4] = Real(w * (sq.y - (local / cell_.K + 0.5) * inv));
        }
        return m;
    }

    Moment Places::source_moment(const End& e, Vec3 point, Vec3 inward, Real w) const {
        if (e.kind == Kind::IN) {
            return in_moment(e.index, point, inward, w);
        }
        if (e.kind == Kind::LEAVE) {
            return leave_moment(e.index, point, inward, w);
        }
        return Moment{};
    }

    Moment Places::reverse_moment(const End& b, Vec3 point, Vec3 travel, Real w) const {
        if (b.kind == Kind::OUT) {
            return in_moment(cell_.reverse_in(b.index), point, -1.0 * travel, w);
        }
        if (b.kind == Kind::ARRIVE) {
            return leave_moment(cell_.patches.leaving_of(b.index), point, -1.0 * travel, w);
        }
        return Moment{};
    }

}  // namespace bolt::detail::tables
