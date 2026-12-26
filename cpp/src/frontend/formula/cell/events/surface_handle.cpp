#include "surface_handle.hpp"

#include <cmath>

#include "bolt/frontend/formula/formula_constants.hpp"

namespace bolt::detail {

    bool surface_handle(const RayPart& base, const CellGeometry& geometry, const Piece& piece, int index, Vec3 point,
                        Vec3 side, Real reach, Handle* handle, int& probes) {
        struct Discard : Receiver {
            void add(const Unknown&, Colour) override {}
        } discard;
        const Vec3 centroid = (1.0 / 3.0) * (piece.p[0] + piece.p[1] + piece.p[2]);
        const auto try_probe = [&](Vec3 at, Vec3 normal, Real r) {
            Line probe;
            probe.carries = Line::Carries::LIGHT;
            probe.weight = {1.0, 1.0, 1.0};
            Answer met;
            if (piece.face >= 0) {
                const FaceGeometry& f = geometry.faces[static_cast<std::size_t>(piece.face)];
                probe.start = Line::Start::ENTER;
                probe.face = piece.face;
                probe.st = f.coords(at);
                probe.direction = -1.0 * f.normal();
                ++probes;
                met = base.answer(probe, discard);
                if (met.kind != Answer::Kind::EVENT || static_cast<int>(met.visibility.key) != index) {
                    return false;
                }
            } else {
                probe.start = Line::Start::INSIDE;
                probe.origin = at + r * normal;
                probe.direction = -1.0 * normal;
                ++probes;
                met = base.answer(probe, discard);
                if (met.kind != Answer::Kind::EVENT || static_cast<int>(met.visibility.key) != index ||
                    std::abs(met.distance - r) > formula_constants::PROBE_DISTANCE_MATCH * r) {
                    return false;
                }
            }
            *handle = met.handle;
            return true;
        };
        return try_probe(point, side, reach) || try_probe(point, side, 0.01 * reach) ||
               try_probe(centroid, side, reach) || try_probe(centroid, piece.frame.m, reach);
    }

}  // namespace bolt::detail
