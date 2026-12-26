// Points drawn on a bin of an area lamp, where no closed form or certificate gives its light.
#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "visible_bin.hpp"

namespace bolt::light_maps {

    struct AreaPartition {
        struct Fan {
            Triangle3 vertices;
            Real end;
        };
        std::vector<Fan> fan;
        Real area = 0;  // twice physical area until normalized by the bin
        const Triangle3& choose(Real u) const {
            for (const auto& t : fan) {
                if (u * area < t.end) {
                    return t.vertices;
                }
            }
            return fan.back().vertices;
        }
    };

    // The ball contains all vertices of the one omitted cell. It need not
    // be solid. A tangent plane through x certifies only the outside;
    // everything on the ball side remains a general visibility query.
    bool split_support(const Triangle3& bin, Vec3 x, Vec3 centre, Real radius, const std::vector<LitPolygon>& pieces,
                       std::size_t budget, AreaPartition& clear, AreaPartition& rest, ReadStats* stats);

    // For a Lambert pair the density of the unoccluded contribution on the plane is
    // proportional to (n . direction)+ / distance^3. Its integral in projected solid
    // angle is n . moment. Sample that same measure on the surviving polygons; only
    // transmission remains random. Constant transmission then has zero variance.
    struct ProjectedDraw {
        Vec3 point;
        Real measure;
        Real clear;
    };

    // Clip only against planes with a strict gap to the omitted cell. The remaining
    // cone is an outer bound (the ball need not be solid). Use the emitter normal to
    // orient it, independently of the triangle diagonal. Invalid planes do nothing.
    std::vector<Vec3> cone_planes(Vec3 c, Real radius, Real slack, Vec3 axis);

    // A point of the pieces by the measure of ProjectedDraw; none where the measure or the draws fail.
    std::optional<ProjectedDraw> projected_draw(const std::vector<LitPolygon>& pieces, Vec3 x, Vec3 normal,
                                                Vec3 geometric, Vec3 axis, std::uint64_t key, int s, std::size_t k,
                                                std::size_t budget, ReadStats* stats, const std::vector<Vec3>& planes);

    // A rounded zero is not a half-space certificate. Require strict separation
    // at all vertices before dropping an emitter or one side of the receiver.
    bool wholly_positive(const Triangle3& vertices, Vec3 x, Vec3 axis);

    struct AreaPoint {
        Vec3 delta;
        Real relative_pdf;  // area density times triangle area
    };

    // A full-support base for the two integrand candidates. In reciprocal-distance
    // barycentrics the solid angle Jacobian is proportional to 1/|sum u_i t_i|^3,
    // t_i the unit vertex directions. Split across the most opposed pair when
    // its dot product is negative to avoid cancellation along that edge.
    struct AreaBase {
        struct Piece {
            Triangle3 direction;
            Vec3 inverse;
            Real mass;
        };
        Piece pieces[3];
        int count = 0;
        Real total = 0;
    };

    AreaBase area_base(const Triangle3& v);
    AreaPoint area_point(const Triangle3& v, const AreaBase& base, Real pick, Real u, Real t);

}  // namespace bolt::light_maps
