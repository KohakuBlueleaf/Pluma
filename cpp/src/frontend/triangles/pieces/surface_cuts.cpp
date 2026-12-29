#include "bolt/frontend/triangles/pieces/surface_cuts.hpp"

#include <algorithm>
#include <array>
#include <cmath>

#include "bolt/core/numerics.hpp"
#include "bolt/geometry/region.hpp"

namespace bolt {

    namespace {

        // The segment in which a triangle crosses or meets the face's plane; false for a triangle on one side of it,
        // in it, or with only a corner there. A corner nearer than `flat` lies in the plane.
        bool crossing(const std::array<Vec3, 3>& p, const RegionFace& face, Real flat, SurfaceCut* out) {
            std::array<Real, 3> d;
            for (std::size_t k = 0; k < 3; ++k) {
                d[k] = dot(p[k] - face.origin, face.normal);
                if (std::fabs(d[k]) <= flat) {
                    d[k] = 0;
                }
            }
            std::array<Vec3, 3> at;
            std::size_t count = 0;
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t next = (k + 1) % 3;
                if (d[k] == 0) {
                    at[count++] = p[k];
                } else if ((d[k] > 0 && d[next] < 0) || (d[k] < 0 && d[next] > 0)) {
                    at[count++] = p[k] + (d[k] / (d[k] - d[next])) * (p[next] - p[k]);
                }
            }
            if (count != 2) {
                return false;
            }
            const Vec3 normal = cross(p[1] - p[0], p[2] - p[0]);
            const Vec2 laid{dot(normal, normalize(face.eu)), dot(normal, normalize(face.ev))};
            const Real size = std::sqrt(dot(laid, laid));
            if (!(size > 0)) {
                return false;
            }
            const PlaneCoords plane{face.origin, face.eu, face.ev};
            *out = {plane.coords(at[0]), plane.coords(at[1]), (1 / size) * laid};
            return true;
        }

    }  // namespace

    std::vector<std::vector<SurfaceCut>> surface_cuts(const Scene& scene, const std::vector<Piece>& pieces,
                                                      const Region& region) {
        std::vector<int> own;
        for (const Piece& p : pieces) {
            if (!scene.triangles[static_cast<std::size_t>(p.triangle)].two_sided) {
                own.push_back(p.triangle);
            }
        }
        std::sort(own.begin(), own.end());
        own.erase(std::unique(own.begin(), own.end()), own.end());
        std::vector<std::vector<SurfaceCut>> out(static_cast<std::size_t>(region.face_count()));
        for (int f = 0; f < region.face_count(); ++f) {
            const RegionFace face = region.face(f);
            const Polygon within = face_polygon_st(region, f);
            const Real flat = numerics().surface_cut_plane * std::max(length(face.eu), length(face.ev));
            for (const int k : own) {
                SurfaceCut cut;
                if (crossing(scene.triangles[static_cast<std::size_t>(k)].p, face, flat, &cut) && hold(cut, within)) {
                    out[static_cast<std::size_t>(f)].push_back(cut);
                }
            }
        }
        return out;
    }

}  // namespace bolt
