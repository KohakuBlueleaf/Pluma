#include "../formula_state.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/geometry/polygon.hpp"

namespace bolt::detail {

    void FormulaState::footprint_shares(const Line& line, const Answer& a, int p,
                                        std::vector<std::pair<int, Real>>* out) const {
        out->clear();
        const Vec3 u = line.beam_u + a.distance * line.beam_growth_u, v = line.beam_v + a.distance * line.beam_growth_v;
        const Vec3 d = line.direction;
        Vec3 e1 = u - dot(u, d) * d;
        if (!(length(e1) > 0.0)) {
            return;
        }
        e1 = normalize(e1);
        const Vec3 e2 = cross(d, e1);
        const Vec3 corner[4] = {-0.5 * u - 0.5 * v, 0.5 * u - 0.5 * v, 0.5 * u + 0.5 * v, -0.5 * u + 0.5 * v};
        Polygon beam;
        for (const Vec3& c : corner) {
            beam.push_back({dot(c, e1), dot(c, e2)});
        }
        beam = counter_clockwise(beam);
        const Real beam_area = area(beam);
        if (!(beam_area > 0.0)) {
            return;
        }
        const PatchSet& set = *patches;
        std::vector<std::pair<int, Real>> parts;
        Real overlapped = 0.0;
        for (const int r : set.patch(p).row_neighbours) {
            const Patch& R = set.patch(r);
            if (R.uniform != set.patch(p).uniform) {
                continue;
            }
            Real sum = 0.0;
            for (const int fi : R.fragments) {
                const Fragment& f = set.fragments()[static_cast<std::size_t>(fi)];
                if (!(dot(d, static_cast<Real>(R.side) * f.normal) < 0.0)) {
                    continue;  // not facing the line
                }
                Polygon poly;
                for (const Vec3& w : f.poly) {
                    const Vec3 rel = w - a.point;
                    poly.push_back({dot(rel, e1), dot(rel, e2)});
                }
                poly = counter_clockwise(poly);
                if (poly.size() < 3) {
                    continue;
                }
                const Polygon part = intersect_convex(beam, poly);
                if (part.size() >= 3) {
                    sum += area(part);
                }
            }
            if (sum > 0.0) {
                parts.push_back({r, sum});
                overlapped += sum;
            }
        }
        if (parts.empty()) {
            return;
        }
        const Real norm = std::max(overlapped, beam_area);
        Real rest = std::max<Real>(beam_area - overlapped, 0.0) / norm;
        for (const auto& [r, sum] : parts) {
            Real share = sum / norm;
            if (r == p) {
                share += rest;
                rest = 0.0;
            }
            out->push_back({r, share});
        }
        if (rest > 0.0) {
            out->push_back({p, rest});
        }
    }

}  // namespace bolt::detail
