#include "bolt/geometry/surface_cut.hpp"

#include <algorithm>

namespace bolt {

    bool hold(SurfaceCut& cut, const Polygon& convex) {
        Real from = 0, to = 1;
        for (std::size_t k = 0; k < convex.size(); ++k) {
            const HalfPlane side = left_of(convex[k], convex[(k + 1) % convex.size()]);
            const Real a = side.value(cut.a), b = side.value(cut.b);
            if (a < 0 && b < 0) {
                return false;
            }
            if (a < 0) {
                from = std::max(from, a / (a - b));
            } else if (b < 0) {
                to = std::min(to, a / (a - b));
            }
        }
        if (!(from < to)) {
            return false;
        }
        const Vec2 along = cut.b - cut.a;
        cut = {cut.a + from * along, cut.a + to * along, cut.front};
        return true;
    }

}  // namespace bolt
