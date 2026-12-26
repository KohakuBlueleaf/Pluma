#include "bolt/backend/read/front/places/sky_by_places.hpp"
#include <algorithm>
#include <cmath>
#include "../../line_keys.hpp"
#include "place_lattice.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::front {

    namespace {

        // Rows equal in height about the y axis, so that all pieces are equal in solid angle.
        constexpr int ROWS = 16, COLUMNS = 2 * ROWS;
        // The draws of the sky's own law that its brightest part is looked for with.
        constexpr int DRAWS = 1024;

        Vec3 direction_in(int piece, Vec2 at) {
            const Real y = 1 - 2 * (static_cast<Real>(piece / COLUMNS) + at.x) / ROWS;
            const Real angle = 2 * PI * (static_cast<Real>(piece % COLUMNS) + at.y) / COLUMNS;
            const Real s = std::sqrt(std::max(Real(0), 1 - y * y));
            return {s * std::cos(angle), y, s * std::sin(angle)};
        }

        // By some directions, evenly.
        Real brightest_in(const UnifiedCell& empty, int piece) {
            constexpr int SIDE = 4;
            Real most = 0;
            for (int k = 0; k < SIDE * SIDE; ++k) {
                const Vec2 at{(static_cast<Real>(k % SIDE) + Real(0.5)) / SIDE,
                              (static_cast<Real>(k / SIDE) + Real(0.5)) / SIDE};
                most = std::max(most, line_keys::largest(empty.source.sky(direction_in(piece, at))));
            }
            return most;
        }

        // The piece that holds a unit direction.
        int sky_piece(Vec3 d) {
            const int row = std::clamp(static_cast<int>((1 - d.y) / 2 * ROWS), 0, ROWS - 1);
            const Real turn = std::atan2(d.z, d.x) / (2 * PI);
            return row * COLUMNS + std::clamp(static_cast<int>((turn < 0 ? turn + 1 : turn) * COLUMNS), 0, COLUMNS - 1);
        }

    }  // namespace

    bool sky_fits_places(const UnifiedCell& empty, const PlaceCounts& counts) {
        if (!empty.source.sky || !empty.source.toward_broad) {
            return false;
        }
        // (By the sky's own law, which finds what is small and bright.)
        const Real bound = counts.direction_share / 100 * static_cast<Real>(counts.side * counts.side / 2);
        bool shines = false;
        for (int k = 0; k < DRAWS; ++k) {
            const SourceToward to = empty.source.toward_broad({}, line_keys::lattice_point(k, {Real(0.5), Real(0.5)}));
            const Real here = line_keys::largest(to.radiance);
            shines = shines || here > 0;
            if (cosine_share(1) * here > bound * brightest_in(empty, sky_piece(-1.0 * to.normal))) {
                return false;
            }
        }
        return shines;
    }

}  // namespace bolt::front
