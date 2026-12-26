// The shadows that a receiver's own opaque triangles cast on it in the footprint of a sky's beam
// (docs/implementation/read.md 7.2, local shadows).
#pragma once

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>
#include <algorithm>

#include "bolt/backend/pencil/pencil.hpp"
#include "bolt/backend/read/own_shadow_counts.hpp"
#include "bolt/unified/unified_cell.hpp"

namespace bolt {

    // The receiver's opaque triangles about one event, as the local shadows of its beams need them (7.2): made
    // once for the event and read by all its beams. A plain value owned by the call that asks (the direct term).
    struct EventShadows {
        // A triangle relative to the event's point, the unnormalised normals of its three edges and whether the
        // point lies on the side its winding faces.
        struct Triangle {
            Vec3 a, b, c, ab, bc, ca;
            bool positive;
        };
        bool made = false;
        std::vector<Triangle> triangles;
        // Whether no triangle that makes a cone rises above the plane of the point (7.2), and whether that is
        // known yet: made once for the event, by the first of its beams that needs it.
        bool support_tested = false, support_clear = false;
    };

    namespace light_maps {

        // The first recorded surface from the sky can hide an entire second layer
        // in the receiving cell. Project that layer from the receiver itself. In
        // coordinates (u,v,1) a direction is L + u*U + v*V; a triangle subtends
        // three linear half spaces in these coordinates, at any positive depth.
        // What does not depend on the beam (the triangles relative to the point, the normals of their edges)
        // is made once for the event, by the first beam that asks.
        using SkyCone = std::array<Vec3, 4>;

        // The side of the mask of the footprint's directions (7.2): a row is one word of 16 bits, so that a
        // cone's interval in a row is made by two shifts and the mask is 16 words, 32 bytes.
        constexpr int MASK_SIDE = 16;

        // The footprint's directions as MASK_SIDE x MASK_SIDE samples at the centres of the squares, and the
        // samples that the cones put into it have taken: a cone is put in as it is made, none is kept.
        struct ShadowMask {
            std::array<std::uint16_t, MASK_SIDE> rows{};
            long long cones = 0;

            // The cone's half spaces `p.x u + p.y v + p.z > 0` leave one interval of columns in the row of
            // height v; the cone's samples are the intervals' union over the rows.
            void add(const SkyCone& cone, OwnShadowCounts& counts) {
                ++cones;
                for (int row = 0; row < MASK_SIDE; ++row) {
                    if (rows[static_cast<std::size_t>(row)] == std::numeric_limits<std::uint16_t>::max()) {
                        continue;
                    }
                    ++counts.mask_rows;
                    const Real v = sample_at(row);
                    int lo = 0, hi = MASK_SIDE;
                    for (const Vec3 p : cone) {
                        const Real q = p.z + v * p.y;
                        if (p.x == 0) {
                            if (q <= 0) {
                                hi = 0;
                            }
                        } else {
                            // The column at which the half space begins (p.x > 0) or ends (p.x < 0).
                            const Real cut =
                                std::clamp((-q / p.x + Real(0.5)) * MASK_SIDE - Real(0.5), Real(-1), Real(MASK_SIDE));
                            if (p.x > 0) {
                                lo = std::max(lo, static_cast<int>(std::floor(cut)) + 1);
                            } else {
                                hi = std::min(hi, static_cast<int>(std::ceil(cut)));
                            }
                        }
                        if (lo >= hi) {
                            break;
                        }
                    }
                    if (hi > lo) {
                        rows[static_cast<std::size_t>(row)] |= static_cast<std::uint16_t>((1u << hi) - (1u << lo));
                    }
                }
            }

            // The coordinate in [-1/2, 1/2] of the centre of row or column i.
            static Real sample_at(int i) { return (Real(i) + Real(0.5)) / MASK_SIDE - Real(0.5); }
        };

        // The cones of the receiver's triangles for the beam of the footprint L + u U + v V, put into the mask.
        void local_shadows(const UnifiedCell& cell, const PencilView& pv, const Answer& event, Real width,
                           EventShadows& shadows, ShadowMask& mask, OwnShadowCounts& counts);

    }  // namespace light_maps

}  // namespace bolt
