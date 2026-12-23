// The light that no line of a read can find (docs/read_halves.md 3a): of a source without extent, whose first event
// was a branch (a mirror, a smooth interface: a ray slot with no `line_kernel`), with nothing broad after it. The
// record the full solve and the gaze fill alike, and what a read takes of it.
#pragma once

#include <array>
#include <vector>

#include "bolt/backend/solve/solution.hpp"
#include "bolt/core/colour.hpp"

namespace bolt {

    // Where light comes from, for an event it arrives at, in the world: a place, or a direction (unit, toward the
    // light) where it comes from beyond the scene. The place is the source's, unfolded back along the line: at each
    // turn as far behind the turn as the light had come, along the new direction; a narrow lobe is a new place. That is
    // where all light of one source by flat mirrors comes from. By glass or a curved mirror there is no such place: the
    // entry is then the direction at the point `at` and how it turns from there on (`bent`): `turn`, by axis, takes a
    // step across the light to the change of its slope, as the curvature of a wavefront does.
    struct ArrivalPlace {
        Vec3 from{};
        bool far = false, bent = false;
        Vec3 at{};
        std::array<Vec3, 3> turn{};

        // The direction toward the light from x, of an entry that is not a place.
        Vec3 direction(Vec3 x) const { return bent ? seen_from(x).from : from; }
        // The same light with x for its point: exact for a point and for a line of light, whose curvatures are the
        // inverse distances to them.
        ArrivalPlace seen_from(Vec3 x) const;
        // The irradiance across the beam at x for a strength of one: by the distance to a place, by the curvatures of
        // light that turns (one at `at`), one of light from a direction.
        Real spread(Vec3 x) const;
    };

    // By patch of a side the cell holds by direction squares (Answer::patch), where such light comes from.
    struct ArrivalPlaces {
        // By cell and patch: the first of its places, and one entry more; empty: the cell has none.
        std::vector<std::vector<int>> first;
        std::vector<ArrivalPlace> places;
        // By place: the part of its patch's strength that it has together with those before it, 1 for the last.
        std::vector<Real> up_to;

        // The places [begin, end) of a patch as an event takes them, each with the factor its light is taken with: all,
        // once, where there are no more than `most` (0: always all), else `most` draws by strength from the number `u`.
        // True: they were drawn.
        template <typename Take> bool take(int begin, int end, int most, Real u, const Take& each) const {
            if (most < 1 || end - begin <= most) {
                for (int k = begin; k < end; ++k) {
                    each(k, Real(1));
                }
                return false;
            }
            int k = begin;
            const auto share = [&](int i) {
                const auto at = static_cast<std::size_t>(i);
                return i > begin ? up_to[at] - up_to[at - 1] : up_to[at];
            };
            for (int j = 0; j < most;) {
                while (k + 1 < end &&
                       (static_cast<Real>(j) + u) / static_cast<Real>(most) >= up_to[static_cast<std::size_t>(k)]) {
                    ++k;
                }
                int times = 0;
                while (j < most && (k + 1 == end || (static_cast<Real>(j) + u) / static_cast<Real>(most) <
                                                        up_to[static_cast<std::size_t>(k)])) {
                    ++j;
                    ++times;
                }
                if (share(k) > 0) {
                    each(k, static_cast<Real>(times) / (static_cast<Real>(most) * share(k)));
                }
            }
            return true;
        }
    };

    struct Unfound {
        // By unknown and product, in the form of the solution, before the material: what a row reads.
        FieldSolution field;
        // The places, and by place their strength, so that `spread` times it is the irradiance across the beam, taken
        // as the mean over the patch. No response is in it.
        ArrivalPlaces arrivals;
        std::vector<Colour> strength;
    };

}  // namespace bolt
