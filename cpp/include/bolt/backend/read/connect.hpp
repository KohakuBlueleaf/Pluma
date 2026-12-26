// The direct light by connection (docs/implementation/read.md 7, 7.1): from an event of a cell
// to a point of a source, the event's kernel, the transmittance of the straight segment
// through every cell it crosses, over the density in the source's measure. The form of
// the carrier's walk, kept apart so that the read can draw a lattice of points.
#pragma once

#include <cstdint>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/stats.hpp"

namespace bolt {

    namespace front {
        class SkySeen;
    }

    class Connector {
    public:
        // Every source cell that has `toward` can be connected to (the solved field holds all the
        // light: the read does not ask which carrier a source's light is in).
        // `seen`: where the sky stands open, for the draws of a broad part; null: by the source's own law alone.
        explicit Connector(const Carrier& carrier, const front::SkySeen* seen = nullptr);

        // The cells that have a source with `toward`, in the order of the carrier.
        const std::vector<int>& sources() const { return sources_; }

        // Which connections give the light of source cell `sources()[k]` that no map holds: `broad` its broad part, by
        // draws of its own; `one` the rest of it, one point a draw. The two never overlap and are together that light.
        // `mapped`: a map holds all of the source but its broad part.
        struct Parts {
            bool broad = false, one = false;
        };
        Parts parts(std::size_t k, bool mapped) const;

        // Both, with one draw of the rest and `sky_draws` of the broad part.
        Colour unmapped(int e, const Answer& a, Vec3 xw, Colour weight, std::uint64_t key, std::size_t k, Vec2 u,
                        bool mapped, int sky_draws, ReadStats* stats) const;

        // The light from the point of source cell `sources()[k]` that its `toward` (`toward_rays` where its broad
        // part has its own draws) gives for u, at the event `a` of cell `e` (world point xw), for a line of weight
        // `weight`: weight x kernel x transmittance x radiance over the density (0 when
        // the connection is not made). `key` keys the choice at an edge.
        // `clear`: it is known that nothing stands in the way, and no line is sent.
        Colour connection(int e, const Answer& a, Vec3 xw, Colour weight, std::uint64_t key, std::size_t k, Vec2 u,
                          ReadStats* stats, bool clear = false) const;

        // The light of the source's BROAD part (`Source::toward_broad`) at the event, per unit weight: the mean of
        // `n` connections toward points of a rank-one lattice shifted by `shift` (a keyed pair in [0,1)^2); n is a
        // power of two from 4 to 256. Half of them go to where the sky was seen to stand open. Counts go to *stats
        // (`broad_draws`, `broad_walks`, `broad_blocked`).
        Colour broad(int e, const Answer& a, Vec3 xw, Colour weight, std::uint64_t key, std::size_t k, Vec2 shift,
                     int n, ReadStats* stats) const;

        // The continuous ray slots' direct response to a source no continuation can hit.
        // Per unit event weight. The field kernel is owned by the row, map or connection.
        Colour discrete_slots(int e, const Answer& a, Vec3 xw, std::uint64_t key, std::size_t k, Vec2 u,
                              ReadStats* stats) const;

        // The connection to the point `t` of the source of cell `s`, as its `toward` or `toward_broad` gives one
        // (density, point, radiance).
        Colour connect_to(int e, const Answer& a, Vec3 xw, Colour weight, std::uint64_t key, int s,
                          const SourceToward& t, ReadStats* stats, bool clear = false) const;

    private:
        const Carrier& carrier_;
        const front::SkySeen* seen_;
        std::vector<int> sources_;
    };

}  // namespace bolt
