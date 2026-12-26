// The segments between two states that the gaps of a line give, booked for both their ends.
#pragma once

#include <cmath>
#include <vector>

#include "../cell_tables.hpp"
#include "../collector.hpp"
#include "places.hpp"

namespace bolt::detail::tables {

    // Where the two ends of a segment lie and the direction it travels from the first to
    // the second; an end that is a box (or no real state) has no place on its element.
    struct Ends {
        Vec3 pa{}, pb{}, d{};
        bool a_real = true, b_real = true;
    };

    class Gaps {
    public:
        Gaps(const TabledCell& cell, const Places& places)
            : cell_(cell), places_(places), sigma_(cell.patches.sigma()) {}

        // The part of a flight of this length that the medium lets pass.
        Real passed(Real length) const { return std::exp(-sigma_ * length); }

        // The segment from `a` to `b` with the weight w: G[b, a] and the reverse's.
        void add(Collector& c, const End& a, const End& b, Real w, const Ends& ends) const;

        // The medium (9.5): along a gap of length L in free space from `a` to `b`, the flights
        // between its two ends and the boxes it crosses, in closed form (VOL), each added by
        // `add` (so counted for both its ends). t is measured from the gap's start. The
        // boxes the gap crosses are given back in `crossed` (empty without a medium).
        // `in_solid`: the gap lies inside a closed solid that transmits: the region's medium does not
        // exist there (the solid displaces it; its own medium is the law's), so the gap is a flight
        // with no attenuation, no collision and no box.
        void add_flights(Collector& c, const End& a, const End& b, Real w, Vec3 o, Vec3 d, Real length,
                         std::vector<PatchSet::BoxPiece>* crossed, bool in_solid) const;

        // The collided part of a gap of length L as the arrivals the boxes' flights make: the
        // sum over the boxes it crosses of the weights of (VOL)'s pairs a box to the end of the
        // gap (`forward`: w (e^{-sigma (L - t2)} - e^{-sigma (L - t1)})) or the start of the gap
        // to a box, reversed (w (e^{-sigma t1} - e^{-sigma t2})). Where the boxes tile the gap
        // (every point of the free space has a box) either sum is 1 - e^{-sigma L}: with the
        // passed part e^{-sigma L} the arrival at a surface is the line's own weight w. The
        // albedo is not in it: the weight is the pair's measure (geometry, G); what a collision
        // scatters is the box's matrix B = varpi p, applied once to the light the box holds.
        Real collided_share(const std::vector<PatchSet::BoxPiece>& boxes, Real length, bool forward) const;

    private:
        const TabledCell& cell_;
        const Places& places_;
        const Real sigma_;  // the medium's
    };

}  // namespace bolt::detail::tables
