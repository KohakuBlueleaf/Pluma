// What a group of neighbouring events knows of the sky by proof, square by square of its directions, and of a sun
// (docs/implementation/readers.md 7.1, "What neighbours know of the sky").
#pragma once

#include <array>
#include <span>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/front/lamps/blockers.hpp"
#include "bolt/unified/source.hpp"

namespace bolt::front {

    // What a few lines of a group's own found of a source that it sees in part (KnownLamps::learn). EVEN: all agree,
    // and so did those of the tiles beside it. The others ask for more draws: EDGE, some see the source and some do
    // not; BESIDE, a tile beside it has found an edge; FEW, the group has too few events to try.
    enum class Trial { NONE, EVEN, FEW, BESIDE, EDGE };
    inline bool on_edge(Trial t) {
        return t > Trial::EVEN;
    }

    // Of one group. The squares are nodes of KnownSky.
    struct SkyOfGroup {
        // Those seen whole, and those nothing is claimed of, a square and with it whatever is inside. Of all others
        // above the group's plane nothing is seen.
        std::vector<int> whole, open;
        // Whether enough was asked for these to be better to draw by than the sky's own law. If not they are empty.
        bool asked = false;
        // The share of the sky's light, by its own law, that comes from in front of the group's plane.
        Real in_front = 0;
        // Of the sun, where there is one that is asked.
        enum class Sun { PART, WHOLE, HIDDEN } sun = Sun::PART;
        Trial sun_trial = Trial::NONE;
        // The parts of the finer grid, inside `open`, where lines of the group's own and of those around came through,
        // ascending, and the share of the draws each is worth, 1 together.
        struct Found {
            int part = -1;
            Real share = 0;
        };
        std::vector<Found> found;
        // The group's own lines, by part: how many went there, and how many came through.
        struct Looked {
            int part = -1, lines = 0, through = 0;
        };
        std::vector<Looked> looked;
    };

    class KnownSky {
    public:
        // `rows`: of the grid of parts. The carrier must outlive it.
        KnownSky(const Carrier& carrier, int rows);

        // The cell whose broad part is in parts, or -1; and the one whose only other source is a sun, or -1.
        int source() const { return source_; }
        int sun() const { return sun_; }
        // Whether that sun has a disc, of which a point can see a part.
        bool sun_has_disc() const { return sun_has_disc_; }
        const BroadParts& parts() const { return parts_; }
        // The same on a finer grid, on which a group notes where light was found (SkyOfGroup::found).
        const BroadParts& fine() const { return fine_; }

        // A square of the grid: `edges` a convex polygon of directions that holds it; the angle from `middle` to the
        // farthest of them has the sine `reach`. In the world.
        struct Square {
            int rows[2] = {0, 0}, columns[2] = {0, 0};
            std::array<int, 4> inner{-1, -1, -1, -1};
            std::vector<Vec3> edges;
            Vec3 middle{};
            Real reach = 1;
            std::array<Vec3, 3> moment{};
            Real share = 0;

            // Whether all of it lies above the plane across the unit normal n, or in it by the rounding.
            bool above(Vec3 n) const;
        };
        std::size_t squares() const { return squares_.size(); }
        const Square& square(int k) const { return squares_[static_cast<std::size_t>(k)]; }

        // What the group of the polygon `corners` across `normal` knows after `questions` questions at most, those of
        // the squares that may bring most first. `wider`: of a group that holds it, or null.
        SkyOfGroup ask(const Blockers& blockers, std::span<const Vec3> corners, Vec3 normal, int questions,
                       const SkyOfGroup* wider) const;
        // What a square may bring to a surface: its light times the cosine of its middle; one with a corner in front of
        // the surface brings some.
        static Real may_bring(const Square& s, Vec3 normal);
        // One of the parts of a square by its share: `within` is where in the square's own a number falls and goes on
        // within the part; the share is multiplied on `chance`.
        int part_in(const Square& s, Real* within, Real* chance) const;
        bool holds(const Square& s, int part) const {
            const int row = part / parts_.columns, column = part % parts_.columns;
            return row >= s.rows[0] && row < s.rows[1] && column >= s.columns[0] && column < s.columns[1];
        }

    private:
        int build(int r0, int r1, int c0, int c1);
        std::vector<Vec3> edges_of(int r0, int r1, int c0, int c1) const;
        // Of a cone of directions: HIDDEN also where it lies behind the group's plane.
        SkyOfGroup::Sun ask_cone(const Blockers& blockers, std::span<const Vec3> corners, Vec3 normal,
                                 std::span<const Vec3> edges) const;

        int source_ = -1, sun_ = -1;
        bool sun_has_disc_ = false;
        BroadParts parts_, fine_;
        std::vector<Square> squares_;
        std::vector<int> largest_;
        std::vector<Vec3> sun_edges_;
        Placement frame_;
    };

}  // namespace bolt::front
