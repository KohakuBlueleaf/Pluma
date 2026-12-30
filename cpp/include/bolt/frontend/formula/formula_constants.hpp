// The numbers of the formula kind's balance and of its own tests, in ONE place, each with the
// sentence that says what it guards. None is a length or a count of the scene; none is tuned to a
// picture.
#pragma once

#include "bolt/core/real.hpp"

namespace bolt {

    namespace formula_constants {

        // THE BALANCE of a part of a cell's tables (docs/implementation/unified_cell.md 5.5). A round that lowers the
        // part's loss by no more than this share of its measure is the last: a tenth of the loss that a cell may have
        // before it asks for more lines (LOSS_SHARE_DEFAULT), so that what a further round could bring back is small
        // beside what is let pass.
        constexpr Real ROUND_GAIN = 1e-4;

        // The inner solution of Newton's step ends when its error is this share of what it was: the next round has
        // another system, and a closer solution would be spent on one that is soon left.
        constexpr Real NEWTON_INNER = 0.2;

        // How often at the most each element of a part may go over to the side it has less weight with: the sides
        // decide how fast the turns go and nothing else.
        constexpr int CUT_PASSES = 10;

        // A cell of which the balance refuses more than this share of its measure asks for more lines (the programs'
        // key `bloss`), so often at the most (`bmore`): the refused part is light the cell only ever loses.
        constexpr Real LOSS_SHARE_DEFAULT = 1e-3;
        constexpr int LOSS_ROUNDS_DEFAULT = 1;
        // The elements that lose the most and hold this part of the cell's loss together get them, for the loss lies in
        // few of them (docs/implementation/unified_cell.md 5.5: what it keeps and what it costs).
        constexpr Real LOSS_HELD = 0.9;
        // The turns of a balance after which elements may still ask for more lines: enough to see that a cell loses.
        constexpr int LOOK_TURNS = 16;

        // A hit nearer than this share of the cell's length (its faces' longest axis) along a line that
        // starts on a surface is that surface itself where the surface is another plane's (a contact at
        // the state's point): the surface's OWN plane is excluded by the geometry (a flat piece is not
        // met again by a line that leaves it), at any distance.
        constexpr Real SELF_HIT = 1e-9;

        // The points of a patch's own at which its texture is read for the reflectance of the patch.
        constexpr int OWN_POINTS = 1024;

        // A solid stands on a point of a patch where it holds the point this share of the patch's size (the root of its
        // area) above the surface.
        constexpr Real COVER_GAP = 1e-3;

        // A direction of the neighbours' spread whose eigenvalue is below this share of the largest
        // carries no slope (the neighbours lie along one line: the spread's smaller axis is rounding).
        constexpr Real SLOPE_EIGENVALUE_FLOOR = 1e-3;

        // How far past a segment's end the solid intervals look for the crossing of the solid's
        // surface the segment ends on, as a share of the segment's length (a segment that ends on
        // the surface of the solid it is inside has that surface as a crossing from behind: the
        // rounding of the end point, no length of the scene).
        constexpr Real SOLID_END_MARGIN = 1e-6;

        // A probe from a point of a piece along its normal meets the piece itself when the distance
        // it finds agrees with the one it was sent for within this share (rounding of the cell's
        // answer for a piece lying in a face).
        constexpr Real PROBE_DISTANCE_MATCH = 1e-3;

        // The measurement counts an element as receiving nothing when its uniform furnace (the
        // share of its measure the other elements send it) is at most this: rounding of the sums, far
        // below any share a line can make.
        constexpr Real ZERO_FURNACE = 1e-9;

        // The tolerance of the kind's own tests of the tables: this many units of the last place of
        // the type for each term added to a sum (the rounding of the sum, nothing else: never a
        // picture's tolerance).
        constexpr Real TEST_ULPS_PER_TERM = 8.0;

    }  // namespace formula_constants

}  // namespace bolt
