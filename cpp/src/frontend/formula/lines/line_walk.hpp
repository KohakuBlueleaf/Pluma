// The walk along one straight line through a cell: its gaps and its arrivals.
#pragma once

#include <map>
#include <vector>

#include "arrivals.hpp"
#include "bolt/unified/locate.hpp"
#include "content/content.hpp"
#include "content/elements.hpp"
#include "content/gaps.hpp"
#include "content/places.hpp"

namespace bolt::detail::tables {

    // The walk along one line of the family of `previous` (nominal weight `nominal`, the
    // inverse of the family's density there) from the state `previous` at the point q in the
    // direction d (the crossings of the content in order, `start_patch` the patch the line
    // starts on when it starts in a face's surface), booking its gaps, each with its own
    // weight (above); an in-entry's line carries `entering_line` (the law's question at the
    // entry), a state's does not.
    struct StartedLine {
        End start;
        Vec3 q, d;
        Real nominal;
        int start_patch;
        const Line* entering_line;
        bool leaves;  // whether the line leaves the cell, by `exit`
        RayExit exit;
        // The surface the line starts on (a state's line; -1, 0, -1 for an in-entry's).
        int piece, side, patch;
    };

    class LineWalk {
    public:
        LineWalk(const TabledCell& cell, const Elements& elements, const Content& content, const Places& places)
            : cell_(cell), elements_(elements), content_(content), gaps_(cell, places), arrivals_(cell),
              locator_(cell.geometry, cell.entries) {}

        void along(Collector& c, const StartedLine& line, const std::vector<Crossing>& crossings) const;

        // THE TWO-SIDED SURFACE A LINE REACHES AT A FACE: where a line that leaves through a face meets a surface
        // lying in that face that is TWO-SIDED (a transmitting or partly covered one: its back is the inside of the
        // body), the line does not end there (that is a one-sided surface's back, which absorbs: the sink): it
        // crosses the surface, arriving at its back and going on from its front, and leaves through the face. Its
        // piece, or -1.
        int through_piece(const RayExit& exit, Vec3 d) const;

    private:
        // The state that begins the next gap (the far side of the last crossing; the entry at first), with its surface,
        // and what the line is inside of there.
        struct Stand {
            End previous;
            Vec3 previous_point;
            int previous_piece, previous_side, previous_patch;
            bool previous_is_origin = true;
            // How many bodies of opaque matter the line is inside, and of them each.
            int depth = 0;
            std::map<int, int> inside{};
            // The closed solids that transmit (glass): `solid` counts those the line is inside, the
            // region's medium not being there. A line that begins inside one (it enters the cell
            // through a face inside the solid, or starts on its surface going in) meets the solid's
            // BACK first: for a mesh whose first crossing is a back one the line began inside it.
            int solid = 0;
            std::map<int, int> inside_solid{};
        };
        // A crossing of the content: its near side with the patch and the end there, and the event where it was asked
        // for.
        struct Met {
            const Crossing& crossing;
            Vec3 point;
            int near_side, patch_near;
            End near_end;
            const Answer* known;
        };

        void begin_solids(Stand& at, const std::vector<Crossing>& crossings) const;
        // Passes one crossing; false where the line ends there.
        bool cross(Collector& c, const StartedLine& line, const Crossing& cr, bool at_entry, Stand& at) const;
        // Books the gap that ends at a crossing and the arrivals at its two ends.
        void book_gap(Collector& c, const StartedLine& line, const Met& met, const Stand& at) const;
        void leave(Collector& c, const StartedLine& line, const std::vector<Crossing>& crossings,
                   const Stand& at) const;
        // The weight of a gap from x to y: one over the densities of the families that can
        // find it (the line's own, the family at the gap's start when it is not the line's
        // origin, the family at its end).
        Real gap_weight(Collector& c, const StartedLine& line, const Stand& at, const End& end) const;

        const TabledCell& cell_;
        const Elements& elements_;
        const Content& content_;
        const Gaps gaps_;
        const Arrivals arrivals_;
        const EntryLocator locator_;
    };

}  // namespace bolt::detail::tables
