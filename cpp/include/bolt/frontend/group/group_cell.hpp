// The kind of cell `group` (docs/cells.md, "The group"): many cells that lie in one box, answering as one. Its answer
// to a line has two parts that are never mixed: what goes straight through, a share tau of the line, and what met
// something inside, by a table from in-entries to out-entries.
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "bolt/unified/unified_cell.hpp"

namespace bolt {

    struct Scene;

    // The counts of a group: there is no default.
    struct GroupCounts {
        // The table: n positions on the longest side of a face, K x K direction squares.
        int n = 0, K = 0;
        // tau: `places` positions on the longest side and `directions` x `directions` squares, multiples of n and K.
        int places = 0, directions = 0;
        // The lines that each number of tau is counted from; the table is made of the same lines.
        int lines = 0;
        // A line that has met this many events inside is cut.
        int max_events = 0;
        std::uint64_t stream = 0;
        // Of the lines that met something one in so many goes on after it; of one in-entry, or of one stretch of a
        // lamp's lines, they are drawn together and carry on what all brought there. 1: all.
        int one_in = 1;
    };

    // Where the lines of a group went, as shares of even light that arrives (the mean over the channels), and what
    // making it cost.
    struct GroupMade {
        Real straight = 0, scattered = 0, absorbed = 0, cut = 0;
        // Of a column of the table, which takes the lines both ways: the largest sum with tau; and that of a column's
        // own lines, one way (the mean over the channels), which is 1 at most.
        Real largest_column = 0, largest_own = 0;
        // Of what the lamps inside emit (a flux, the mean over the channels): all of it, what leaves the box having met
        // nothing, what leaves it after an event, what is absorbed inside, and what was cut.
        Real sent = 0, sent_straight = 0, sent_scattered = 0, sent_absorbed = 0, sent_cut = 0;
        long lines = 0, answers = 0;
        Real seconds = 0;
    };

    // The group of `members`, which lie in the axis-parallel box [lo, hi]; they are not needed after it. With lamps
    // among them it is a source itself. Throws std::invalid_argument for a member whose source sends no lines, and for
    // counts that are not as above.
    UnifiedCell group_cell(std::vector<UnifiedCell> members, Vec3 lo, Vec3 hi, const GroupCounts& counts,
                           GroupMade* made);

    // The groups made so far, so that one that is another moved takes the other's lines for its own (docs/cells.md).
    struct AlikeGroups {
        struct State;
        AlikeGroups();
        ~AlikeGroups();
        std::unique_ptr<State> state;
    };

    // The same of members that stay where they are; its lines are sent when it is first asked anything but its
    // geometry. `made`: what they found. `alike`, if not null: those whose lines may stand for its own.
    UnifiedCell group_when_asked(std::vector<const UnifiedCell*> members, Vec3 lo, Vec3 hi, const GroupCounts& counts,
                                 std::function<GroupMade()>* made, AlikeGroups* alike);

    // Puts the groups of the scene's set `set` in the place of their cells: `cells` are the scene's, by region, and
    // after them any others, which stay. A group's box is that of its regions. Returns what was made. Throws
    // std::invalid_argument where the scene has no such set, a group has no region, a region is in two of them, or
    // another cell reaches into the box.
    std::vector<GroupMade> close_groups(const Scene& scene, const std::string& set, const GroupCounts& counts,
                                        std::vector<UnifiedCell>* cells);

}  // namespace bolt
