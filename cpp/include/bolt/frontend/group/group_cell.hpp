// The kind of cell `group` (docs/cells.md, "The group"): many cells that lie in one box, answering as one. Its answer
// to a line has two parts that are never mixed: what goes straight through, a share tau of the line, and what met
// something inside, by a table from in-entries to out-entries.
#pragma once

#include <cstdint>
#include <functional>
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
    };

    // Where the lines of a group went, as shares of even light that arrives (the mean over the channels), and what
    // making it cost.
    struct GroupMade {
        Real straight = 0, scattered = 0, absorbed = 0, cut = 0;
        // Of a column of the table, which takes the lines both ways: the largest sum with tau.
        Real largest_column = 0;
        long lines = 0, answers = 0;
        Real seconds = 0;
    };

    // The group of `members`, which lie in the axis-parallel box [lo, hi]; they are not needed after it. Throws
    // std::invalid_argument for a member with a source, and for counts that are not as above.
    UnifiedCell group_cell(std::vector<UnifiedCell> members, Vec3 lo, Vec3 hi, const GroupCounts& counts,
                           GroupMade* made);

    // The same of members that stay where they are; its lines are sent when it is first asked anything but its
    // geometry. `made`: what they found.
    UnifiedCell group_when_asked(std::vector<const UnifiedCell*> members, Vec3 lo, Vec3 hi, const GroupCounts& counts,
                                 std::function<GroupMade()>* made);

    // Puts the groups of the scene's set `set` in the place of their cells: `cells` are the scene's, by region, and
    // after them any others, which stay. A group's box is that of its regions. Returns what was made. Throws
    // std::invalid_argument where the scene has no such set, a group has no region, a region is in two of them, or
    // another cell reaches into the box.
    std::vector<GroupMade> close_groups(const Scene& scene, const std::string& set, const GroupCounts& counts,
                                        std::vector<UnifiedCell>* cells);

}  // namespace bolt
