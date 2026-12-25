// The groups of a face whose pieces are merged (docs/gaze.md 13), and the shares by which light and demand pass between
// a group and its entries (private to backend/gaze).
#pragma once

#include <vector>

#include "bolt/backend/gaze/demand.hpp"

namespace bolt::gaze {

    // By piece of the cell: the first piece of its group, where blocks of 2^level x 2^level grid cells of the face are
    // merged; itself at level 0. A piece of another face: -1.
    std::vector<int> grouped_pieces(const CellEntries& entries, int face, int level);

    // The level at which a block is the whole of the face.
    int whole_face_level(const CellEntries& entries, int face);

    // The in-entries of one cell that belong to a group of more than one.
    class EntryGroups {
    public:
        struct Member {
            int first = -1, entry = -1;  // the entry the group's row stands under, and one of its entries
            Real share = 0;              // nu_i / nu_G
        };
        EntryGroups() = default;
        // `first`: by in-entry, the first of its group, or -1. `asked`: the demand of the in-entries; one without any
        // takes no part, though its measure counts in nu_G. Null: all take part.
        EntryGroups(const CellEntries& entries, const std::vector<int>& first, const std::vector<Colour>* asked);

        bool empty() const { return members_.empty(); }
        long size() const { return static_cast<long>(members_.size()); }
        // (DEAL): the flux found at the first entry of every group, on its entries. Returns the multiply-adds.
        long deal(std::vector<Colour>* x) const;
        // (GATHER), the transpose: the demand of its entries, at the first entry of every group. (Nothing reads the
        // others.)
        void gather(std::vector<Colour>* w) const;
        // Calls each(entry, share) for the entries of the group whose row stands under `in`; (in, 1) where it is an
        // entry by itself.
        template <class Each> void over(int in, Each&& each) const {
            auto at = begin_of(in);
            if (at == members_.end() && !is_first(in)) {
                each(in, Real(1));
            }
            for (; at != members_.end() && at->first == in; ++at) {
                each(at->entry, at->share);
            }
        }

    private:
        std::vector<Member>::const_iterator begin_of(int first) const;
        bool is_first(int in) const { return !first_.empty() && first_[static_cast<std::size_t>(in)] == in; }

        std::vector<int> first_;
        std::vector<Member> members_;  // by group
    };

    // The groups of a cell in the solve, of the entries that hold demand.
    EntryGroups groups_of(const Region& region, int cell, const CellEntries& entries);

}  // namespace bolt::gaze
