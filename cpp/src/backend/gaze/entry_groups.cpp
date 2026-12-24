#include "entry_groups.hpp"

#include <algorithm>
#include <map>
#include <numeric>
#include <tuple>

namespace bolt::gaze {

    std::vector<int> grouped_pieces(const CellEntries& entries, int face, int level) {
        std::vector<int> first(entries.pieces.size(), -1);
        for (std::size_t p = 0; p < first.size(); ++p) {
            first[p] = entries.pieces[p].face == face ? static_cast<int>(p) : -1;
        }
        if (level == 0) {
            return first;
        }
        // The pieces of a block that hang together: each points to a lower one of its group, the lowest to itself.
        const auto root = [&first](int p) {
            while (first[static_cast<std::size_t>(p)] != p) {
                p = first[static_cast<std::size_t>(p)];
            }
            return p;
        };
        const auto block = [&](int p) {
            const EntryPiece& piece = entries.pieces[static_cast<std::size_t>(p)];
            return std::pair(piece.iu >> level, piece.iv >> level);
        };
        for (std::size_t p = 0; p < first.size(); ++p) {
            if (first[p] < 0) {
                continue;
            }
            const int piece = static_cast<int>(p);
            for (const EntryNeighbour& n : entries.neighbours[p]) {
                if (first[static_cast<std::size_t>(n.piece)] >= 0 && block(piece) == block(n.piece)) {
                    const int a = root(piece), b = root(n.piece);
                    first[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
                }
            }
        }
        for (std::size_t p = 0; p < first.size(); ++p) {
            first[p] = first[p] < 0 ? -1 : root(static_cast<int>(p));
        }
        return first;
    }

    int whole_face_level(const CellEntries& entries, int face) {
        int most = 0, level = 0;
        for (const EntryPiece& piece : entries.pieces) {
            most = piece.face == face ? std::max({most, piece.iu, piece.iv}) : most;
        }
        while (most >> level > 0) {
            ++level;
        }
        return level;
    }

    EntryGroups::EntryGroups(const CellEntries& entries, const std::vector<int>& first,
                             const std::vector<Colour>* asked)
        : first_(first) {
        std::map<int, Real> whole;
        for (std::size_t i = 0; i < first.size(); ++i) {
            if (first[i] >= 0) {
                whole[first[i]] += entries.in_measure[i];
            }
        }
        for (std::size_t i = 0; i < first.size(); ++i) {
            const auto held = [&] {
                const Colour& w = (*asked)[i];
                return w.x > 0 || w.y > 0 || w.z > 0;
            };
            if (first[i] >= 0 && (asked == nullptr || held())) {
                members_.push_back({first[i], static_cast<int>(i), entries.in_measure[i] / whole.at(first[i])});
            }
        }
        std::sort(members_.begin(), members_.end(), [](const Member& a, const Member& b) {
            return std::tie(a.first, a.entry) < std::tie(b.first, b.entry);
        });
    }

    std::vector<EntryGroups::Member>::const_iterator EntryGroups::begin_of(int first) const {
        const auto at = std::lower_bound(members_.begin(), members_.end(), first,
                                         [](const Member& m, int f) { return m.first < f; });
        return at != members_.end() && at->first == first ? at : members_.end();
    }

    long EntryGroups::deal(std::vector<Colour>* x) const {
        long done = 0;
        for (std::size_t k = 0; k < members_.size();) {
            const int first = members_[k].first;
            Colour& at = (*x)[static_cast<std::size_t>(first)];
            const Colour flux = at;
            at = {};
            for (; k < members_.size() && members_[k].first == first; ++k) {
                if (flux.x > 0 || flux.y > 0 || flux.z > 0) {
                    Colour& to = (*x)[static_cast<std::size_t>(members_[k].entry)];
                    to = to + members_[k].share * flux;
                    ++done;
                }
            }
        }
        return done;
    }

    void EntryGroups::gather(std::vector<Colour>* w) const {
        for (std::size_t k = 0; k < members_.size();) {
            const int first = members_[k].first;
            Colour sum{};
            for (; k < members_.size() && members_[k].first == first; ++k) {
                sum = sum + members_[k].share * (*w)[static_cast<std::size_t>(members_[k].entry)];
            }
            (*w)[static_cast<std::size_t>(first)] = sum;
        }
    }

    EntryGroups groups_of(const Region& region, int cell, const CellEntries& entries) {
        const auto merged = region.first_of_group.find(cell);
        const auto demand = region.demand.find(cell);
        if (merged == region.first_of_group.end() || demand == region.demand.end()) {
            return {};
        }
        return {entries, merged->second, &demand->second.in};
    }

    Port Region::row_of(Port in) const {
        const auto found = first_of_group.find(in.cell);
        const int first = found == first_of_group.end() ? -1 : found->second.at(static_cast<std::size_t>(in.entry));
        return first < 0 ? in : Port{in.cell, first};
    }

    bool Region::merged(Port in) const {
        const auto found = first_of_group.find(in.cell);
        return found != first_of_group.end() && found->second.at(static_cast<std::size_t>(in.entry)) >= 0;
    }

    const Relation* Region::relation_of(Port in) const {
        const auto found = relations.find(row_of(in));
        return found == relations.end() ? nullptr : &found->second;
    }

}  // namespace bolt::gaze
