#include "met_lamps.hpp"

#include <algorithm>
#include <bit>
#include <type_traits>
#include <unordered_set>
#include <utility>

#include "bolt/core/keyed.hpp"
#include "../../in_parallel.hpp"

namespace bolt::gaze {

    namespace {

        // The entries of a cell whose relations are one task.
        constexpr int BLOCK = 256;

        // The bits of a real, of 0 the same whatever its sign.
        std::uint64_t bits_of(Real r) {
            using Word = std::conditional_t<sizeof(Real) == sizeof(std::uint32_t), std::uint32_t, std::uint64_t>;
            return std::bit_cast<Word>(r + Real(0));
        }

        std::uint64_t key_of(const SourceIndex::Branch& b) {
            std::uint64_t key = mix64(static_cast<std::uint64_t>(b.lamps));
            for (int a = 0; a < 3; ++a) {
                key = mix64(key ^ bits_of(b.lo[a]));
                key = mix64(key ^ bits_of(b.hi[a]));
            }
            return key;
        }

    }  // namespace

    std::set<int> met_lamps(const SourceIndex& index, const Region& region, const std::vector<LitFace>& faces) {
        // The relations of BLOCK entries of one cell each, found without a walk along all of them.
        struct Rows {
            std::map<Port, Relation>::const_iterator first, end;
        };
        std::vector<Rows> rows;
        for (auto at = region.relations.begin(); at != region.relations.end();) {
            const Port in = at->first;
            const auto end = region.relations.lower_bound({in.cell, in.entry + BLOCK});
            rows.push_back({at, end});
            at = end;
        }
        std::vector<std::unordered_set<int>> found(rows.size() + faces.size());
        in_parallel(rows.size(), [&](std::size_t n) {
            std::unordered_set<int>& cells = found[n];
            // (What an entry sees of one cell comes together.)
            int last = -1;
            for (auto at = rows[n].first; at != rows[n].end; ++at) {
                for (const Seen& s : at->second.seen) {
                    if (s.out.cell != last) {
                        last = s.out.cell;
                        cells.insert(last);
                    }
                }
                for (const LineEnd& end : at->second.ends) {
                    cells.insert(end.cell);
                }
                for (const EmissionMet& met : at->second.emitted) {
                    cells.insert(met.cell);
                }
            }
            std::erase_if(cells, [&](int c) { return !index.holds(c); });
        });
        in_parallel(faces.size(), [&](std::size_t n) {
            const std::set<int>* last = nullptr;
            for (const LitPiece& piece : faces[n].pieces) {
                if (last == nullptr || *last != piece.near) {
                    found[rows.size() + n].insert(piece.near.begin(), piece.near.end());
                }
                last = &piece.near;
            }
        });
        std::set<int> met;
        for (const std::unordered_set<int>& cells : found) {
            met.insert(cells.begin(), cells.end());
        }
        return met;
    }

    MetTree::MetTree(const SourceIndex& index, const std::set<int>& met) {
        std::unordered_set<int> marked;
        for (const int cell : met) {
            for (int id = index.branch_of(cell); id >= 0 && marked.insert(id).second; id = index.branch_above(id)) {
            }
        }
        const auto take = [&](const auto& self, int id) -> int {
            if (id < 0 || marked.count(id) == 0) {
                return -1;
            }
            SourceIndex::Branch here = index.branch(id);
            if (here.left >= 0) {
                here.left = self(self, here.left);
                here.right = self(self, here.right);
                if (here.left < 0) {
                    std::swap(here.left, here.right);
                }
            } else {
                lamps_.push_back(static_cast<int>(branches_.size()));
            }
            branches_.push_back(here);
            keys_.push_back(key_of(here));
            return static_cast<int>(branches_.size()) - 1;
        };
        root_ = take(take, index.root());
    }

}  // namespace bolt::gaze
