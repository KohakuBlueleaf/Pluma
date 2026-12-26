#include "wave_respond.hpp"

#include <algorithm>
#include <stdexcept>
#include <variant>

#include "bolt/unified/storage.hpp"

namespace bolt::gaze {

    namespace {

        // The columns of each group of a block's from-set: a piece's in-entries, or a private set's
        // consecutive unknowns.
        struct ColumnGroups {
            const std::vector<EntryGroup>* pieces = nullptr;
            int count = 0, size = 1, unknowns = 0;

            int groups() const { return pieces ? static_cast<int>(pieces->size()) : count; }
            bool dark(int g, const std::vector<Colour>& x) const {
                const int first = pieces ? (*pieces)[static_cast<std::size_t>(g)].first : g * size;
                const int end =
                    pieces ? first + (*pieces)[static_cast<std::size_t>(g)].count : std::min(first + size, unknowns);
                return std::all_of(x.begin() + first, x.begin() + end, is_dark);
            }
        };

        long apply_range(const SparseBlock& block, std::size_t begin, std::size_t end, const std::vector<Colour>& x,
                         std::vector<Colour>* y) {
            for (std::size_t k = begin; k < end; ++k) {
                Colour& to = (*y)[static_cast<std::size_t>(block.rows[k])];
                to = to + block.vals[k] * x[static_cast<std::size_t>(block.cols[k])];
            }
            return static_cast<long>(end - begin);
        }

        // y += B x, the groups of columns that hold no light left out where the block is kept by them.
        long apply_sparse(const SparseBlock& block, const ColumnGroups& groups, const std::vector<Colour>& x,
                          std::vector<Colour>* y) {
            if (static_cast<int>(block.group_begin.size()) != groups.groups() + 1) {
                return apply_range(block, 0, block.vals.size(), x, y);
            }
            long done = 0;
            for (int g = 0; g < groups.groups(); ++g) {
                const auto begin = static_cast<std::size_t>(block.group_begin[static_cast<std::size_t>(g)]);
                const auto end = static_cast<std::size_t>(block.group_begin[static_cast<std::size_t>(g) + 1]);
                if (begin < end && !groups.dark(g, x)) {
                    done += apply_range(block, begin, end, x, y);
                }
            }
            return done;
        }

        ColumnGroups groups_of(const Asset& asset, const SetId& from) {
            ColumnGroups groups;
            if (from.kind == SetKind::IN) {
                groups.pieces = &asset.entries.in_group;
            } else {
                const PrivateSet& set = asset.broad.sets.at(static_cast<std::size_t>(from.index));
                groups.size = std::max(1, set.group);
                groups.unknowns = set.count;
                groups.count = (set.count + groups.size - 1) / groups.size;
            }
            return groups;
        }

        long apply(const Asset& asset, const Block& block, const std::vector<Colour>& x, Increment* now) {
            std::vector<Colour>& y =
                block.to.kind == SetKind::OUT ? now->out : now->sets.at(static_cast<std::size_t>(block.to.index));
            if (const auto* sparse = std::get_if<SparseBlock>(&block.payload)) {
                return apply_sparse(*sparse, groups_of(asset, block.from), x, &y);
            }
            apply_block(block, x, y);
            return cost_of(block).multiply_adds;
        }

    }  // namespace

    bool is_dark(const Colour& c) {
        return c.x == 0 && c.y == 0 && c.z == 0;
    }

    bool any_light(const std::vector<Colour>& x) {
        return !std::all_of(x.begin(), x.end(), is_dark);
    }

    void size_to(const Asset& asset, Increment* increment) {
        increment->in.resize(static_cast<std::size_t>(asset.entries.in_count()));
        increment->out.resize(static_cast<std::size_t>(asset.entries.out_count()));
        increment->through.resize(static_cast<std::size_t>(asset.entries.out_count()));
        increment->sets.resize(asset.broad.sets.size());
        for (std::size_t s = 0; s < increment->sets.size(); ++s) {
            increment->sets[s].resize(static_cast<std::size_t>(asset.broad.sets[s].count));
        }
    }

    void clear(Increment* increment) {
        if (!increment->lit) {
            return;
        }
        std::fill(increment->in.begin(), increment->in.end(), Colour{});
        std::fill(increment->out.begin(), increment->out.end(), Colour{});
        std::fill(increment->through.begin(), increment->through.end(), Colour{});
        for (auto& set : increment->sets) {
            std::fill(set.begin(), set.end(), Colour{});
        }
        increment->lit = false;
    }

    void leave_out(const std::vector<char>& closed, std::vector<Colour>* values) {
        for (std::size_t k = 0; k < values->size(); ++k) {
            if (closed[k]) {
                (*values)[k] = Colour{};
            }
        }
    }

    long pass_on(const Asset& asset, const std::vector<Colour>& in, std::vector<Colour>* through) {
        return any_light(in) ? apply_sparse(asset.through, groups_of(asset, {SetKind::IN, 0}), in, through) : 0;
    }

    long respond(const Asset& asset, const Increment& before, Increment* now,
                 const std::vector<std::vector<char>>* closed) {
        long done = 0;
        const bool arrives = any_light(now->in);
        // The private unknowns first: what a wave brings to them leaves the cell in the same wave.
        for (const SetKind to : {SetKind::PRIVATE, SetKind::OUT}) {
            for (std::size_t s = 0; closed && to == SetKind::OUT && s < now->sets.size(); ++s) {
                leave_out((*closed)[s], &now->sets[s]);
            }
            for (const Block& block : asset.broad.blocks) {
                if (block.to.kind != to) {
                    continue;
                }
                if (block.from.kind == SetKind::IN) {
                    done += arrives ? apply(asset, block, now->in, now) : 0;
                } else if (block.from.kind == SetKind::PRIVATE) {
                    const auto set = static_cast<std::size_t>(block.from.index);
                    const auto& sets = to == SetKind::PRIVATE ? before.sets : now->sets;
                    done += set < sets.size() && any_light(sets[set]) ? apply(asset, block, sets[set], now) : 0;
                } else {
                    throw std::logic_error("gaze: a block of a cell starts from its in-entries or a private set");
                }
            }
        }
        return done + pass_on(asset, now->in, &now->through);
    }

}  // namespace bolt::gaze
