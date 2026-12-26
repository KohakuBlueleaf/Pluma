#include "bolt/backend/gaze/transposed.hpp"

#include <algorithm>
#include <stdexcept>

#include "bolt/core/for_all.hpp"

namespace bolt::gaze {

    namespace {

        // The least number of values that is worth handing to another thread.
        constexpr std::size_t WORTH = 1 << 14;

        // A table kept by group is shared among the threads that are free: a group has its columns to itself, so every
        // sum runs in the same order whoever adds it up.
        long add(const SparseBlock& block, const std::vector<Colour>& from, std::vector<Colour>* to) {
            const auto over = [&](std::size_t begin, std::size_t end) {
                for (std::size_t k = begin; k < end; ++k) {
                    Colour& t = to->at(static_cast<std::size_t>(block.cols[k]));
                    t = t + block.vals[k] * from.at(static_cast<std::size_t>(block.rows[k]));
                }
            };
            const std::size_t count = block.vals.size(), shares = count / WORTH;
            if (shares < 2 || block.group_begin.empty()) {
                over(0, count);
                return static_cast<long>(count);
            }
            // The first value of the group in which the share k begins.
            const auto begin_of = [&](std::size_t k) {
                return static_cast<std::size_t>(*std::lower_bound(block.group_begin.begin(), block.group_begin.end(),
                                                                  static_cast<int>(count / shares * k)));
            };
            for_all(shares, 1, [&](std::size_t k) { over(begin_of(k), k + 1 < shares ? begin_of(k + 1) : count); });
            return static_cast<long>(count);
        }

        long add(const DenseGroup& group, const std::vector<Colour>& from, std::vector<Colour>* to) {
            const std::size_t width = group.cols.size();
            for (std::size_t i = 0; i < group.rows.size(); ++i) {
                const Colour w = from.at(static_cast<std::size_t>(group.rows[i]));
                for (std::size_t j = 0; j < width; ++j) {
                    Colour& t = to->at(static_cast<std::size_t>(group.cols[j]));
                    t = t + group.values[i * width + j] * w;
                }
            }
            return static_cast<long>(group.values.size());
        }

        long add(const LowRankGroup& group, const std::vector<Colour>& from, std::vector<Colour>* to) {
            const auto rank = static_cast<std::size_t>(group.rank);
            std::vector<Colour> middle(rank);
            for (std::size_t i = 0; i < group.rows.size(); ++i) {
                const Colour w = from.at(static_cast<std::size_t>(group.rows[i]));
                for (std::size_t r = 0; r < rank; ++r) {
                    middle[r] = middle[r] + group.left[i * rank + r] * w;
                }
            }
            for (std::size_t j = 0; j < group.cols.size(); ++j) {
                Colour& t = to->at(static_cast<std::size_t>(group.cols[j]));
                for (std::size_t r = 0; r < rank; ++r) {
                    t = t + group.right[j * rank + r] * middle[r];
                }
            }
            return static_cast<long>(group.left.size() + group.right.size());
        }

        long add(const Block& block, const std::vector<Colour>& from, std::vector<Colour>* to) {
            long done = 0;
            switch (block.format()) {
                case BlockFormat::SPARSE:
                    return add(std::get<SparseBlock>(block.payload), from, to);
                case BlockFormat::DENSE:
                    for (const DenseGroup& group : std::get<DenseBlock>(block.payload).groups) {
                        done += add(group, from, to);
                    }
                    return done;
                case BlockFormat::LOW_RANK:
                    for (const LowRankGroup& group : std::get<LowRankBlock>(block.payload).groups) {
                        done += add(group, from, to);
                    }
                    for (const DenseGroup& group : std::get<LowRankBlock>(block.payload).dense) {
                        done += add(group, from, to);
                    }
                    return done;
                case BlockFormat::APPLY:
                    break;
            }
            throw std::invalid_argument("gaze: a block in the APPLY format has no transpose");
        }

        bool is_zero(const std::vector<Colour>& part) {
            return std::all_of(part.begin(), part.end(),
                               [](const Colour& c) { return c.x == 0 && c.y == 0 && c.z == 0; });
        }

    }  // namespace

    CellDemand no_demand(const Asset& asset) {
        CellDemand none;
        none.in.resize(static_cast<std::size_t>(asset.entries.in_count()));
        none.out.resize(static_cast<std::size_t>(asset.entries.out_count()));
        none.through.resize(none.out.size());
        for (const PrivateSet& set : asset.broad.sets) {
            none.sets.emplace_back(static_cast<std::size_t>(set.count));
        }
        return none;
    }

    long add_transposed(const Asset& asset, const CellDemand& from, CellDemand* to) {
        long done = 0;
        for (const Block& block : asset.broad.blocks) {
            const auto set = [](const SetId& id) { return static_cast<std::size_t>(id.index); };
            if (block.from.kind == SetKind::PRODUCT || block.to.kind == SetKind::PRODUCT) {
                continue;
            }
            if (block.from.kind == SetKind::OUT || block.to.kind == SetKind::IN) {
                throw std::invalid_argument("gaze: a block goes from the in-entries or a private set to the "
                                            "out-entries or a private set");
            }
            const std::vector<Colour>& on_rows = block.to.kind == SetKind::OUT ? from.out : from.sets.at(set(block.to));
            if (is_zero(on_rows)) {
                continue;
            }
            std::vector<Colour>& on_columns = block.from.kind == SetKind::IN ? to->in : to->sets.at(set(block.from));
            done += add(block, on_rows, &on_columns);
        }
        return is_zero(from.through) ? done : done + add(asset.through, from.through, &to->in);
    }

}  // namespace bolt::gaze
