#include "world_rings.hpp"

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <numeric>
#include <utility>

namespace bolt::gaze {

    namespace {

        Real& channel_of(Colour* c, int h) {
            return h == 0 ? c->x : h == 1 ? c->y : c->z;
        }

        // (I - G)^-1 of a small matrix whose columns sum to less than 1, row by row.
        std::vector<Real> all_rounds(std::vector<Real> g, std::size_t n) {
            std::vector<Real> out(n * n);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    g[i * n + j] = (i == j ? Real(1) : Real(0)) - g[i * n + j];
                }
                out[i * n + i] = 1;
            }
            // (No pivoting: the matrix is dominated by its diagonal, column by column.)
            for (std::size_t p = 0; p < n; ++p) {
                const Real by = 1 / g[p * n + p];
                for (std::size_t j = 0; j < n; ++j) {
                    g[p * n + j] *= by;
                    out[p * n + j] *= by;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    const Real times = i == p ? Real(0) : g[i * n + p];
                    for (std::size_t j = 0; times != 0 && j < n; ++j) {
                        g[i * n + j] -= times * g[p * n + j];
                        out[i * n + j] -= times * out[p * n + j];
                    }
                }
            }
            return out;
        }

        // The share above which no other unknown can get as much of one.
        constexpr Real MORE_THAN_ELSEWHERE = 0.5;

        // Triplets with one transfer for each pair and none that gives nothing, kept by the groups of their columns.
        SparseBlock one_each(const SparseBlock& t, const std::pair<std::vector<int>, int>& groups) {
            std::vector<std::size_t> order(t.vals.size());
            std::iota(order.begin(), order.end(), std::size_t(0));
            std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
                return std::pair(t.cols[a], t.rows[a]) < std::pair(t.cols[b], t.rows[b]);
            });
            std::vector<int> rows, cols;
            std::vector<Colour> vals;
            for (std::size_t k = 0; k < order.size();) {
                const int row = t.rows[order[k]], col = t.cols[order[k]];
                Colour sum{};
                for (; k < order.size() && t.rows[order[k]] == row && t.cols[order[k]] == col; ++k) {
                    sum = sum + t.vals[order[k]];
                }
                if (sum.x != 0 || sum.y != 0 || sum.z != 0) {
                    rows.push_back(row);
                    cols.push_back(col);
                    vals.push_back(sum);
                }
            }
            return make_sparse_block(rows, cols, vals, groups.first, groups.second);
        }

        // Of each unknown of a set its group, and how many groups there are.
        std::pair<std::vector<int>, int> group_of_column(const FieldPart& part, const CellEntries& entries,
                                                         SetId from) {
            std::vector<int> of;
            if (from.kind == SetKind::IN) {
                for (const EntryRef& r : entries.in_ref) {
                    of.push_back(r.piece);
                }
                return {of, static_cast<int>(entries.pieces.size())};
            }
            const PrivateSet& set = part.sets[static_cast<std::size_t>(from.index)];
            const int size = std::max(1, set.group);
            for (int k = 0; k < set.count; ++k) {
                of.push_back(k / size);
            }
            return {of, (set.count + size - 1) / size};
        }

        // The rings of one channel: an unknown gives more than half to one other at most, so its successor is one.
        std::vector<std::vector<int>> rings_of(const std::vector<int>& next) {
            std::vector<std::vector<int>> out;
            std::vector<int> met_from(next.size(), -1);
            for (std::size_t start = 0; start < next.size(); ++start) {
                int k = static_cast<int>(start);
                std::vector<int> path;
                while (k >= 0 && met_from[static_cast<std::size_t>(k)] < 0) {
                    met_from[static_cast<std::size_t>(k)] = static_cast<int>(start);
                    path.push_back(k);
                    k = next[static_cast<std::size_t>(k)];
                }
                if (k >= 0 && met_from[static_cast<std::size_t>(k)] == static_cast<int>(start)) {
                    out.emplace_back(std::find(path.begin(), path.end(), k), path.end());
                }
            }
            return out;
        }

    }  // namespace

    namespace {

        // The rings of one private set.
        void sum_rings_of(int set, FieldPart* part, const CellEntries& entries, std::vector<Ring>* out) {
            const PrivateSet& unknowns = part->sets[static_cast<std::size_t>(set)];
            // The blocks that lead to it, as triplets.
            struct Into {
                Block* block;
                SparseBlock t;
                bool own, changed = false;
            };
            std::vector<Into> into;
            for (Block& b : part->blocks) {
                if (b.to.kind != SetKind::PRIVATE || b.to.index != set || b.from.kind == SetKind::PRODUCT) {
                    continue;
                }
                if (b.format() == BlockFormat::APPLY) {
                    return;  // no values to sum
                }
                into.push_back({&b, triplets_of(b), b.from.kind == SetKind::PRIVATE && b.from.index == set});
            }
            for (int h = 0; h < 3; ++h) {
                std::vector<int> next(static_cast<std::size_t>(unknowns.count), -1);
                for (const Into& b : into) {
                    for (std::size_t k = 0; b.own && k < b.t.vals.size(); ++k) {
                        if (b.t.vals[k][h] > MORE_THAN_ELSEWHERE) {
                            next[static_cast<std::size_t>(b.t.cols[k])] = b.t.rows[k];
                        }
                    }
                }
                const std::vector<std::vector<int>> found = rings_of(next);
                std::vector<Ring> rings;
                std::vector<std::vector<Real>> gives;  // of a ring, row by row, what the i-th gets of the j-th at once
                std::vector<std::pair<int, int>> place(next.size(), {-1, -1});  // the ring, and the place in it
                for (const std::vector<int>& ring : found) {
                    for (std::size_t i = 0; i < ring.size(); ++i) {
                        place[static_cast<std::size_t>(ring[i])] = {static_cast<int>(rings.size()),
                                                                    static_cast<int>(i)};
                    }
                    rings.push_back({set, h, ring, {}});
                    gives.emplace_back(ring.size() * ring.size());
                }
                // What a ring gives to itself is taken out of the blocks...
                for (Into& b : into) {
                    for (std::size_t k = 0; b.own && k < b.t.vals.size(); ++k) {
                        const auto [to, i] = place[static_cast<std::size_t>(b.t.rows[k])];
                        const auto [from, j] = place[static_cast<std::size_t>(b.t.cols[k])];
                        if (to >= 0 && to == from) {
                            const std::size_t n = rings[static_cast<std::size_t>(to)].unknowns.size();
                            gives[static_cast<std::size_t>(to)]
                                 [static_cast<std::size_t>(i) * n + static_cast<std::size_t>(j)] += b.t.vals[k][h];
                            channel_of(&b.t.vals[k], h) = 0;
                        }
                    }
                }
                for (std::size_t r = 0; r < rings.size(); ++r) {
                    rings[r].sums = all_rounds(gives[r], rings[r].unknowns.size());
                }
                // ... and all its rounds are put into what leads to it: a row of the sum is made of the ring's rows.
                for (Into& b : into) {
                    const std::size_t given = b.t.vals.size();
                    for (std::size_t k = 0; k < given; ++k) {
                        const auto [r, j] = place[static_cast<std::size_t>(b.t.rows[k])];
                        const Real value = b.t.vals[k][h];
                        if (r < 0 || value == 0) {
                            continue;
                        }
                        b.changed = true;
                        channel_of(&b.t.vals[k], h) = 0;
                        const Ring& ring = rings[static_cast<std::size_t>(r)];
                        const std::size_t n = ring.unknowns.size();
                        for (std::size_t i = 0; i < n; ++i) {
                            Colour sum{};
                            channel_of(&sum, h) = ring.sums[i * n + static_cast<std::size_t>(j)] * value;
                            b.t.rows.push_back(ring.unknowns[i]);
                            b.t.cols.push_back(b.t.cols[k]);
                            b.t.vals.push_back(sum);
                        }
                    }
                }
                std::move(rings.begin(), rings.end(), std::back_inserter(*out));
            }
            for (const Into& b : into) {
                if (b.changed || (b.own && !out->empty())) {
                    b.block->payload = one_each(b.t, group_of_column(*part, entries, b.block->from));
                }
            }
        }

    }  // namespace

    std::vector<Ring> sum_rings(FieldPart* part, const CellEntries& entries) {
        std::vector<Ring> out;
        for (std::size_t s = 0; s < part->sets.size(); ++s) {
            sum_rings_of(static_cast<int>(s), part, entries, &out);
        }
        return out;
    }

    void sum_rings(const std::vector<Ring>& rings, std::vector<std::vector<Colour>>* laid) {
        for (const Ring& ring : rings) {
            std::vector<Colour>& at = (*laid)[static_cast<std::size_t>(ring.set)];
            const std::size_t n = ring.unknowns.size();
            std::vector<Real> held(n);
            for (std::size_t i = 0; !at.empty() && i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    held[i] += ring.sums[i * n + j] * at[static_cast<std::size_t>(ring.unknowns[j])][ring.channel];
                }
            }
            for (std::size_t i = 0; !at.empty() && i < n; ++i) {
                channel_of(&at[static_cast<std::size_t>(ring.unknowns[i])], ring.channel) = held[i];
            }
        }
    }

    std::vector<std::vector<Colour>> again_in_rings(const std::vector<Ring>& rings,
                                                    const std::vector<std::vector<Colour>>& laid) {
        std::vector<std::vector<Colour>> out;
        for (const std::vector<Colour>& set : laid) {
            out.emplace_back(set.size());
        }
        for (const Ring& ring : rings) {
            const std::vector<Colour>& at = laid[static_cast<std::size_t>(ring.set)];
            const std::size_t n = ring.unknowns.size();
            for (std::size_t i = 0; !at.empty() && i < n; ++i) {
                Colour& to = out[static_cast<std::size_t>(ring.set)][static_cast<std::size_t>(ring.unknowns[i])];
                for (std::size_t j = 0; j < n; ++j) {
                    // (More than half of it goes on at every step, so what comes back is no small rest beside 1.)
                    const Real again = ring.sums[i * n + j] - (i == j ? Real(1) : Real(0));
                    channel_of(&to, ring.channel) +=
                        again * at[static_cast<std::size_t>(ring.unknowns[j])][ring.channel];
                }
            }
        }
        return out;
    }

}  // namespace bolt::gaze
