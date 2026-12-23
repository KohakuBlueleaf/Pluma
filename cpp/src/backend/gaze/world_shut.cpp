#include "world_shut.hpp"

#include <cmath>
#include <cstddef>
#include <utility>

namespace bolt::gaze {

    namespace {

        // A transfer among the private unknowns, both numbered through all sets.
        struct Way {
            int from, to;
            Colour share;
        };

        // The unknowns that open to the outside or to a loss, a channel: 1, else 0.
        std::vector<char> opened(const std::vector<Way>& ways, const std::vector<std::vector<int>>& into,
                                 std::vector<char> open, Real least, int channel) {
            std::vector<int> next;
            for (std::size_t k = 0; k < open.size(); ++k) {
                if (open[k]) {
                    next.push_back(static_cast<int>(k));
                }
            }
            while (!next.empty()) {
                const auto k = static_cast<std::size_t>(next.back());
                next.pop_back();
                for (const int w : into[k]) {
                    const Way& way = ways[static_cast<std::size_t>(w)];
                    char& there = open[static_cast<std::size_t>(way.from)];
                    if (!there && std::fabs(way.share[channel]) > least) {
                        there = 1;
                        next.push_back(way.from);
                    }
                }
            }
            return open;
        }

    }  // namespace

    Colour Shut::of(const std::vector<Colour>& in, const std::vector<std::vector<Colour>>& held) const {
        Colour sum{};
        for (const Taken& t : taken) {
            const std::vector<Colour>& from =
                t.from.kind == SetKind::IN ? in : held[static_cast<std::size_t>(t.from.index)];
            for (std::size_t k = 0; k < t.cols.size(); ++k) {
                sum = sum + t.vals[k] * from[static_cast<std::size_t>(t.cols[k])];
            }
        }
        return sum;
    }

    Shut shut_in(FieldPart* part, Real least) {
        Shut out;
        // By private set, unknown and channel: 0 where light can neither leave the cell nor be absorbed any more,
        // else 1.
        std::vector<std::vector<Colour>> open_to;
        std::vector<int> first;
        int count = 0;
        for (const PrivateSet& s : part->sets) {
            open_to.emplace_back(static_cast<std::size_t>(s.count), Colour{1, 1, 1});
            first.push_back(count);
            count += s.count;
        }
        const auto number = [&](SetId set, int k) { return first[static_cast<std::size_t>(set.index)] + k; };
        std::vector<Way> ways;
        std::vector<Colour> leaves(static_cast<std::size_t>(count)), gives(static_cast<std::size_t>(count));
        for (const Block& b : part->blocks) {
            if (b.from.kind != SetKind::PRIVATE || b.to.kind == SetKind::PRODUCT) {
                continue;
            }
            if (b.format() == BlockFormat::APPLY) {
                return out;  // no values to follow
            }
            const SparseBlock t = triplets_of(b);
            for (std::size_t k = 0; k < t.vals.size(); ++k) {
                const int from = number(b.from, t.cols[k]);
                Colour& all = gives[static_cast<std::size_t>(from)];
                all = all + t.vals[k];
                if (b.to.kind == SetKind::PRIVATE) {
                    ways.push_back({from, number(b.to, t.rows[k]), t.vals[k]});
                } else {
                    Colour& outside = leaves[static_cast<std::size_t>(from)];
                    outside = outside + t.vals[k];
                }
            }
        }
        std::vector<std::vector<int>> into(static_cast<std::size_t>(count));
        for (std::size_t w = 0; w < ways.size(); ++w) {
            into[static_cast<std::size_t>(ways[w].to)].push_back(static_cast<int>(w));
        }
        bool any = false;
        for (int h = 0; h < 3; ++h) {
            std::vector<char> open(static_cast<std::size_t>(count));
            for (std::size_t k = 0; k < open.size(); ++k) {
                open[k] = std::fabs(leaves[k][h]) > least || 1 - gives[k][h] > least;
            }
            open = opened(ways, into, std::move(open), least, h);
            for (std::size_t s = 0; s < open_to.size(); ++s) {
                for (std::size_t k = 0; k < open_to[s].size(); ++k) {
                    if (!open[static_cast<std::size_t>(first[s]) + k]) {
                        Colour& there = open_to[s][k];
                        (h == 0 ? there.x : h == 1 ? there.y : there.z) = 0;
                        any = true;
                    }
                }
            }
        }
        if (!any) {
            return out;
        }
        for (Block& b : part->blocks) {
            if (b.to.kind != SetKind::PRIVATE || b.from.kind == SetKind::PRODUCT || b.format() == BlockFormat::APPLY) {
                continue;
            }
            SparseBlock t = b.format() == BlockFormat::SPARSE ? std::get<SparseBlock>(b.payload) : triplets_of(b);
            Shut::Taken taken{b.from, {}, {}};
            for (std::size_t k = 0; k < t.vals.size(); ++k) {
                const Colour stays =
                    open_to[static_cast<std::size_t>(b.to.index)][static_cast<std::size_t>(t.rows[k])] * t.vals[k];
                if (!(stays.x == t.vals[k].x && stays.y == t.vals[k].y && stays.z == t.vals[k].z)) {
                    taken.cols.push_back(t.cols[k]);
                    taken.vals.push_back(t.vals[k] + Real(-1) * stays);
                    t.vals[k] = stays;
                }
            }
            if (!taken.cols.empty()) {
                b.payload = std::move(t);
                out.taken.push_back(std::move(taken));
            }
        }
        return out;
    }

}  // namespace bolt::gaze
