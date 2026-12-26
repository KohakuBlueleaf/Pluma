#include "calibration.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <tuple>
#include <vector>

#include "bolt/core/for_all.hpp"
#include "transport.hpp"

namespace bolt {

    namespace {

        bool nonnegative(Colour a) {
            return a.x >= 0 && a.y >= 0 && a.z >= 0 && std::isfinite(std::max({a.x, a.y, a.z}));
        }

    }  // namespace

    void BroadNode::add(Real a, const Colour& continuation, const Colour& field) {
        mass_ += a;
        mass2_ += a * a;
        for (int i = 0; i < 3; ++i) {
            field_[i] += a * field[i];
            const Real d = a * (continuation[i] - field[i]);
            difference_[i] += d;
            square_[i] += d * d;
        }
    }

    Real BroadNode::response(int i) const {
        if (open_) {
            return 0;
        }
        // A single independent sample cannot estimate a shared bias. Use the residual second moment to shrink noisy
        // observations to zero.
        Real power = 0, noise = 0;
        for (int c = 0; c < 3; ++c) {
            const Real d = difference_[c].value();
            power += d * d;
            noise += square_[c].value();
        }
        const Real mass = mass_.value();
        const Real trust = power > noise && mass * mass > mass2_.value() ? (power - noise) / power : 0;
        const Real field = field_[i].value();
        return field > 0 ? trust * difference_[i].value() / field : 0;
    }

    BroadLayout::BroadLayout(const Carrier& carrier, const std::vector<char>* known)
        : pitch(carrier.count()), barriers(carrier.count()) {
        for (int i = 0; i < carrier.count(); ++i) {
            const auto& cell = carrier.cell(i);
            pitch[i] = node_spacing(cell);
            if ((known == nullptr || (*known)[static_cast<std::size_t>(i)] != 0) && cell.abilities.receiver_barriers &&
                pitch[i] > 0) {
                for (auto& [id, metric] : cell.abilities.receiver_barriers(pitch[i])) {
                    barriers[i].emplace(id, std::move(metric));
                }
            }
        }
    }

    bool BroadNodes::takes(const BroadReceiver& at) const {
        return at.cell >= 0 && at.mass > 0 && std::isfinite(at.mass) && layout_.pitch[at.cell] > 0 &&
               nonnegative(at.continuation);
    }

    template <class F> void BroadNodes::about(const BroadReceiver& at, F&& f) const {
        const auto& maps = layout_.barriers[at.cell];
        const Real pitch = layout_.pitch[at.cell];
        const auto found = maps.find(at.chart);
        const Vec3 x = found == maps.end() ? (Real(1) / pitch) * at.local : found->second.lattice(at.local, pitch);
        int j[3];
        Real fraction[3];
        for (int d = 0; d < 3; ++d) {
            if (!(std::abs(x[d]) < std::numeric_limits<int>::max() / 2)) {
                return;
            }
            j[d] = int(std::floor(x[d]));
            fraction[d] = x[d] - j[d];
        }
        for (int k = 0; k < 8; ++k) {
            Key key{at.cell, at.chart, j[0], j[1], j[2]};
            Real w = 1;
            for (int d = 0; d < 3; ++d) {
                if (k & (1 << d)) {
                    ++key[2 + d];
                    w *= fraction[d];
                } else {
                    w *= 1 - fraction[d];
                }
            }
            if (w > 0) {
                f(key, w);
            }
        }
    }

    std::size_t BroadNodes::part_of(const Key& key) {
        std::uint64_t mixed = 0;
        for (const int part : key) {
            mixed = (mixed ^ static_cast<std::uint32_t>(part)) * 0x9e3779b97f4a7c15u;
            mixed ^= mixed >> 32;
        }
        return mixed % std::tuple_size_v<decltype(parts_)>;
    }

    // Estimate the low-frequency defect on connected receiver charts: for each nodal test function the sums of the two
    // estimates. Every node takes its receivers in their order, however many threads there are.
    void BroadNodes::fill(std::span<const BroadReceiver> receivers, ReadStats& stats) {
        struct Link {
            Key key;
            Real w;
            std::size_t receiver;
        };
        const auto count = [&] {
            std::size_t nodes = 0;
            for (const auto& part : parts_) {
                nodes += part.size();
            }
            return nodes;
        };
        const std::size_t before = count();
        // The links of BLOCKS blocks of receivers wait at a time, by block and part.
        constexpr std::size_t BLOCKS = 128, IN_BLOCK = 1024;
        std::vector<std::vector<std::vector<Link>>> links(BLOCKS, std::vector<std::vector<Link>>(parts_.size()));
        for (std::size_t first = 0; first < receivers.size(); first += BLOCKS * IN_BLOCK) {
            for_all(BLOCKS, 1, [&](std::size_t block) {
                for (auto& waiting : links[block]) {
                    waiting.clear();
                }
                const std::size_t begin = std::min(receivers.size(), first + block * IN_BLOCK);
                const std::size_t end = std::min(receivers.size(), begin + IN_BLOCK);
                for (std::size_t q = begin; q < end; ++q) {
                    if (takes(receivers[q])) {
                        about(receivers[q],
                              [&](const Key& key, Real w) { links[block][part_of(key)].push_back({key, w, q}); });
                    }
                }
            });
            for_all(parts_.size(), 1, [&](std::size_t part) {
                for (const auto& of_block : links) {
                    for (const Link& link : of_block[part]) {
                        const BroadReceiver& s = receivers[link.receiver];
                        BroadNode& n = parts_[part][link.key];
                        if (s.open) {
                            n.leave_open();
                        }
                        n.add(s.mass * link.w, s.continuation, s.field);
                    }
                }
            });
            for (const auto& of_block : links) {
                for (const auto& waiting : of_block) {
                    stats.spatial_links += static_cast<OpCount>(waiting.size());
                    stats.spatial_operations += 28 * static_cast<OpCount>(waiting.size());
                }
            }
        }
        stats.spatial_nodes += count() - before;
    }

    // Replace only the broad integral, distributing the correction in proportion to the existing nonnegative angular
    // response.
    void BroadNodes::apply(std::span<BroadReceiver> receivers, ReadStats& stats) const {
        constexpr std::size_t TOGETHER = 1024;
        std::atomic<OpCount> operations{0};
        for_all((receivers.size() + TOGETHER - 1) / TOGETHER, 1, [&](std::size_t block) {
            OpCount here = 0;
            for (BroadReceiver& s :
                 receivers.subspan(block * TOGETHER).first(std::min(TOGETHER, receivers.size() - block * TOGETHER))) {
                if (!takes(s)) {
                    continue;
                }
                Real correction[3]{};
                about(s, [&](const Key& key, Real w) {
                    const auto& part = parts_[part_of(key)];
                    const auto n = part.find(key);
                    if (n == part.end()) {
                        return;
                    }
                    for (int i = 0; i < 3; ++i) {
                        correction[i] += w * n->second.response(i);
                    }
                    here += 9;
                });
                const Colour delta{correction[0] * s.field.x, correction[1] * s.field.y, correction[2] * s.field.z};
                const Colour result = s.light + delta;
                if (nonnegative(result)) {
                    s.light = result;
                }
            }
            operations += here;
        });
        stats.spatial_operations += operations;
    }

}  // namespace bolt
