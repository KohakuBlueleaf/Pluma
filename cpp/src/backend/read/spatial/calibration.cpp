#include "calibration.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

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

    // Estimate the low-frequency defect on connected receiver charts. For each
    // nodal test function, replace only the broad integral, distributing the
    // correction in proportion to the existing nonnegative angular response.
    void calibrate(const BroadLayout& layout, std::span<BroadReceiver> receivers, ReadStats& stats) {
        using Key = std::array<int, 5>;
        std::map<Key, BroadNode> nodes;
        const auto& pitch = layout.pitch;
        const auto& barriers = layout.barriers;
        const auto visit = [&](const BroadReceiver& s, auto f) {
            const auto& maps = barriers[s.cell];
            const auto found = maps.find(s.chart);
            const Vec3 x = found == maps.end() ? (Real(1) / pitch[s.cell]) * s.local
                                               : found->second.lattice(s.local, pitch[s.cell]);
            int j[3];
            Real fraction[3];
            for (int d = 0; d < 3; ++d) {
                if (!(std::abs(x[d]) < std::numeric_limits<int>::max() / 2))
                    return;
                j[d] = int(std::floor(x[d]));
                fraction[d] = x[d] - j[d];
            }
            for (int k = 0; k < 8; ++k) {
                Key key{s.cell, s.chart, j[0], j[1], j[2]};
                Real w = 1;
                for (int d = 0; d < 3; ++d) {
                    if (k & (1 << d)) {
                        ++key[2 + d];
                        w *= fraction[d];
                    } else
                        w *= 1 - fraction[d];
                }
                if (w > 0)
                    f(nodes[key], w);
            }
        };
        for (auto& s : receivers) {
            if (s.cell < 0)
                continue;
            if (!(s.mass > 0 && std::isfinite(s.mass) && pitch[s.cell] > 0) || !nonnegative(s.continuation)) {
                s.cell = -1;
                continue;
            }
            visit(s, [&](BroadNode& n, Real w) {
                if (s.open) {
                    n.leave_open();
                }
                n.add(s.mass * w, s.continuation, s.field);
                ++stats.spatial_links;
                stats.spatial_operations += 28;
            });
        }
        stats.spatial_nodes += nodes.size();
        for (auto& s : receivers)
            if (s.cell >= 0) {
                Real correction[3]{};
                visit(s, [&](const BroadNode& n, Real w) {
                    for (int i = 0; i < 3; ++i)
                        correction[i] += w * n.response(i);
                    stats.spatial_operations += 9;
                });
                const Colour delta{correction[0] * s.field.x, correction[1] * s.field.y, correction[2] * s.field.z};
                const Colour result = s.light + delta;
                if (nonnegative(result))
                    s.light = result;
            }
    }

}  // namespace bolt
