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

    // Estimate the low-frequency defect on connected receiver charts: for each nodal test function the sums of the two
    // estimates.
    void BroadNodes::fill(std::span<const BroadReceiver> receivers, ReadStats& stats) {
        const std::size_t before = nodes_.size();
        for (const BroadReceiver& s : receivers) {
            if (!takes(s)) {
                continue;
            }
            about(s, [&](const Key& key, Real w) {
                BroadNode& n = nodes_[key];
                if (s.open) {
                    n.leave_open();
                }
                n.add(s.mass * w, s.continuation, s.field);
                ++stats.spatial_links;
                stats.spatial_operations += 28;
            });
        }
        stats.spatial_nodes += nodes_.size() - before;
    }

    // Replace only the broad integral, distributing the correction in proportion to the existing nonnegative angular
    // response.
    void BroadNodes::apply(std::span<BroadReceiver> receivers, ReadStats& stats) const {
        for (BroadReceiver& s : receivers) {
            if (!takes(s)) {
                continue;
            }
            Real correction[3]{};
            about(s, [&](const Key& key, Real w) {
                const auto n = nodes_.find(key);
                if (n == nodes_.end()) {
                    return;
                }
                for (int i = 0; i < 3; ++i) {
                    correction[i] += w * n->second.response(i);
                }
                stats.spatial_operations += 9;
            });
            const Colour delta{correction[0] * s.field.x, correction[1] * s.field.y, correction[2] * s.field.z};
            const Colour result = s.light + delta;
            if (nonnegative(result)) {
                s.light = result;
            }
        }
    }

}  // namespace bolt
