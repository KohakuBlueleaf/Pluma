#include "lamp_nodes.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/core/for_all.hpp"
#include "bolt/core/keyed.hpp"
#include "../in_parallel.hpp"

namespace bolt::gaze {

    namespace {

        // The receivers asked for one node, drawn by what it may cost them, and the lines that the f of one is counted
        // from.
        constexpr int ASKED = 128, LINES = 8;
        constexpr std::uint64_t PURPOSE_FACE = 0x6c6f646e6f646501ULL;
        // Lamps that stand as close together, seen from there, as this times their distance are taken together.
        constexpr Real TOGETHER = 0.25;

        // The bounds of all lamps under a branch.
        Real bound_under(const SourceIndex& lamps, int branch, const Receivers& r) {
            const SourceIndex::Branch b = lamps.branch(branch);
            const Vec3 beside{std::max({b.lo.x - r.point.x, r.point.x - b.hi.x, Real(0)}),
                              std::max({b.lo.y - r.point.y, r.point.y - b.hi.y, Real(0)}),
                              std::max({b.lo.z - r.point.z, r.point.z - b.hi.z, Real(0)})};
            if (b.left < 0 || length(b.hi - b.lo) < TOGETHER * length(beside)) {
                return lamps.bound_of_branch(branch, r.point, 0, r.normal);
            }
            return bound_under(lamps, b.left, r) + (b.right >= 0 ? bound_under(lamps, b.right, r) : Real(0));
        }

        // By branch the lamps under it, those in closed nodes too.
        long count_under(const SourceIndex& lamps, int branch, const std::vector<long>& lamps_in,
                         std::vector<long>* under) {
            const SourceIndex::Branch b = lamps.branch(branch);
            long& here = (*under)[static_cast<std::size_t>(branch)];
            here =
                b.left < 0 ? lamps_in[static_cast<std::size_t>(b.cell)] : count_under(lamps, b.left, lamps_in, under);
            here += b.right >= 0 ? count_under(lamps, b.right, lamps_in, under) : 0;
            return here;
        }

        // The lamps under a branch whose boxes reach before the receiver's plane.
        long lamps_before(const SourceIndex& lamps, int branch, const std::vector<long>& under, const Receivers& r) {
            const SourceIndex::Branch b = lamps.branch(branch);
            const long all = under[static_cast<std::size_t>(branch)];
            Real least = 0, most = 0;
            for (int a = 0; a < 3; ++a) {
                const Real one = r.normal[a] * (b.lo[a] - r.point[a]), other = r.normal[a] * (b.hi[a] - r.point[a]);
                least += std::min(one, other);
                most += std::max(one, other);
            }
            const bool every_side = r.normal.x == 0 && r.normal.y == 0 && r.normal.z == 0;
            if (every_side || least > 0 || !(most > 0) || b.left < 0) {
                return every_side || most > 0 ? all : 0;
            }
            return lamps_before(lamps, b.left, under, r) + (b.right >= 0 ? lamps_before(lamps, b.right, under, r) : 0);
        }

        // A point of the faces of the cell that face x, evenly.
        bool place_facing(const UnifiedCell& cell, Vec3 x, std::uint64_t key, Vec3* point) {
            const Vec3 own = cell.placement.to_local(x);
            Real area = 0;
            for (const FaceGeometry& face : cell.geometry.faces) {
                area += dot(own - face.origin, face.normal()) > 0 ? face.scale() : Real(0);
            }
            Real at = keyed_uniform(key, 0, 0, PURPOSE_FACE) * area;
            const FaceGeometry* found = nullptr;
            for (const FaceGeometry& face : cell.geometry.faces) {
                if (dot(own - face.origin, face.normal()) > 0) {
                    found = &face;
                    if (at < face.scale()) {
                        break;
                    }
                    at -= face.scale();
                }
            }
            if (found == nullptr) {
                return false;
            }
            *point = cell.placement.to_world(
                found->point({keyed_uniform(key, 0, 0, PURPOSE_FACE + 1), keyed_uniform(key, 0, 0, PURPOSE_FACE + 2)}));
            return true;
        }

    }  // namespace

    LampNodes::LampNodes(const World& world, const Measurement& measurement)
        : world_(world), measurement_(measurement), bounds_(measurement.receivers.size()) {
        const ScaleTree& tree = *world.tree();
        const std::vector<const UnifiedCell*>& cells = world.all_cells();
        lamps_in_.resize(tree.parent.size());
        // (What lies in a node has a lower number.)
        for (std::size_t c = 0; c < lamps_in_.size(); ++c) {
            const Colour power = cells[c]->source.present() ? cells[c]->source.bounds.power : Colour{};
            const bool node = tree.is_node(static_cast<int>(c));
            lamps_in_[c] += !node && std::max({power.x, power.y, power.z}) > 0 ? 1 : 0;
            if (tree.parent[c] >= 0) {
                lamps_in_[static_cast<std::size_t>(tree.parent[c])] += lamps_in_[c];
            }
            if (node && lamps_in_[c] < 2) {
                saving_nothing_.push_back(static_cast<int>(c));
            }
        }
        const SourceIndex* const lamps = measurement.lamps_there;
        if (lamps != nullptr && lamps->root() >= 0) {
            std::vector<long> under(lamps->branches()), before(bounds_.size());
            count_under(*lamps, lamps->root(), lamps_in_, &under);
            in_parallel(bounds_.size(), [&](std::size_t k) {
                bounds_[k] = bound_under(*lamps, lamps->root(), measurement.receivers[k]);
                before[k] = lamps_before(*lamps, lamps->root(), under, measurement.receivers[k]);
            });
            pairs_ = std::accumulate(before.begin(), before.end(), 0L);
        }
        inside_.resize(tree.parent.size());
        for (std::size_t c = 0; c < inside_.size(); ++c) {
            if (tree.parent[c] >= 0 && tree.is_node(static_cast<int>(c)) && world.all_cells()[c]->source.present()) {
                inside_[static_cast<std::size_t>(tree.parent[c])].push_back(static_cast<int>(c));
            }
        }
    }

    std::vector<int> LampNodes::standing() const {
        std::vector<int> nodes;
        const ScaleTree& tree = *world_.tree();
        for (int c = 0; !bounds_.empty() && c < world_.carrier().count(); ++c) {
            if (tree.is_node(c) && world_.stands(c) && world_.cell(c).source.present()) {
                nodes.push_back(c);
            }
        }
        return nodes;
    }

    LampNodes::Closed LampNodes::closed(int node) const {
        const UnifiedCell& cell = *world_.all_cells()[static_cast<std::size_t>(node)];
        const Vec3 half = cell.source.bounds.box_hi;
        const Real side = 2 * std::max({half.x, half.y, half.z});
        // By receiver, summed up: the most it may cost, with a half of the light missing.
        std::vector<Real> up_to(bounds_.size());
        Real all = 0;
        long before = 0;
        for (std::size_t k = 0; k < bounds_.size(); ++k) {
            const Receivers& r = measurement_.receivers[k];
            const Real bound =
                bounds_[k] > 0 ? measurement_.lamps_there->bound_of_place(r.point, 0, r.normal, node) : Real(0);
            all += bound > 0 ? r.weight * std::min(bound / bounds_[k], Real(1)) / 4 : Real(0);
            before += bound > 0 ? 1 : 0;
            up_to[k] = all;
        }
        if (!(all > 0)) {
            return {};
        }
        const Real saves = static_cast<Real>(before * (lamps_in_[static_cast<std::size_t>(node)] - 1)) /
                           static_cast<Real>(std::max(pairs_, 1L));
        const std::uint64_t own_key = mix64(static_cast<std::uint64_t>(node));
        const Real shift = keyed_uniform(own_key, 0, 0, PURPOSE_FACE + 3);
        // (A large node's lines take longer than all of the small ones: they are shared among the free threads.)
        std::vector<Real> costs(ASKED);
        for_all(costs.size(), LINES, [&](std::size_t asked) {
            const int n = static_cast<int>(asked);
            const Real at = (static_cast<Real>(n) + shift) / ASKED * all;
            const auto k =
                std::min(static_cast<std::size_t>(std::upper_bound(up_to.begin(), up_to.end(), at) - up_to.begin()),
                         up_to.size() - 1);
            const Receivers& r = measurement_.receivers[k];
            const Vec3 own = cell.placement.to_local(r.point);
            const Vec3 beside{std::max(std::abs(own.x) - half.x, Real(0)), std::max(std::abs(own.y) - half.y, Real(0)),
                              std::max(std::abs(own.z) - half.z, Real(0))};
            if (length(beside) < side) {
                costs[asked] = all / ASKED;
                return;
            }
            Real seen = 0;
            for (int l = 0; l < LINES; ++l) {
                const std::uint64_t key = mix64(own_key ^ static_cast<std::uint64_t>(n * LINES + l + 1));
                Vec3 to;
                if (place_facing(cell, r.point, key, &to)) {
                    const Colour T = general_transmittance(*measurement_.landed_in, r.cell, r.point, to, -1, key);
                    seen += std::max({T.x, T.y, T.z}) / LINES;
                }
            }
            // (Of so few lines the product is that much too small on the mean.)
            constexpr Real FEW = static_cast<Real>(LINES) / static_cast<Real>(LINES - 1);
            costs[asked] = 4 * FEW * seen * (1 - seen) * all / ASKED;
        });
        return {std::accumulate(costs.begin(), costs.end(), Real(0)), saves};
    }

}  // namespace bolt::gaze
