#include "lamp_nodes.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/carry/transmittance.hpp"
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
            return bound_under(lamps, b.left, r) + bound_under(lamps, b.right, r);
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
        const SourceIndex* const lamps = measurement.lamps_there;
        in_parallel(bounds_.size(), [&](std::size_t k) {
            if (lamps != nullptr && lamps->root() >= 0) {
                bounds_[k] = bound_under(*lamps, lamps->root(), measurement.receivers[k]);
            }
        });
        const ScaleTree& tree = *world.tree();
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

    Real LampNodes::seen_in_part(int node) const {
        const UnifiedCell& cell = *world_.all_cells()[static_cast<std::size_t>(node)];
        const SourceIndex::LampBound bound_of = SourceIndex::bound_of(cell);
        const Vec3 half = cell.source.bounds.box_hi;
        const Real side = 2 * std::max({half.x, half.y, half.z});
        // By receiver, summed up: the most it may cost, with a half of the light missing.
        std::vector<Real> up_to(bounds_.size());
        Real all = 0;
        for (std::size_t k = 0; k < bounds_.size(); ++k) {
            const Receivers& r = measurement_.receivers[k];
            const Real bound = bounds_[k] > 0 ? bound_of(r.point, 0, r.normal) : Real(0);
            all += bound > 0 ? r.weight * std::min(bound / bounds_[k], Real(1)) / 4 : Real(0);
            up_to[k] = all;
        }
        if (!(all > 0)) {
            return 0;
        }
        Real sum = 0;
        const std::uint64_t own_key = mix64(static_cast<std::uint64_t>(node));
        const Real shift = keyed_uniform(own_key, 0, 0, PURPOSE_FACE + 3);
        for (int n = 0; n < ASKED; ++n) {
            const Real at = (static_cast<Real>(n) + shift) / ASKED * all;
            const auto k =
                std::min(static_cast<std::size_t>(std::upper_bound(up_to.begin(), up_to.end(), at) - up_to.begin()),
                         up_to.size() - 1);
            const Receivers& r = measurement_.receivers[k];
            const Vec3 own = cell.placement.to_local(r.point);
            const Vec3 beside{std::max(std::abs(own.x) - half.x, Real(0)), std::max(std::abs(own.y) - half.y, Real(0)),
                              std::max(std::abs(own.z) - half.z, Real(0))};
            if (length(beside) < side) {
                sum += all / ASKED;
                continue;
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
            sum += 4 * FEW * seen * (1 - seen) * all / ASKED;
        }
        return sum;
    }

}  // namespace bolt::gaze
