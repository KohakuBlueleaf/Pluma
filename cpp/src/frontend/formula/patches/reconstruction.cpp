#include "../formula_patches.hpp"

#include <cstddef>

#include "support.hpp"

namespace bolt::detail {

    void PatchSet::row_reconstruction(int p, Vec3 point, std::vector<std::pair<int, Real>>* out) const {
        out->clear();
        Real total = 0.0;
        const std::vector<int>& support = patches_[static_cast<std::size_t>(p)].row_neighbours;
        for (const int r : support.empty() ? patches_[static_cast<std::size_t>(p)].neighbours : support) {
            const Patch& q = patches_[static_cast<std::size_t>(r)];
            const Real x = support_norm2(q, point);
            if (x < 1.0) {
                const Real w = (1.0 - x) * (1.0 - x);
                out->push_back({r, w});
                total += w;
            }
        }
        if (!(total > 0.0)) {
            out->assign(1, {p, 1.0});
            return;
        }
        for (auto& [r, w] : *out) {
            w /= total;
        }
    }

    void PatchSet::reconstruction(int p, Vec3 point, std::vector<std::pair<int, Real>>* out) const {
        out->clear();
        const Patch& mine = patches_[static_cast<std::size_t>(p)];
        if (!mine.box) {
            // A surface patch is read by itself alone (see the header): the weight of no other patch is
            // nonzero, so no light moves from one patch to another.
            out->push_back({p, 1.0});
            return;
        }
        // A medium box keeps the blend of its neighbours' boxes (a point of the volume, no covered part).
        Real total = 0.0;
        for (const int r : mine.neighbours) {
            const Patch& q = patches_[static_cast<std::size_t>(r)];
            const Real x = support_norm2(q, point);
            if (x < 1.0) {
                const Real w = (1.0 - x) * (1.0 - x);
                out->push_back({r, w});
                total += w;
            }
        }
        if (!(total > 0.0)) {
            out->assign(1, {p, 1.0});
            return;
        }
        for (auto& [r, w] : *out) {
            w /= total;
        }
    }

    void PatchSet::reconstruction_nodes(int p, Vec3 point, std::vector<Node>* out) const {
        std::vector<std::pair<int, Real>> weights;
        reconstruction(p, point, &weights);
        out->clear();
        for (const auto& [r, w] : weights) {
            const Patch& q = patches_[static_cast<std::size_t>(r)];
            Node n;
            n.patch = r;
            n.phi = w;
            if (!q.box) {
                const Vec3 d = point - q.centroid;
                n.dx = dot(d, q.frame.t1);
                n.dy = dot(d, q.frame.t2);
            }
            out->push_back(n);
        }
    }

}  // namespace bolt::detail
