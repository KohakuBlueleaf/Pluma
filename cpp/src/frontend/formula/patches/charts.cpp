#include "../formula_patches.hpp"

namespace bolt::detail {

    void PatchSet::form_charts() {
        for (auto& p : patches_)
            p.chart = -1;
        // Connectivity and support are different. A patch touching a dark patch is
        // not itself dark: removing the one-ring before flooding can sever a lit
        // corridor. Do not introduce a watershed seam when restoring that ring.
        // Keep the barrier in the support metric (receiver_metric), not in a
        // dilation of the dark set.
        const auto compatible = [&](int i, int j) {
            const auto& a = patches_[i];
            const auto& b = patches_[j];
            return a.surface == b.surface && a.side == b.side && a.material == b.material && a.uniform == b.uniform &&
                   a.diffuse_average == b.diffuse_average && (dark_.empty() || dark_[i] == dark_[j]);
        };
        for (int i = 0; i < count(); ++i) {
            auto& root = patches_[i];
            if (root.chart >= 0 || root.box || root.surface < 0)
                continue;
            root.chart = i;
            std::vector<int> work{i};
            while (!work.empty()) {
                const int j = work.back();
                work.pop_back();
                for (int k : edges(j)) {
                    auto& q = patches_[k];
                    if (q.chart >= 0 || q.box || !compatible(i, k))
                        continue;
                    q.chart = i;
                    work.push_back(k);
                }
            }
        }
    }

}  // namespace bolt::detail
