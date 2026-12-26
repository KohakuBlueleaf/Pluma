// The pairs of polygons that share an edge.
#pragma once

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "../../geometry/formula_geometry.hpp"
#include "../../geometry/fragment_sweep.hpp"
#include "bolt/core/for_all.hpp"

namespace bolt::detail {

    // The pairs of polygons that share an edge, among those that `together` lets join, in the order of the
    // sweep. `share`: how far they reach (FragmentSweep).
    template <class Together>
    std::vector<std::pair<std::size_t, std::size_t>> pairs_with_an_edge(const std::vector<const Poly3*>& polygons,
                                                                        Real share, const Together& together) {
        constexpr std::size_t TOGETHER = 256;
        const FragmentSweep sweep(polygons, share);
        std::vector<std::vector<std::pair<std::size_t, std::size_t>>> found((sweep.count() + TOGETHER - 1) / TOGETHER);
        const auto look = [&](std::size_t k) {
            std::vector<FragmentSweep::Beside> near;
            for (std::size_t a = k * TOGETHER; a < std::min(sweep.count(), (k + 1) * TOGETHER); ++a) {
                const std::size_t ia = sweep.member(a);
                sweep.beside(a, &near);
                for (const auto& [b, reach] : near) {
                    const std::size_t ib = sweep.member(b);
                    if (together(ia, ib) && polys_share_edge(*polygons[ia], *polygons[ib], reach, reach)) {
                        found[k].push_back({ia, ib});
                    }
                }
            }
        };
        if (found.size() == 1) {
            look(0);
        } else {
            for_all(found.size(), 1, look);
        }
        std::vector<std::pair<std::size_t, std::size_t>> all;
        for (const auto& f : found) {
            all.insert(all.end(), f.begin(), f.end());
        }
        return all;
    }

}  // namespace bolt::detail
