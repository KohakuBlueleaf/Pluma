// The direction tent of a side of squares (docs/implementation/unified_cell.md 5.5, "The tables" and I): a leaving or arriving
// direction is put on the squares of its patch by the tent, whose weights are non-negative and add to one wherever the
// patch has a square for the direction (`leaving_state` and `arriving_state` give it); where it has none (straight
// along the reverse of the mean normal) the tent holds nothing. A direction below the MEAN plane of a curved patch,
// above the plane of one of its fragments, is such a direction: its square is the one at the hemisphere's edge nearest
// to it. The check takes every patch of squares of every cell of a scene with glossy curved surfaces and a lattice of
// directions on the sphere, and counts the directions the tent leaves without weight where a square exists (the light
// a row would lose), the directions below the mean plane it was asked for (so that the case is met), and the largest
// deviation of a weight sum from one.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "../../../src/frontend/formula/formula_patches.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/named_scenes.hpp"

namespace {
    using namespace bolt;

    constexpr int RINGS = 48;

    // The unit direction of ring i (of RINGS) and azimuth j (of 2 RINGS): a regular lattice in (cos, azimuth).
    Vec3 direction(int i, int j) {
        const Real z = 1.0 - 2.0 * (i + 0.5) / RINGS;
        const Real r = std::sqrt(std::max<Real>(0.0, 1.0 - z * z));
        const Real phi = PI * (j + 0.5) / RINGS;
        return {r * std::cos(phi), r * std::sin(phi), z};
    }
}  // namespace

int main() {
    auto scene = std::make_shared<const Scene>(load_scene("blog_spheres", 96, 54));
    KindChoice choice;
    UnifiedScene u = unified_scene(scene, 8, 4, {}, choice);
    const AssembledScene assembled = assemble(u.cells, 8, 8, 1);
    const Ownership own = own_scene(*scene);
    long patches = 0, asked = 0, below = 0, unplaced = 0, placed_none = 0;
    Real worst_sum = 0.0;
    std::vector<std::pair<int, Real>> tent;
    for (std::size_t c = 0; c < scene->regions.size(); ++c) {
        const UnifiedCell& cu = u.cells[c];
        std::vector<Piece> pieces;
        for (Piece pc : own.cells[c]) {
            for (Vec3& p : pc.p) {
                p = p - cu.placement.origin;
            }
            const Material& m = scene->materials[static_cast<std::size_t>(pc.material)];
            pc.two_sided = pc.two_sided || (m.gltf && m.transmission > 0.0) || m.opacity.partial();
            pieces.push_back(pc);
        }
        if (pieces.empty()) {
            continue;
        }
        detail::PatchSet set(*scene, pieces, cu.placement.origin, cu.geometry, assembled.cell_entries[c], nullptr,
                             false);
        for (int q = 0; q < set.count(); ++q) {
            const detail::Patch& P = set.patch(q);
            if (P.box || P.uniform) {
                continue;
            }
            ++patches;
            for (const bool leaving : {true, false}) {
                for (int i = 0; i < RINGS; ++i) {
                    for (int j = 0; j < 2 * RINGS; ++j) {
                        const Vec3 w = direction(i, j);
                        const int square = leaving ? set.leaving_state(q, w) : set.arriving_state(q, w);
                        set.tent(q, w, leaving, &tent);
                        ++asked;
                        below += dot(w, P.frame.m) > 0.0 ? 0 : 1;
                        Real sum = 0.0;
                        for (const auto& [state, weight] : tent) {
                            sum += weight;
                            worst_sum = std::max(worst_sum, weight < 0.0 ? Real(1.0) : Real(0.0));
                        }
                        if (square >= 0) {
                            unplaced += tent.empty() ? 1 : 0;
                            worst_sum = std::max(worst_sum, std::abs(sum - 1.0));
                        } else {
                            placed_none += tent.empty() ? 0 : 1;
                        }
                    }
                }
            }
        }
    }
    std::printf(
        "direction tent: %ld patches of squares, %ld directions asked, %ld of them below the patch's mean plane\n"
        "  directions with a square and no tent weight: %ld (the light a row would lose)\n"
        "  directions with no square and a tent: %ld\n"
        "  largest deviation of a weight sum from one, or a negative weight: %.3e (tolerance %.1e)\n",
        patches, asked, below, unplaced, placed_none, static_cast<double>(worst_sum),
        static_cast<double>(numerics().check_tent_sum));
    const bool met = below > 0;
    const bool good = unplaced == 0 && placed_none == 0 && worst_sum <= numerics().check_tent_sum;
    if (!met) {
        std::printf("FAILED: no direction below a mean plane was asked: the scene does not hold the case\n");
    }
    if (!good) {
        std::printf("FAILED: a tent holds no weight where the patch has a square, or does not add to one\n");
    }
    return met && good ? 0 : 1;
}
