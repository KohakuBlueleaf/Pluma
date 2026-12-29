// The sweeps of the balance on the elements' factors (frontend/formula/formula_tau, compute_tau), in single precision:
// the tables of every cell of a scene balanced three times, by the logarithms, by the factors, and by the factors with
// no bound below the largest number of the type. Where the two sides of a part of the cell have different measures and
// nothing takes the difference, the factors grow with every sweep: they are put back into the logarithms in time, and
// without the bound they leave the finite range and the logarithms make the rest of the stretch. Held: the bound
// suffices in every cell; without it some cell needs the logarithms; no cell's balance ends for a number out of range;
// and the three ways lose the same part of every cell's measure.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

#include "../../../src/frontend/formula/operator/formula_closed.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/named_scenes.hpp"

int main(int argc, char** argv) {
    using namespace bolt;
    // The part of a cell's measure by which the losses may differ: a checkpoint's least gain.
    constexpr Real APART = formula_constants::BALANCE_GAIN;
    auto scene = std::make_shared<const Scene>(load_scene(argc > 1 ? argv[1] : "blog_spheres", 96, 54));
    KindChoice choice;
    choice.formula = false;  // the line-built cells, which the tables are made over
    UnifiedScene u = unified_scene(scene, 8, 4, {}, choice);
    const AssembledScene assembled = assemble(u.cells, 8, 8, 1);
    const Ownership own = own_scene(*scene);
    int cells = 0, bounded_needed = 0, needed = 0, ended = 0;
    const Numerics bounded = numerics();
    Numerics unbounded = bounded;
    unbounded.balance_factor_range = std::numeric_limits<Real>::max();
    Real apart = 0;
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
        const CellEntries& entries = assembled.cell_entries[c];
        const detail::PatchSet set(*scene, pieces, cu.placement.origin, cu.geometry, entries, nullptr, false);
        // The first call sweeps by the logarithms, the later ones, on the same lines, by the factors.
        FormulaCounts counts;
        counts.l_p = counts.l_d = 1;
        detail::KeptLines kept;
        const auto made = [&](const Numerics& with) {
            set_numerics(with);
            return detail::compute_tau(cu, *scene, set, pieces, entries, counts, nullptr, nullptr,
                                       &kept);
        };
        const detail::Tau logarithms = made(bounded);
        kept.stand();
        const detail::Tau factors = made(bounded), far = made(unbounded);
        set_numerics(bounded);
        const Real loss = detail::balance_loss(logarithms);
        std::printf("  cell %zu: sweeps %d, stop %d, loss %.4e", c, logarithms.balance_sweeps, logarithms.balance_stop,
                    double(loss));
        for (const detail::Tau* other : {&factors, &far}) {
            std::printf("; by factors %d (%d by the logarithms), stop %d, loss %.4e", other->balance_sweeps,
                        other->balance_by_logarithms, other->balance_stop, double(detail::balance_loss(*other)));
            ended += other->balance_stop == 3 && logarithms.balance_stop != 3 ? 1 : 0;
            apart = std::max(apart, std::abs(loss - detail::balance_loss(*other)));
        }
        std::printf("\n");
        ++cells;
        bounded_needed += factors.balance_by_logarithms > 0 ? 1 : 0;
        needed += far.balance_by_logarithms > 0 ? 1 : 0;
    }
    const bool good = bounded_needed == 0 && needed > 0 && ended == 0 && apart <= APART;
    std::printf(
        "%d cells, %d whose factors needed the logarithms (0), %d without the bound (at least 1), %d ended for a "
        "number out of range (0), losses apart by %.2e of the measure (at most %.0e)\n%s\n",
        cells, bounded_needed, needed, ended, double(apart), double(APART), good ? "PASS" : "FAILED");
    return good ? 0 : 1;
}
