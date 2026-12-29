// gaze_turned SCENE n K [least]: the block of light that a cell's own sharp surfaces turn onto its own
// broad ones (docs/gaze.md 2), beside the full solve's entry relation of the same cell. A cell stands
// ALONE in the empty space, so that no line that leaves it comes back and the relation's rows on its
// private unknowns are that block, made by other lines. Printed for each cell whose turned share is at
// least `least`: the light laid on the private unknowns under uniform light by both, and the L1
// distance of the two by unknown, at one and at sixteen times the lines; and the distance of two runs of
// the relation, which is the noise.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "../../common/arguments.hpp"
#include "../../common/entry.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/backend/gaze/world.hpp"
#include "bolt/backend/lamp/kept_relation.hpp"
#include "bolt/backend/solve/operators.hpp"
#include "bolt/backend/solve/relation.hpp"
#include "bolt/core/numerics.hpp"
#include "gaze_scene.hpp"

using namespace bolt;

namespace {

    Real mean(Colour c) {
        return (c.x + c.y + c.z) / 3;
    }

    double distance(const std::vector<double>& a, const std::vector<double>& b) {
        double sum = 0;
        for (std::size_t k = 0; k < a.size(); ++k) {
            sum += std::fabs(a[k] - b[k]);
        }
        return sum;
    }
    double total(const std::vector<double>& a) {
        double sum = 0;
        for (const double x : a) {
            sum += x;
        }
        return sum;
    }

    // The light on each private unknown of the cell under uniform light, by the relation's lines.
    std::vector<double> by_relation(const UnifiedCell& given, int l_p, int l_d, std::uint64_t stream) {
        std::vector<UnifiedCell> cells{given};
        AssembledScene scene = assemble(cells, 1, 1, setup::CUT_SIDE, 0);
        FieldBuildCounts build;
        build.max_events = 64;
        const Operators ops = prepare_operators(cells, scene, build);
        const Carrier carrier({&cells[0]});
        KeptCounts counts;
        counts.l_p = l_p;
        counts.l_d = l_d;
        counts.max_events = 64;
        counts.max_steps = 4096;
        counts.stream = stream;
        counts.share = ShareSetting::ALL_FIELD;
        counts.event_share = 0;
        KeptLedger ledger;
        const EntryRelation g = exit_relation(carrier, scene, ops, {1}, counts, &ledger);
        const int first = scene.numbering.entry_count;
        std::vector<double> out(static_cast<std::size_t>(scene.numbering.unknown_count - first));
        for (const int in : scene.numbering.in_global[0]) {
            for (int k = g.row_start[static_cast<std::size_t>(in)]; k < g.row_start[static_cast<std::size_t>(in) + 1];
                 ++k) {
                const int to = g.row_out[static_cast<std::size_t>(k)];
                if (to >= first) {
                    out[static_cast<std::size_t>(to - first)] +=
                        double(scene.measure(in)) * double(mean(g.row_weight[static_cast<std::size_t>(k)]));
                }
            }
        }
        return out;
    }

    std::vector<double> by_block(const UnifiedCell& given, int l_p, int l_d, std::uint64_t stream, double* missed) {
        const Carrier carrier({&given});
        FieldBuildCounts lines;
        lines.l_p = l_p;
        lines.l_d = l_d;
        lines.max_events = 64;
        lines.stream = stream;
        gaze::AssetStore store;
        gaze::World world(carrier, lines, setup::CUT_SIDE, store);
        const gaze::Asset& a = world.asset(0);
        *missed = double(a.turned_missed);
        std::vector<double> out;
        int seen = 0;
        for (const Block& b : a.broad.blocks) {
            // The cell's own block IN -> PRIVATE comes first, the turned light's after it.
            if (b.from.kind != SetKind::IN || b.to.kind != SetKind::PRIVATE) {
                continue;
            }
            out.resize(static_cast<std::size_t>(a.broad.sets[0].count));
            if (seen++ == 0) {
                continue;
            }
            const SparseBlock t = triplets_of(b);
            for (std::size_t k = 0; k < t.vals.size(); ++k) {
                out[static_cast<std::size_t>(t.rows[k])] +=
                    double(a.entries.in_measure[static_cast<std::size_t>(t.cols[k])]) * double(mean(t.vals[k]));
            }
        }
        return out;
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    setup::Arguments given;
    if (!setup::take_arguments(argc, argv, {"SCENE n K [least]", 4, {}}, &given)) {
        return 2;
    }
    if (given.positional.size() < 3) {
        std::fprintf(stderr, "usage: gaze_turned SCENE n K [least]\n");
        return 2;
    }
    const double least = given.positional.size() > 3 ? std::stod(given.positional[3]) : 0.0;
    setup::GazeScene scene =
        setup::gaze_scene(given.positional[0], std::stoi(given.positional[1]), std::stoi(given.positional[2]), {});
    for (std::size_t c = 0; c < scene.cells.size(); ++c) {
        const UnifiedCell& cell = scene.cells[c];
        if (!cell.geometry.has_region() || !cell.callbacks.express || !cell.rays.present()) {
            continue;
        }
        double missed = 0;
        const std::vector<double> once = by_block(cell, 2, 2, 11, &missed);
        double turned = 0, measure = 0;
        {
            const Carrier carrier({&cell});
            FieldBuildCounts one;
            one.max_events = 1;
            gaze::AssetStore store;
            gaze::World world(carrier, one, setup::CUT_SIDE, store);
            const gaze::Asset& a = world.asset(0);
            for (std::size_t i = 0; i < a.entries.in_measure.size(); ++i) {
                measure += double(a.entries.in_measure[i]);
                turned += a.broad.first_rays ? double(a.entries.in_measure[i] * mean((*a.broad.first_rays)[i])) : 0.0;
            }
        }
        if (!(turned > 0) || turned / measure < least) {
            continue;
        }
        const std::vector<double> four = by_block(cell, 4, 4, 11, &missed);
        const std::vector<double> g1 = by_relation(cell, 2, 2, 5), g4 = by_relation(cell, 4, 4, 5),
                                  h4 = by_relation(cell, 4, 4, 6);
        const double all = total(g4) > 0 ? total(g4) : 1;
        std::printf(
            "cell %zu (%s): turned %.4f of the measure; on its own broad surfaces, of the measure: block %.6f and "
            "%.6f (x16 lines), relation %.6f and %.6f; L1 between them %.4f and %.4f of the light, two runs of "
            "the relation %.4f; not found %.2e\n",
            c, scene.names[c].c_str(), turned / measure, total(once) / measure, total(four) / measure,
            total(g1) / measure, total(g4) / measure, distance(once, g1) / all, distance(four, g4) / all,
            distance(h4, g4) / all, missed);
    }
    return 0;
}

int main(int argc, char** argv) {
    return setup::run_program(program_main, argc, argv);
}
