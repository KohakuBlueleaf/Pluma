// gaze_look SCENE n K [sides] [every]: the looks of the in-entries of a scene (docs/gaze.md 4) beside the full
// solve's tables. `sides`: the directions a side of a square, a list like 2,4,8; `every`: one in-entry of so many
// is taken. Printed for each: the largest row of (B1), the L1 distance of the measures mu_ij from G_ij nu_j (the
// empty space's table) and from HAND_ij nu_j (a shared part), each over the measure of the entries, that of the
// sky's measure from the table's sink, the work of a look, and the seconds; then the work of the same looks when the
// world is made larger: copies of all its cells set beside it.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "../../common/arguments.hpp"
#include "../../common/entry.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/backend/gaze/look.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "gaze_scene.hpp"

using namespace bolt;

namespace {

    using Clock = std::chrono::steady_clock;

    // The table's rows on the in-entries: (out-entry, measure).
    std::vector<std::vector<std::pair<int, Real>>> rows_of(const AssembledScene& all, const Triplets& t) {
        std::vector<std::vector<std::pair<int, Real>>> rows(static_cast<std::size_t>(all.numbering.entry_count));
        for (std::size_t k = 0; k < t.vals.size(); ++k) {
            rows[static_cast<std::size_t>(t.rows[k])].push_back({t.cols[k], t.vals[k] * all.measure(t.cols[k])});
        }
        return rows;
    }

    double over(double a, double b) {
        return b > 0 ? a / b : 0.0;
    }

    struct Sums {
        double exposed = 0, exposed_apart = 0, shared = 0, shared_apart = 0, sky_apart = 0, table_sky = 0, look_sky = 0,
               lost = 0, row = 0;
        void add(const Sums& o) {
            exposed += o.exposed;
            exposed_apart += o.exposed_apart;
            shared += o.shared;
            shared_apart += o.shared_apart;
            sky_apart += o.sky_apart;
            table_sky += o.table_sky;
            look_sky += o.look_sky;
            lost += o.lost;
            row = std::max(row, o.row);
        }
    };

    std::vector<gaze::Port> ports_of(gaze::World& world, int cells, int every) {
        std::vector<gaze::Port> ports;
        long at = 0;
        for (int c = 0; c < cells; ++c) {
            if (world.cell(c).geometry.has_region()) {
                const int count = world.asset(c).entries.in_count();
                for (int i = 0; i < count; ++i) {
                    if (at++ % every == 0) {
                        ports.push_back({c, i});
                    }
                }
            }
        }
        return ports;
    }

    std::vector<gaze::Relation> look_all(gaze::World& world, const std::vector<gaze::Port>& ports,
                                         const gaze::GazeCounts& counts, bool lines, gaze::LookCounts* done) {
        // The ports of a face follow each other.
        std::vector<std::pair<std::size_t, std::vector<gaze::Port>>> faces;
        std::vector<gaze::Face> of;
        for (std::size_t k = 0; k < ports.size(); ++k) {
            const CellEntries& e = world.asset(ports[k].cell).entries;
            const gaze::Face face{
                ports[k].cell,
                e.pieces[static_cast<std::size_t>(e.in_ref[static_cast<std::size_t>(ports[k].entry)].piece)].face};
            if (of.empty() || of.back() != face) {
                of.push_back(face);
                faces.push_back({k, {}});
            }
            faces.back().second.push_back(ports[k]);
        }
        std::vector<gaze::Relation> out(ports.size());
        std::exception_ptr failure;
#pragma omp parallel
        {
            gaze::LookCounts here;
#pragma omp for schedule(dynamic, 1)
            for (long k = 0; k < static_cast<long>(faces.size()); ++k) {
                try {
                    const auto& [first, in] = faces[static_cast<std::size_t>(k)];
                    const gaze::Face face = of[static_cast<std::size_t>(k)];
                    std::vector<gaze::Relation> found =
                        lines ? gaze::look_out(world, face, in, std::vector<Real>(in.size()), counts, &here)
                              : gaze::look_seen(world, face, in, counts, &here);
                    std::move(found.begin(), found.end(), out.begin() + static_cast<std::ptrdiff_t>(first));
                } catch (...) {
#pragma omp critical(gaze_look_failure)
                    failure = std::current_exception();
                }
            }
#pragma omp critical(gaze_look_counts)
            done->add(here);
        }
        if (failure) {
            std::rethrow_exception(failure);
        }
        return out;
    }

    // One in-entry's look beside its rows of the tables.
    Sums beside(const AssembledScene& all, const gaze::Relation& r, const std::vector<std::pair<int, Real>>& table,
                const std::vector<std::pair<int, Real>>& handed, bool shared, int K) {
        const EntryNumbering& num = all.numbering;
        const std::size_t c = static_cast<std::size_t>(r.in.cell);
        std::map<int, double> apart;
        for (const gaze::Seen& s : r.seen) {
            apart[num.out_global[static_cast<std::size_t>(s.out.cell)][static_cast<std::size_t>(s.out.entry)]] +=
                double(s.measure);
        }
        for (const auto& [out, measure] : shared ? handed : table) {
            apart[out] -= double(measure);
        }
        double sum = 0;
        for (const auto& [out, d] : apart) {
            sum += std::fabs(d);
        }
        Sums s;
        const double nu = double(all.cell_entries[c].in_measure[static_cast<std::size_t>(r.in.entry)]);
        (shared ? s.shared : s.exposed) = nu;
        s.lost = double(r.lost);
        double all_lines = double(r.lost);
        for (const gaze::Seen& k : r.seen) {
            all_lines += double(k.measure);
        }
        for (const gaze::SkySeen& k : r.sky) {
            all_lines += double(k.measure);
        }
        s.row = std::fabs(all_lines - nu) / nu;
        (shared ? s.shared_apart : s.exposed_apart) = sum;
        if (!shared) {
            const EntryRef ref = all.cell_entries[c].in_ref[static_cast<std::size_t>(r.in.entry)];
            const int back = all.cell_entries[c].out_group[static_cast<std::size_t>(ref.piece)].first +
                             reversed_square(ref.square, K);
            const double sink =
                nu *
                double(all.table.sink[static_cast<std::size_t>(num.out_global[c][static_cast<std::size_t>(back)])]);
            double sky = 0;
            for (const gaze::SkySeen& k : r.sky) {
                sky += double(k.measure);
            }
            s.sky_apart = std::fabs(sky - sink);
            s.table_sky = sink;
            s.look_sky = sky;
        }
        return s;
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    setup::Arguments given;
    if (!setup::take_arguments(argc, argv, {"SCENE n K [sides] [every]", 5, {}}, &given)) {
        return 2;
    }
    if (given.positional.size() < 3) {
        std::fprintf(stderr, "usage: gaze_look SCENE n K [sides] [every]\n");
        return 2;
    }
    const std::string name = given.positional[0];
    const int n = std::stoi(given.positional[1]), K = std::stoi(given.positional[2]);
    const int every = given.positional.size() > 4 ? std::stoi(given.positional[4]) : 1;
    FieldBuildCounts builder;
    builder.max_events = 64;
    builder.stream = 1;
    gaze::GazeCounts counts;
    counts.line_price = 1;
    counts.look_points = 2;
    counts.max_tries = 64;
    counts.line_steps = 64;
    counts.branch_target = Real(1e-3);
    counts.stream = 7;
    const setup::GazeScene scene = setup::gaze_scene(name, n, K, builder);
    const int cells = static_cast<int>(scene.cells.size());
    gaze::AssetStore store;
    {
        const auto began = Clock::now();
        const AssembledScene all = assemble(scene.cells, 32, 8, setup::CUT_SIDE);
        std::printf("%s: the assembly of all with its table %.1f s\n", name.c_str(),
                    std::chrono::duration<double>(Clock::now() - began).count());
        std::fflush(stdout);
        const auto table = rows_of(all, all.table.G), handed = rows_of(all, all.handover);
        const Carrier carrier(scene.pointers());
        std::istringstream sides(given.positional.size() > 3 ? given.positional[3] : "2,4,8");
        for (std::string side; std::getline(sides, side, ',');) {
            gaze::World world(carrier, builder, setup::CUT_SIDE, store);
            const auto asked = Clock::now();
            const std::vector<gaze::Port> ports = ports_of(world, cells, every);
            std::printf("%s: the assets %.1f s\n", name.c_str(),
                        std::chrono::duration<double>(Clock::now() - asked).count());
            std::fflush(stdout);
            counts.look_side = std::stoi(side);
            gaze::LookCounts done;
            const auto t = Clock::now();
            const std::vector<gaze::Relation> looks = look_all(world, ports, counts, false, &done);
            const double seconds = std::chrono::duration<double>(Clock::now() - t).count();
            Sums sum;
            for (const gaze::Relation& r : looks) {
                const std::size_t g = static_cast<std::size_t>(
                    all.numbering.in_global[static_cast<std::size_t>(r.in.cell)][static_cast<std::size_t>(r.in.entry)]);
                const EntryRef ref = world.asset(r.in.cell).entries.in_ref[static_cast<std::size_t>(r.in.entry)];
                sum.add(beside(all, r, table[g], handed[g], world.piece_across(r.in.cell, ref.piece).cell >= 0,
                               world.cell(r.in.cell).geometry.K));
            }
            const double looked = double(std::max(1L, done.looks));
            std::printf(
                "%s, side %s: %ld looks (measure exposed %.4g, shared %.4g); largest row of (B1) %.2e, lost %.2e of "
                "the "
                "measure; L1 from the table: exposed %.4f, shared %.4f, sky %.4f (sky by the table %.4g, by the looks "
                "%.4g); a look: points %.1f, regions drawn %.2f, tested %.2f; %.2f s\n",
                name.c_str(), side.c_str(), done.looks, sum.exposed, sum.shared, sum.row,
                sum.lost / (sum.exposed + sum.shared), over(sum.exposed_apart, sum.exposed),
                over(sum.shared_apart, sum.shared), over(sum.sky_apart, sum.exposed), sum.table_sky, sum.look_sky,
                double(done.points) / looked, double(done.regions_drawn) / looked,
                double(world.counts().regions_tested) / looked, seconds);
            std::fflush(stdout);
            // The same looks with the lines of what comes through, one an entry.
            gaze::LookCounts with;
            const auto again = Clock::now();
            look_all(world, ports, counts, true, &with);
            std::printf("    with its lines: through %.4f of the measure, unknown %.2e of it; %.2f tries, %.2f of them "
                        "refused, %.2f "
                        "answers a look; largest row %.1e; %.2f s\n",
                        double(with.through / with.measure), double(with.unknown / with.measure),
                        double(with.lines) / looked, double(with.lines_refused) / looked,
                        double(with.segments) / looked, double(with.largest_row),
                        std::chrono::duration<double>(Clock::now() - again).count());
            std::fflush(stdout);
        }
    }
    // The world made larger: copies of every cell beside it, along x and z in turn.
    Vec3 lo{}, hi{};
    bool first = true;
    for (const UnifiedCell& cell : scene.cells) {
        for (const FaceGeometry& f : cell.geometry.faces) {
            for (const Vec2 st : f.polygon) {
                const Vec3 p = cell.placement.to_world(f.point(st));
                lo = first ? p : Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                hi = first ? p : Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                first = false;
            }
        }
    }
    counts.look_side = 4;
    for (const int times : {1, 2, 4, 8, 16}) {
        std::vector<UnifiedCell> many = scene.cells;
        for (int k = 1; k < times; ++k) {
            const Real gap = Real(1.25);
            const Vec3 step{gap * (hi.x - lo.x) * static_cast<Real>(k % 4), 0,
                            gap * (hi.z - lo.z) * static_cast<Real>(k / 4)};
            for (UnifiedCell cell : scene.cells) {
                if (cell.geometry.has_region()) {
                    cell.placement.origin = cell.placement.origin + step;
                    many.push_back(std::move(cell));
                }
            }
        }
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : many) {
            pointers.push_back(&c);
        }
        const Carrier carrier(pointers);
        gaze::World world(carrier, builder, setup::CUT_SIDE, store);
        const std::vector<gaze::Port> ports = ports_of(world, cells, every);
        const long before = world.counts().regions_tested;
        gaze::LookCounts done;
        look_all(world, ports, counts, false, &done);
        const double looked = double(std::max(1L, done.looks));
        std::printf(
            "%s, the world times %d (%zu cells), the same looks: points %.2f, regions drawn %.2f, tested %.2f a "
            "look; cells met %ld\n",
            name.c_str(), times, many.size(), double(done.points) / looked, double(done.regions_drawn) / looked,
            double(world.counts().regions_tested - before) / looked, world.counts().cells_cut);
        std::fflush(stdout);
    }
    return 0;
}

int main(int argc, char** argv) {
    return setup::run_program(program_main, argc, argv);
}
