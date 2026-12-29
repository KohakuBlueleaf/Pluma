// gaze_world SCENE n K [again]: the gaze's world (docs/gaze.md 1, 2) beside the assembly of all cells.
// Printed: the entries that differ from the assembly's (compared bit for bit; an asset two equal cells share has the
// first one's, which differ from the other's in the last place), the size of the small
// interfaces, the assets' sums and their cost, the index of space against lines, the index of the
// sources against the irradiance its sources give with nothing in the way; with `again`, how many
// assets a second world makes that shares the store: of the scene made anew, moved, and turned.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "../../common/arguments.hpp"
#include "../../common/entry.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/backend/gaze/world.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "gaze_scene.hpp"

using namespace bolt;

namespace {

    using Clock = std::chrono::steady_clock;
    double since(Clock::time_point t) {
        return std::chrono::duration<double>(Clock::now() - t).count();
    }

    bool same(Real a, Real b) {
        return std::memcmp(&a, &b, sizeof a) == 0;
    }
    bool same(const ConvexSet& a, const ConvexSet& b) {
        if (a.size() != b.size()) {
            return false;
        }
        for (std::size_t i = 0; i < a.size(); ++i) {
            if (a[i].size() != b[i].size()) {
                return false;
            }
            for (std::size_t k = 0; k < a[i].size(); ++k) {
                if (!same(a[i][k].x, b[i][k].x) || !same(a[i][k].y, b[i][k].y)) {
                    return false;
                }
            }
        }
        return true;
    }
    bool same(const std::vector<Real>& a, const std::vector<Real>& b) {
        return a.size() == b.size() &&
               std::equal(a.begin(), a.end(), b.begin(), [](Real x, Real y) { return same(x, y); });
    }
    bool same(const std::vector<std::vector<EntryNeighbour>>& a, const std::vector<std::vector<EntryNeighbour>>& b) {
        if (a.size() != b.size()) {
            return false;
        }
        for (std::size_t i = 0; i < a.size(); ++i) {
            if (!std::equal(a[i].begin(), a[i].end(), b[i].begin(), b[i].end(), [](const auto& x, const auto& y) {
                    return x.piece == y.piece && same(x.length, y.length);
                })) {
                return false;
            }
        }
        return true;
    }

    // What differs between two sets of entries ("" for nothing).
    std::string difference(const CellEntries& a, const CellEntries& b) {
        if (a.pieces.size() != b.pieces.size()) {
            return "pieces " + std::to_string(a.pieces.size()) + " and " + std::to_string(b.pieces.size());
        }
        for (std::size_t i = 0; i < a.pieces.size(); ++i) {
            const EntryPiece &p = a.pieces[i], &q = b.pieces[i];
            if (p.face != q.face || p.iu != q.iu || p.iv != q.iv || !same(p.area, q.area) ||
                !same(p.polygons, q.polygons)) {
                return "piece " + std::to_string(i);
            }
        }
        const auto groups = [](const EntryGroup& x, const EntryGroup& y) {
            return x.first == y.first && x.count == y.count;
        };
        const auto refs = [](const EntryRef& x, const EntryRef& y) {
            return x.piece == y.piece && x.square == y.square;
        };
        if (!std::equal(a.in_group.begin(), a.in_group.end(), b.in_group.begin(), b.in_group.end(), groups) ||
            !std::equal(a.out_group.begin(), a.out_group.end(), b.out_group.begin(), b.out_group.end(), groups) ||
            !std::equal(a.in_ref.begin(), a.in_ref.end(), b.in_ref.begin(), b.in_ref.end(), refs) ||
            !std::equal(a.out_ref.begin(), a.out_ref.end(), b.out_ref.begin(), b.out_ref.end(), refs)) {
            return "the order of the entries";
        }
        if (!same(a.in_measure, b.in_measure) || !same(a.out_measure, b.out_measure)) {
            return "a measure";
        }
        if (!same(a.neighbours, b.neighbours) || !same(a.across, b.across)) {
            return "the neighbours";
        }
        return "";
    }

    Real largest(Colour c) {
        return std::max({c.x, c.y, c.z});
    }
    Real mean(Colour c) {
        return (c.x + c.y + c.z) / 3;
    }

    // The pieces whose other side, and the cells whose touching cells, are not the assembly's.
    int across_that_differ(const AssembledScene& all, int c, gaze::World& world) {
        const Interface& f = all.faces;
        const gaze::Asset& asset = world.asset(c);
        int wrong = 0;
        std::set<int> touch;
        const std::vector<int>& in = all.numbering.in_global[static_cast<std::size_t>(c)];
        for (std::size_t p = 0; p < asset.entries.pieces.size(); ++p) {
            const int piece = f.entry_piece(in[static_cast<std::size_t>(asset.entries.in_group[p].first)]);
            const int twin = f.twin[static_cast<std::size_t>(piece)];
            const gaze::World::PieceAcross said = world.piece_across(c, static_cast<int>(p));
            if (twin < 0) {
                wrong += said.cell >= 0 ? 1 : 0;
                continue;
            }
            const int other =
                all.cell_of_face_cell[static_cast<std::size_t>(f.pieces[static_cast<std::size_t>(twin)].cell)];
            const int own = all.numbering.local_of[static_cast<std::size_t>(f.entry(twin, SIDE_IN, 0))];
            wrong += said.cell == other &&
                             said.piece == world.asset(other).entries.in_ref[static_cast<std::size_t>(own)].piece
                         ? 0
                         : 1;
        }
        const int self = all.face_cell_of[static_cast<std::size_t>(c)];
        for (const Part& p : f.parts) {
            if (p.shared && (p.cell_a == self || p.cell_b == self)) {
                touch.insert(all.cell_of_face_cell[static_cast<std::size_t>(p.cell_a == self ? p.cell_b : p.cell_a)]);
            }
        }
        const std::vector<int>& mine = world.touching(c);
        return wrong + (std::equal(touch.begin(), touch.end(), mine.begin(), mine.end()) ? 0 : 1);
    }

    // Lines leaving the pieces of every cell: the region each meets first must be among those the
    // index gives for the piece and the direction.
    void test_space(const Carrier& carrier, gaze::World& world, int cells) {
        long lines = 0, missed = 0, listed = 0, bundles = 0;
        for (int c = 0; c < cells; ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            if (!cell.geometry.has_region()) {
                continue;
            }
            const gaze::Asset& a = world.asset(c);
            const std::size_t step = std::max<std::size_t>(1, a.entries.pieces.size() / 16);
            for (std::size_t p = 0; p < a.entries.pieces.size(); p += step) {
                const EntryPiece& piece = a.entries.pieces[p];
                const FaceGeometry& face = cell.geometry.faces[static_cast<std::size_t>(piece.face)];
                std::vector<Vec3> corners;
                Vec2 lo, hi;
                Polygon hull;
                for (const Polygon& poly : piece.polygons) {
                    hull.insert(hull.end(), poly.begin(), poly.end());
                }
                bounds(hull, lo, hi);
                for (const Vec2 st : hull) {
                    corners.push_back(cell.placement.to_world(face.point(st)));
                }
                for (std::uint64_t k = 0; k < 16; ++k) {
                    const std::uint64_t key = mix64(mix64(static_cast<std::uint64_t>(c)) ^ mix64(p * 16 + k));
                    const Vec2 s{keyed_uniform(key, 0, 0, 1), keyed_uniform(key, 0, 0, 2)};
                    const Vec3 d = cell.placement.to_world_direction(face_square_direction(face.frame(), s, true));
                    std::vector<int> met;
                    world.regions_met(corners, d, c, &met);
                    ++bundles;
                    listed += static_cast<long>(met.size());
                    for (std::uint64_t r = 0; r < 4; ++r) {
                        const Vec2 st{lo.x + (hi.x - lo.x) * keyed_uniform(key, r, 0, 3),
                                      lo.y + (hi.y - lo.y) * keyed_uniform(key, r, 0, 4)};
                        bool inside = false;
                        for (const Polygon& poly : piece.polygons) {
                            inside = inside || inside_margin(poly, st) >= 0;
                        }
                        CarrierHit hit;
                        if (inside && carrier.first_region(cell.placement.to_world(face.point(st)), d, c, key, &hit)) {
                            ++lines;
                            missed += std::find(met.begin(), met.end(), hit.cell) == met.end() ? 1 : 0;
                        }
                    }
                }
            }
        }
        std::printf(
            "index of space: %ld bundles, %.2f regions a bundle, %.2f tested; of %ld lines that met a region %ld "
            "met one not listed\n",
            bundles, double(listed) / double(std::max(1L, bundles)),
            double(world.counts().regions_tested) / double(std::max(1L, bundles)), lines, missed);
    }

    // On the cells' faces: the irradiance of each lamp at points of the face with nothing in the way (its
    // `toward` on a lattice) over its bound for the face.
    void test_sources(const Carrier& carrier, gaze::World& world, int cells) {
        constexpr int SIDE = 24, POINTS = 3, DRAWS = 512;
        double worst = 0;
        double drift = 0;
        long faces = 0, pairs = 0, unlisted = 0, listed = 0, narrow = 0;
        for (int c = 0; c < cells; ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            for (const FaceGeometry& f : cell.geometry.faces) {
                Vec2 lo, hi;
                bounds(f.polygon, lo, hi);
                const Vec3 centre = cell.placement.to_world(f.point(Real(0.5) * (lo + hi))),
                           n = cell.placement.to_world_direction(f.normal());
                Real reach = 0;
                Vec3 box_lo = centre, box_hi = centre;
                for (const Vec2 st : f.polygon) {
                    const Vec3 p = cell.placement.to_world(f.point(st));
                    reach = std::max(reach, length(p - centre));
                    box_lo = {std::min(box_lo.x, p.x), std::min(box_lo.y, p.y), std::min(box_lo.z, p.z)};
                    box_hi = {std::max(box_hi.x, p.x), std::max(box_hi.y, p.y), std::max(box_hi.z, p.z)};
                }
                std::map<int, double> bound, said, hits;
                for (int k = 0; k < DRAWS; ++k) {
                    gaze::World::SourceDrawn d;
                    if (world.draw_source(centre, reach, n, (static_cast<Real>(k) + Real(0.5)) / DRAWS, &d)) {
                        bound[d.source.cell] = double(d.bound);
                        said[d.source.cell] = double(d.probability);
                        hits[d.source.cell] += 1.0 / DRAWS;
                    }
                }
                for (const auto& [l, share] : hits) {
                    drift = std::max(drift, std::fabs(share - said[l]));
                }
                std::vector<gaze::World::SourceItem> without_extent;
                world.narrow_toward(box_lo, box_hi, &without_extent);
                narrow += static_cast<long>(without_extent.size());
                listed += static_cast<long>(bound.size());
                ++faces;
                for (int l = 0; l < cells; ++l) {
                    const UnifiedCell& lamp = carrier.cell(l);
                    if (lamp.abilities.has(Ability::EMPTY) || !lamp.source.toward || l == c) {
                        continue;
                    }
                    double brightest = 0;
                    for (int p = 0; p < POINTS * POINTS; ++p) {
                        const Vec2 st{lo.x + (hi.x - lo.x) * (static_cast<Real>(p % POINTS) + Real(0.5)) / POINTS,
                                      lo.y + (hi.y - lo.y) * (static_cast<Real>(p / POINTS) + Real(0.5)) / POINTS};
                        const Vec3 x = cell.placement.to_world(f.point(st));
                        double E = 0;
                        for (int k = 0; k < SIDE * SIDE; ++k) {
                            const Vec2 u{(static_cast<Real>(k % SIDE) + Real(0.5)) / SIDE,
                                         (static_cast<Real>(k / SIDE) + Real(0.5)) / SIDE};
                            const SourceToward t = lamp.source.toward(lamp.placement.to_local(x), u);
                            if (!(t.density > 0)) {
                                continue;
                            }
                            const Vec3 to = lamp.placement.to_world(t.point) - x;
                            const Real r2 = dot(to, to);
                            const Vec3 d = (1 / std::sqrt(r2)) * to;
                            const Real cx = dot(n, d), cl = -dot(lamp.placement.to_world_direction(t.normal), d);
                            const bool angle = t.measure == DensityMeasure::SOLID_ANGLE;
                            if (cx > 0 && (angle || cl > 0)) {
                                E += double(largest(t.radiance) * cx * (angle ? Real(1) : cl / r2) / t.density);
                            }
                        }
                        brightest = std::max(brightest, E / (SIDE * SIDE));
                    }
                    if (brightest > 0) {
                        ++pairs;
                        unlisted += bound.count(l) ? 0 : 1;
                        worst = std::max(worst, bound.count(l) ? brightest / bound[l] : 0.0);
                    }
                }
            }
        }
        const double all = double(std::max(1L, faces));
        std::printf(
            "index of the sources: %.2f drawn a face; %ld pairs of a face and a lamp with light, %ld never drawn in "
            "%d, the largest irradiance over its bound %.4f; a draw's frequency less its probability at most %.2e; "
            "without extent %.2f a face\n",
            double(listed) / all, pairs, unlisted, DRAWS, worst, drift, double(narrow) / all);
    }

    // The assets made by a world over the cells as `move` places them, every one asked for.
    template <class Move>
    long made_after(setup::GazeScene scene, const FieldBuildCounts& builder, gaze::AssetStore& store, Move move) {
        for (UnifiedCell& cell : scene.cells) {
            move(cell.placement);
        }
        const Carrier carrier(scene.pointers());
        gaze::World world(carrier, builder, setup::CUT_SIDE, store);
        for (int c = 0; c < carrier.count(); ++c) {
            if (carrier.cell(c).geometry.has_region()) {
                world.asset(c);
            }
        }
        return world.counts().assets;
    }

    void test_store(const std::string& name, int n, int K, const FieldBuildCounts& builder, gaze::AssetStore& store) {
        const auto about = [](Vec3 v) {
            return Vec3{Real(0.6) * v.x + Real(0.8) * v.z, v.y, Real(0.6) * v.z - Real(0.8) * v.x};
        };
        const auto stay = [](Placement&) {};
        const auto shift = [](Placement& p) { p.origin = p.origin + Vec3{Real(0.37), Real(-1.13), Real(2.71)}; };
        const auto turn = [&](Placement& p) {
            for (Vec3& a : p.axis) {
                a = about(a);
            }
            p.origin = about(p.origin);
        };
        const auto fresh = [&] { return setup::gaze_scene(name, n, K, builder); };
        std::printf(
            "assets made by a second world with the store: the scene made anew %ld, all moved %ld, all turned %ld\n",
            made_after(fresh(), builder, store, stay), made_after(fresh(), builder, store, shift),
            made_after(fresh(), builder, store, turn));
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    setup::Arguments given;
    if (!setup::take_arguments(argc, argv, {"SCENE n K [again]", 4, {}}, &given)) {
        return 2;
    }
    if (given.positional.size() < 3) {
        std::fprintf(stderr, "usage: gaze_world SCENE n K [again]\n");
        return 2;
    }
    const std::string name = given.positional[0];
    const int n = std::stoi(given.positional[1]), K = std::stoi(given.positional[2]);
    FieldBuildCounts builder;
    builder.l_p = 2;
    builder.l_d = 2;
    builder.max_events = 64;
    builder.stream = 1;
    setup::GazeScene scene = setup::gaze_scene(name, n, K, builder);
    const int cells = static_cast<int>(scene.cells.size());
    const Carrier carrier(scene.pointers());
    gaze::AssetStore store;
    auto t = Clock::now();
    gaze::World world(carrier, builder, setup::CUT_SIDE, store);
    const double built = since(t);
    // The assembly of all cells: the table with one node a square, for the entries alone.
    t = Clock::now();
    const AssembledScene all = assemble(scene.cells, 1, 1, setup::CUT_SIDE, 0);
    const double whole = since(t);

    double cutting = 0, making = 0, slowest = 0;
    std::map<int, const gaze::Asset*> assets;
    for (int c = 0; c < cells; ++c) {
        if (!scene.cells[static_cast<std::size_t>(c)].geometry.has_region()) {
            continue;
        }
        t = Clock::now();
        world.touching(c);
        const double cut = since(t);
        cutting += cut;
        slowest = std::max(slowest, cut);
        t = Clock::now();
        assets[c] = &world.asset(c);
        making += since(t);
    }
    long entries = 0, touching = 0, most = 0, above = 0, privates = 0, by_lines = 0;
    int wrong = 0, wrong_across = 0, row_cell = -1;
    double row = 0, measure = 0, through = 0, turning = 0, power = 0, sent = 0, held = 0, missed = 0, home = 0,
           kappa = 0;
    for (const auto& [c, a] : assets) {
        const std::string what = difference(a->entries, all.cell_entries[static_cast<std::size_t>(c)]);
        if (!what.empty()) {
            ++wrong;
            std::printf("cell %d (%s): %s differs from the assembly's\n", c,
                        scene.names[static_cast<std::size_t>(c)].c_str(), what.c_str());
            continue;
        }
        const std::vector<int>& touch = world.touching(c);
        touching += static_cast<long>(touch.size());
        most = std::max(most, static_cast<long>(touch.size()));
        wrong_across += across_that_differ(all, c, world);
        entries += a->entries.in_count();
        if (double(a->largest_row) > row) {
            row = double(a->largest_row);
            row_cell = c;
        }
        above += a->rows_above_one;
        by_lines += a->emits_by_lines ? 1 : 0;
        missed = std::max(missed, double(a->turned_missed));
        for (const PrivateSet& s : a->broad.sets) {
            privates += s.count;
        }
        for (const gaze::RowTable& r : a->turned_incident) {
            for (std::size_t k = 0; k < r.vals.size(); ++k) {
                home += double(a->entries.in_measure[static_cast<std::size_t>(r.cols[k])] * mean(r.vals[k]));
            }
        }
        for (std::size_t j = 0; j < a->through_share.size(); ++j) {
            const double nu = double(a->entries.out_measure[j]), phi = double(a->through_share[j]);
            measure += nu;
            through += nu * phi;
            turning += a->turns[j] ? nu * phi : 0.0;
            if (phi < 1 - double(numerics().gaze_row_excess)) {
                kappa = std::max(kappa, double(largest(a->reflected_share[j])) / (1 - phi));
            }
            sent += double(mean(a->emitted_out[j]));
        }
        for (const auto& s : a->emitted_private) {
            for (const Colour v : s) {
                held += double(mean(v));
            }
        }
        const UnifiedCell& cell = scene.cells[static_cast<std::size_t>(c)];
        if (cell.source.present()) {
            power += double(mean(cell.source.bounds.power));
        }
    }
    std::printf("%s: cells %zu, in-entries %ld, private unknowns %ld, assets made %ld\n", name.c_str(), assets.size(),
                entries, privates, world.counts().assets);
    std::printf("entries: cells that differ from the assembly's %d, pieces whose other side (or cells whose touching "
                "cells) differ %d\n",
                wrong, wrong_across);
    std::printf(
        "touching cells: %.2f a cell, at most %ld; seconds: the indices %.3f, the cuts %.3f (the slowest %.3f), "
        "the assets %.3f; the assembly of all with a coarse table %.3f\n",
        double(touching) / double(std::max<std::size_t>(1, assets.size())), most, built, cutting, slowest, making,
        whole);
    std::printf(
        "of the out-entries' measure: through %.4f, of the whole at entries that turn light %.4f; (B2) largest row "
        "%.4f (cell %d), above 1: %ld; kappa %.3f\n",
        through / measure, turning / measure, row, row_cell, above, kappa);
    std::printf(
        "turned onto the cell's own uniform sides %.2e of the measure; turned light not found by its lines, at most "
        "%.2e of a cell's\n",
        home / measure, missed);
    std::printf(
        "emission: power stated %.6g, held by the private unknowns %.6g, sent through the faces %.6g; cells whose "
        "source is in its lines alone %ld\n",
        power, held, sent, by_lines);
    test_space(carrier, world, cells);
    test_sources(carrier, world, cells);
    if (given.positional.size() > 3) {
        test_store(name, n, K, builder, store);
    }
    return 0;
}

int main(int argc, char** argv) {
    return setup::run_program(program_main, argc, argv);
}
