// gaze_raster SCENE n K [faces] [reference]: what the entries of a face see by the raster on a lattice of points
// (backend/gaze look_raster) beside the exact division of each piece (World::divide). `faces`: how many faces are
// taken, evenly from all exposed ones. The truth is the division at `reference` directions a side of a square. Printed
// for the division and for the raster, by directions a side and points a side of a grid cell: the L1 distance of an
// entry's measures by piece seen, over its measure; the same of the sums over the entries of a face, where the noise
// of single points is gone; and the microseconds a direction of a face takes on one thread.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "../../../src/backend/gaze/look/look_raster.hpp"
#include "../../common/arguments.hpp"
#include "../../common/entry.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "gaze_scene.hpp"

using namespace bolt;

namespace {

    using Clock = std::chrono::steady_clock;
    // By (cell, piece) seen, (-1, 0) the sky and (-1, 1) lost: the share of an entry's measure.
    using Shares = std::map<std::pair<int, int>, double>;
    // By in-entry of the face.
    using Look = std::map<int, Shares>;

    // One face: its exposed pieces.
    struct Sample {
        gaze::Face face;
        std::vector<int> pieces;
        std::vector<char> asked;
    };

    struct Taken {
        std::vector<Look> looks;
        double seconds = 0;
        long directions = 0;
    };

    template <class Each>
    Taken over_directions(gaze::World& world, const std::vector<Sample>& samples, int side, Each each) {
        Taken out;
        for (const Sample& s : samples) {
            const UnifiedCell& cell = world.cell(s.face.cell);
            const Frame frame = cell.geometry.faces[static_cast<std::size_t>(s.face.face)].frame();
            const int K = cell.geometry.K, all = K * side;
            Look look;
            const auto t = Clock::now();
            for (int k = 0; k < all * all; ++k) {
                const int a = k % all, b = k / all;
                each(
                    s, a / side + K * (b / side), k,
                    [&](Vec2 at) {
                        return Real(-1) *
                               face_square_direction(frame,
                                                     {(static_cast<Real>(a) + at.x) / static_cast<Real>(all),
                                                      (static_cast<Real>(b) + at.y) / static_cast<Real>(all)},
                                                     false);
                    },
                    &look);
            }
            out.seconds += std::chrono::duration<double>(Clock::now() - t).count();
            out.directions += all * all;
            out.looks.push_back(std::move(look));
        }
        return out;
    }

    Taken by_division(gaze::World& world, const std::vector<Sample>& samples, int side) {
        return over_directions(world, samples, side, [&](const Sample& s, int square, int, auto direction, Look* look) {
            const Vec3 d = world.cell(s.face.cell).placement.to_world_direction(direction(Vec2{Real(0.5), Real(0.5)}));
            for (const int p : s.pieces) {
                const gaze::World::Division v = world.divide(s.face.cell, p, d);
                Shares& to =
                    (*look)[world.asset(s.face.cell).entries.in_group[static_cast<std::size_t>(p)].first + square];
                const double each = 1.0 / (side * side);
                for (const auto& m : v.met) {
                    to[{m.cell, m.piece}] += each * double(m.share);
                }
                to[{-1, 0}] += each * double(v.sky);
                to[{-1, 1}] += each * double(v.lost);
            }
        });
    }

    Taken by_raster(gaze::World& world, const std::vector<Sample>& samples, int side, int points, bool shifted,
                    int again = 0) {
        std::map<gaze::Face, std::unique_ptr<gaze::FaceRaster>> rasters;
        for (const Sample& s : samples) {
            rasters[s.face] =
                std::make_unique<gaze::FaceRaster>(world, s.face, std::vector{gaze::RasterLevel{points, 0}});
        }
        std::vector<int> count;
        return over_directions(
            world, samples, side, [&](const Sample& s, int square, int number, auto direction, Look* look) {
                const std::uint64_t key =
                    mix64(mix64(static_cast<std::uint64_t>(s.face.cell * 64 + s.face.face)) ^
                          static_cast<std::uint64_t>(number) ^ mix64(static_cast<std::uint64_t>(again)));
                const auto u = [&](std::uint64_t what) { return keyed_uniform(key, 0, 0, what); };
                const Vec3 d = direction(shifted ? Vec2{u(3), u(4)} : Vec2{Real(0.5), Real(0.5)});
                gaze::FaceRaster& raster = *rasters.at(s.face);
                raster.along(d, {u(1), u(2)}, {s.asked});
                const std::vector<gaze::LookPoint>& found = raster.points(0);
                count.assign(s.asked.size(), 0);
                for (const gaze::LookPoint& p : found) {
                    ++count[static_cast<std::size_t>(p.piece)];
                }
                for (const gaze::LookPoint& p : found) {
                    const double w = 1.0 / (side * side * count[static_cast<std::size_t>(p.piece)]);
                    Shares& to =
                        (*look)[world.asset(s.face.cell).entries.in_group[static_cast<std::size_t>(p.piece)].first +
                                square];
                    to[p.cell < 0          ? std::pair(-1, 0)
                       : p.piece_there < 0 ? std::pair(-1, 1)
                                           : std::pair(p.cell, p.piece_there)] += w;
                }
            });
    }

    double apart(const Shares& a, const Shares& b) {
        double sum = 0;
        for (const auto& [k, w] : a) {
            const auto at = b.find(k);
            sum += std::fabs(w - (at == b.end() ? 0.0 : at->second));
        }
        for (const auto& [k, w] : b) {
            sum += a.count(k) ? 0.0 : std::fabs(w);
        }
        return sum;
    }

    void print(const std::string& what, const Taken& t, const Taken& truth) {
        double entry = 0, face = 0, lost = 0, worst = 0;
        long entries = 0;
        for (std::size_t s = 0; s < t.looks.size(); ++s) {
            Shares mine, theirs;
            for (const auto& [i, shares] : t.looks[s]) {
                const Shares& reference = truth.looks[s].at(i);
                entry += apart(shares, reference);
                ++entries;
                double all = 0;
                for (const auto& [k, w] : shares) {
                    mine[k] += w / double(t.looks[s].size());
                    all += w;
                    lost += k == std::pair(-1, 1) ? w : 0.0;
                }
                worst = std::max(worst, std::fabs(all - 1));
                for (const auto& [k, w] : reference) {
                    theirs[k] += w / double(t.looks[s].size());
                }
            }
            face += apart(mine, theirs);
        }
        std::printf(
            "%-34s L1 an entry %.4f, a face %.4f; lost %.1e, largest row off by %.1e; %.1f us a direction of a face\n",
            what.c_str(), entry / double(entries), face / double(t.looks.size()), lost / double(entries), worst,
            1e6 * t.seconds / double(t.directions));
        std::fflush(stdout);
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    setup::Arguments given;
    if (!setup::take_arguments(argc, argv, {"SCENE n K [faces] [reference]", 5, {}}, &given)) {
        return 2;
    }
    if (given.positional.size() < 3) {
        std::fprintf(stderr, "usage: gaze_raster SCENE n K [faces] [reference]\n");
        return 2;
    }
    const auto number = [&](std::size_t k, int otherwise) {
        return given.positional.size() > k ? std::stoi(given.positional[k]) : otherwise;
    };
    FieldBuildCounts builder;
    builder.max_events = 64;
    const setup::GazeScene scene = setup::gaze_scene(given.positional[0], number(1, 8), number(2, 4), builder);
    const Carrier carrier(scene.pointers());
    gaze::AssetStore store;
    gaze::World world(carrier, builder, setup::CUT_SIDE, store);
    std::vector<gaze::Face> all;
    for (int c = 0; c < carrier.count(); ++c) {
        for (int f = 0; f < static_cast<int>(carrier.cell(c).geometry.faces.size()); ++f) {
            all.push_back({c, f});
        }
    }
    const int wanted = number(3, 24);
    std::vector<Sample> samples;
    for (int k = 0; k < wanted; ++k) {
        Sample s;
        s.face = all[all.size() * static_cast<std::size_t>(k) / static_cast<std::size_t>(wanted)];
        const std::vector<EntryPiece>& pieces = world.asset(s.face.cell).entries.pieces;
        s.asked.assign(pieces.size(), 0);
        for (std::size_t p = 0; p < pieces.size(); ++p) {
            if (pieces[p].face == s.face.face && world.piece_across(s.face.cell, static_cast<int>(p)).cell < 0) {
                s.pieces.push_back(static_cast<int>(p));
                s.asked[p] = 1;
            }
        }
        if (!s.pieces.empty()) {
            samples.push_back(std::move(s));
        }
    }
    const int reference = number(4, 12);
    std::printf("%s: %zu faces; the truth: the division at %d x %d directions a square\n", given.positional[0].c_str(),
                samples.size(), reference, reference);
    std::fflush(stdout);
    const Taken truth = by_division(world, samples, reference);
    for (const int side : {2, 4}) {
        print("division, directions " + std::to_string(side), by_division(world, samples, side), truth);
        for (const int points : {1, 2, 3, 4}) {
            for (const bool shifted : {false, true}) {
                print("raster, directions " + std::to_string(side) + (shifted ? " shifted" : "") + ", points " +
                          std::to_string(points),
                      by_raster(world, samples, side, points, shifted), truth);
            }
        }
    }
    // The mean over many keys of the shifted points and directions: what is left is the raster's bias.
    constexpr int KEYS = 64;
    Taken mean = by_raster(world, samples, 4, 2, true);
    for (int k = 1; k < KEYS; ++k) {
        const Taken one = by_raster(world, samples, 4, 2, true, k);
        for (std::size_t s = 0; s < samples.size(); ++s) {
            for (const auto& [i, shares] : one.looks[s]) {
                for (const auto& [seen, w] : shares) {
                    mean.looks[s][i][seen] += w;
                }
            }
        }
    }
    for (Look& look : mean.looks) {
        for (auto& [i, shares] : look) {
            for (auto& [seen, w] : shares) {
                w /= KEYS;
            }
        }
    }
    print("raster, directions 4 shifted, points 2, mean of 64 keys", mean, truth);
    return 0;
}

int main(int argc, char** argv) {
    return setup::run_program(program_main, argc, argv);
}
