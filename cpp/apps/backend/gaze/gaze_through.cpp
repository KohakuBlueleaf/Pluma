// gaze_through [lines] [n] [K] [looks] [side] [points]: what comes through (docs/gaze.md 5) against lines followed
// by hand. Two rooms, each with one thing light comes through, and an answer that asks no cell:
//   the glass ball of `room_glass`: the entries of a wall look at the ball's box; by hand a line is a straight line,
//     the box, the sphere with Fresnel's reflectance and Snell's refraction, chord by chord, and the room's planes;
//   the doorway of `blog_nextroom`: the entries of the far wall look at the wall with the opening; by hand a line meets
//     the nearest triangle of the scene.
// Printed for each: the measure that comes through, by the shares phi of the look and by hand, and where it comes from
// (the measure that ends on each cell or side of the room) by the look's lines and by hand, with the standard errors
// of the hand's lines.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "../../common/arguments.hpp"
#include "../../common/entry.hpp"
#include "bolt/backend/gaze/look.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "gaze_scene.hpp"

using namespace bolt;

namespace {

    using Ends = std::map<int, double>;  // measure by where it ends

    struct Result {
        double measure = 0, through = 0;
        Ends ends, error;
        // By in-entry: the measure that comes through, and (the look) what one line of it carries by where it ends.
        std::map<int, double> of_entry;
        std::map<int, Ends> share_of_entry;
        gaze::LookCounts done;
    };

    // The pieces that look into the room and not into a wall that touches.
    bool exposed(gaze::World& world, int cell, int piece) {
        return world.piece_across(cell, piece).cell < 0;
    }

    // The exposed entries of one face, looked from by the gaze; `side_of` names the end of a line by its cell.
    template <class SideOf>
    Result by_look(gaze::World& world, gaze::Face face, gaze::GazeCounts counts, int looks, SideOf side_of) {
        Result out;
        const gaze::Asset& a = world.asset(face.cell);
        std::vector<gaze::Port> in;
        for (const int i : a.face_in[static_cast<std::size_t>(face.face)]) {
            if (exposed(world, face.cell, a.entries.in_ref[static_cast<std::size_t>(i)].piece)) {
                in.push_back({face.cell, i});
            }
        }
        // Independent looks of one line an entry, and their mean.
        std::vector<std::vector<gaze::Relation>> found(static_cast<std::size_t>(looks));
        std::vector<gaze::LookCounts> done(found.size());
#pragma omp parallel for schedule(dynamic)
        for (int k = 0; k < looks; ++k) {
            gaze::GazeCounts here = counts;
            here.stream = counts.stream + static_cast<std::uint64_t>(k);
            found[static_cast<std::size_t>(k)] =
                gaze::look_out(world, face, in, std::vector<Real>(in.size(), here.line_price), here,
                               &done[static_cast<std::size_t>(k)]);
        }
        for (std::size_t k = 0; k < found.size(); ++k) {
            out.done.add(done[k]);
            for (const gaze::Relation& r : found[k]) {
                const double through = double(r.through) / looks;
                out.through += through;
                out.of_entry[r.in.entry] += through;
                // In both rooms a line that went on has one end.
                for (const gaze::LineEnd& e : r.ends) {
                    out.ends[side_of(e.cell)] += through;
                    out.share_of_entry[r.in.entry][side_of(e.cell)] += through;
                }
            }
        }
        for (auto& [i, shares] : out.share_of_entry) {
            for (auto& [side, w] : shares) {
                w /= out.of_entry.at(i);
            }
        }
        out.measure = double(out.done.measure) / looks;
        return out;
    }

    // Lines uniform over the face's entries, each judged by `judge`: the side it ends on and its weight, side -1
    // for a line that does not come through.
    template <class Judge> Result by_hand(gaze::World& world, gaze::Face from, long lines, Judge judge) {
        Result out;
        const UnifiedCell& cell = world.cell(from.cell);
        const gaze::Asset& a = world.asset(from.cell);
        const int face_index = from.face;
        const FaceGeometry& f = cell.geometry.faces[static_cast<std::size_t>(face_index)];
        for (const int i : a.face_in[static_cast<std::size_t>(face_index)]) {
            if (exposed(world, from.cell, a.entries.in_ref[static_cast<std::size_t>(i)].piece)) {
                out.measure += double(a.entries.in_measure[static_cast<std::size_t>(i)]);
            }
        }
        // The face's pieces as triangles, by area.
        std::vector<std::array<Vec2, 3>> triangles;
        std::vector<int> piece_of;
        std::vector<double> before;
        double area = 0;
        for (std::size_t piece = 0; piece < a.entries.pieces.size(); ++piece) {
            const EntryPiece& p = a.entries.pieces[piece];
            if (p.face != face_index || !exposed(world, from.cell, static_cast<int>(piece))) {
                continue;
            }
            for (const Polygon& poly : p.polygons) {
                for (std::size_t k = 1; k + 1 < poly.size(); ++k) {
                    area += double(std::fabs(cross(poly[k] - poly[0], poly[k + 1] - poly[0]))) / 2;
                    triangles.push_back({poly[0], poly[k], poly[k + 1]});
                    before.push_back(area);
                    piece_of.push_back(static_cast<int>(piece));
                }
            }
        }
        std::map<int, double> square;
        for (std::uint64_t k = 0; k < static_cast<std::uint64_t>(lines); ++k) {
            const auto u = [k](std::uint64_t what) { return keyed_uniform(0x68616e64ULL, k, 0, what); };
            const std::size_t which =
                std::min(static_cast<std::size_t>(std::upper_bound(before.begin(), before.end(), double(u(5)) * area) -
                                                  before.begin()),
                         before.size() - 1);
            const std::array<Vec2, 3>& t = triangles[which];
            const Real root = std::sqrt(u(1));
            const Vec2 st = t[0] + root * ((1 - u(2)) * (t[1] - t[0]) + u(2) * (t[2] - t[0]));
            const Vec3 d = cell.placement.to_world_direction(face_square_direction(f.frame(), {u(3), u(4)}, true));
            // The in-entry of the line: the reversed direction's square.
            const int K = cell.geometry.K;
            const int entry = a.entries.in_group[static_cast<std::size_t>(piece_of[which])].first +
                              reversed_square(interval_of(u(3), K) + K * interval_of(u(4), K), K);
            for (const auto& [side, w] : judge(cell.placement.to_world(f.point(st)), d)) {
                out.ends[side] += w;
                square[side] += w * w;
                out.through += w;
                out.of_entry[entry] += w;
            }
        }
        const double each = out.measure / double(lines);
        out.through *= each;
        for (auto& [i, w] : out.of_entry) {
            w *= each;
        }
        for (auto& [side, w] : out.ends) {
            const double mean = w / double(lines);
            out.error[side] = out.measure * std::sqrt(std::max(double(0), square[side] / double(lines) - mean * mean) /
                                                      double(lines));
            w *= each;
        }
        return out;
    }

    void print(const char* what, const Result& look, const Result& hand, const std::vector<std::string>& names) {
        std::printf(
            "%s: of the measure %.4g comes through by the look %.5g, by hand %.5g; lines tried %ld, refused %ld, "
            "unknown %.3g; largest row %.1e\n",
            what, look.measure, look.through, hand.through, look.done.lines, look.done.lines_refused,
            double(look.done.unknown), double(look.done.largest_row));
        // The look's ends with every entry's amount taken from the hand's lines: what is left is the lines' own.
        Ends corrected;
        double all = 0, apart = 0;
        for (const auto& [i, shares] : look.share_of_entry) {
            const double by_hand = hand.of_entry.count(i) ? hand.of_entry.at(i) : 0.0;
            for (const auto& [side, w] : shares) {
                corrected[side] += w * by_hand;
                all += w * by_hand;
            }
        }
        for (const auto& [i, w] : look.of_entry) {
            apart += std::fabs(w - (hand.of_entry.count(i) ? hand.of_entry.at(i) : 0.0));
        }
        std::printf("    the amount entry by entry: L1 %.4f of it\n", apart / hand.through);
        std::map<int, int> sides;
        for (const auto& [s, w] : hand.ends) {
            sides[s] = 1;
        }
        for (const auto& [s, w] : look.ends) {
            sides[s] = 1;
        }
        for (const auto& [s, one] : sides) {
            const auto at = [s](const Ends& e) { return e.count(s) ? e.at(s) : 0.0; };
            std::printf("    from %-12s share by the look %.4f, by hand %.4f +- %.4f; by the look's lines with the "
                        "hand's amounts %.4f\n",
                        names[static_cast<std::size_t>(s)].c_str(), at(look.ends) / look.through,
                        at(hand.ends) / hand.through, at(hand.error) / hand.through, at(corrected) / all);
        }
    }

    // --- the glass ball by hand (the numbers of room_glass, arrangements.cpp) ---
    constexpr double W = 4, H = 3, D = 5, BOX_LO[3] = {0.7, 0, 1.7}, BOX_HI[3] = {1.7, 1, 2.7},
                     CENTRE[3] = {1.2, 0.5, 2.2}, RADIUS = 0.45, INDEX = 1.5;
    struct Dir {
        double v[3];
        double& operator[](int k) { return v[k]; }
        double operator[](int k) const { return v[k]; }
    };
    double dot3(const Dir& a, const Dir& b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }
    Dir along(const Dir& a, double t, const Dir& d) {
        return {{a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]}};
    }
    // A unit vector in the double's digits: a chain of chords would grow the error of its length.
    Dir unit(Dir a) {
        const double size = std::sqrt(dot3(a, a));
        for (int k = 0; k < 3; ++k) {
            a[k] /= size;
        }
        return a;
    }
    // The side of the room a line from inside it ends on: 0, 1 x; 2, 3 y; 4, 5 z.
    int room_side(const Dir& p, const Dir& d) {
        const double size[3] = {W, H, D};
        double best = INFINITY;
        int side = 0;
        for (int a = 0; a < 3; ++a) {
            if (d[a] != 0) {
                const double t = ((d[a] > 0 ? size[a] : 0) - p[a]) / d[a];
                if (t < best) {
                    best = t;
                    side = 2 * a + (d[a] > 0 ? 1 : 0);
                }
            }
        }
        return side;
    }
    double fresnel(double ci, double ct, double ni, double nt) {
        const double s = (ni * ci - nt * ct) / (ni * ci + nt * ct), p = (nt * ci - ni * ct) / (nt * ci + ni * ct);
        return 0.5 * (s * s + p * p);
    }
    std::vector<std::pair<int, double>> ball_line(Vec3 from, Vec3 towards) {
        const Dir o{{double(from.x), double(from.y), double(from.z)}};
        const Dir d = unit({{double(towards.x), double(towards.y), double(towards.z)}});
        double t0 = 0, t1 = INFINITY;
        for (int a = 0; a < 3; ++a) {
            double x = (BOX_LO[a] - o[a]) / d[a], y = (BOX_HI[a] - o[a]) / d[a];
            if (x > y) {
                std::swap(x, y);
            }
            t0 = std::max(t0, x);
            t1 = std::min(t1, y);
        }
        if (!(t0 < t1)) {
            return {};  // the line passes beside the box: a wall is what the entry sees first
        }
        const Dir c{{o[0] - CENTRE[0], o[1] - CENTRE[1], o[2] - CENTRE[2]}};
        const double b = dot3(c, d), disc = b * b - dot3(c, c) + RADIUS * RADIUS;
        if (!(disc > 0)) {
            return {{room_side(o, d), 1.0}};
        }
        const double t = -b - std::sqrt(disc);
        Dir p = along(o, t, d),
            n{{(p[0] - CENTRE[0]) / RADIUS, (p[1] - CENTRE[1]) / RADIUS, (p[2] - CENTRE[2]) / RADIUS}};
        std::vector<std::pair<int, double>> out;
        const double ci = -dot3(d, n), ct = std::sqrt(1 - (1 - ci * ci) / (INDEX * INDEX)),
                     F = fresnel(ci, ct, 1, INDEX);
        out.push_back({room_side(p, along(d, 2 * ci, n)), F});
        Dir in;
        for (int a = 0; a < 3; ++a) {
            in[a] = d[a] / INDEX + (ci / INDEX - ct) * n[a];
        }
        double weight = 1 - F;
        // The chain ends by its weight, or after so many chords (a grazing line, whose weight is near nothing).
        for (int chord = 0; chord < 4096 && weight > 1e-7; ++chord) {
            // The chord to the far side of the sphere; there a part leaves and the rest is reflected.
            const Dir r{{p[0] - CENTRE[0], p[1] - CENTRE[1], p[2] - CENTRE[2]}};
            p = along(p, -2 * dot3(r, in), in);
            for (int a = 0; a < 3; ++a) {
                n[a] = p[a] - CENTRE[a];
            }
            n = unit(n);
            const double inside = dot3(in, n),
                         outside = std::sqrt(std::max(double(0), 1 - INDEX * INDEX * (1 - inside * inside)));
            Dir leaves;
            for (int a = 0; a < 3; ++a) {
                leaves[a] = INDEX * in[a] + (outside - INDEX * inside) * n[a];
            }
            const double R = fresnel(inside, outside, INDEX, 1);
            out.push_back({room_side(p, leaves), weight * (1 - R)});
            weight *= R;
            in = unit(along(in, -2 * inside, n));
        }
        return out;
    }

    void glass(long lines, int looks, gaze::GazeCounts counts, int n, int K) {
        FieldBuildCounts builder;
        builder.l_p = 4;
        builder.l_d = 4;
        builder.max_events = 64;
        builder.stream = 3;
        const setup::GazeScene scene = setup::gaze_scene("room_glass", n, K, builder);
        const Carrier carrier(scene.pointers());
        gaze::AssetStore store;
        gaze::World world(carrier, builder, setup::CUT_SIDE, store);
        // The arrangement's cells: the floor, four ceiling boxes, the panel, the walls at x = 0 and x = 4, z = 5 and z
        // = 0.
        const auto side_of = [](int c) { return c == 0 ? 2 : c <= 5 ? 3 : c == 6 ? 0 : c == 7 ? 1 : c == 8 ? 5 : 4; };
        const std::vector<std::string> names{"wall x = 0", "wall x = 4", "floor",
                                             "ceiling",    "wall z = 0", "wall z = 5"};
        for (const auto& [face, what] : {std::pair(gaze::Face{7, 0}, "ball seen from the wall x = 4"),
                                         std::pair(gaze::Face{5, 2}, "ball seen from the lamp's panel")}) {
            const Result look = by_look(world, face, counts, looks, side_of);
            print(what, look, by_hand(world, face, lines, ball_line), names);
        }
    }

    void doorway(long lines, int looks, gaze::GazeCounts counts, int n, int K) {
        FieldBuildCounts builder;
        builder.max_events = 64;
        const auto scene = std::make_shared<const Scene>(load_scene("blog_nextroom", 16, 16));
        const setup::GazeScene cells = setup::gaze_scene("blog_nextroom", n, K, builder);
        const Carrier carrier(cells.pointers());
        gaze::AssetStore store;
        gaze::World world(carrier, builder, setup::CUT_SIDE, store);
        const Ownership own = own_scene(*scene);
        // The first triangle a line meets: the cell that owns it.
        const auto first_owner = [&](Vec3 o, Vec3 d) {
            Real best = INFINITY;
            int owner = -1;
            for (std::size_t c = 0; c < own.cells.size(); ++c) {
                for (const Piece& t : own.cells[c]) {
                    const Vec3 e1 = t.p[1] - t.p[0], e2 = t.p[2] - t.p[0], q = cross(d, e2);
                    const Real det = dot(e1, q);
                    if (!(det > 0)) {
                        continue;  // from behind, or along it
                    }
                    const Vec3 s = o - t.p[0], r = cross(s, e1);
                    const Real a = dot(s, q) / det, b = dot(d, r) / det, at = dot(e2, r) / det;
                    if (a >= 0 && b >= 0 && a + b <= 1 && at > 0 && at < best) {
                        best = at;
                        owner = static_cast<int>(c);
                    }
                }
            }
            return owner;
        };
        // The face of the cell `name` that looks along `axis`.
        const auto face_of = [&](const std::string& name, Vec3 axis) {
            for (std::size_t c = 0; c < cells.names.size(); ++c) {
                if (cells.names[c] == name) {
                    const UnifiedCell& cell = cells.cells[c];
                    for (std::size_t f = 0; f < cell.geometry.faces.size(); ++f) {
                        if (dot(cell.placement.to_world_direction(cell.geometry.faces[f].normal()), axis) >
                            Real(0.99)) {
                            return gaze::Face{static_cast<int>(c), static_cast<int>(f)};
                        }
                    }
                }
            }
            throw std::invalid_argument("blog_nextroom has no cell " + name);
        };
        for (std::size_t c = 0; c < cells.names.size(); ++c) {
            std::printf("%zu %s; ", c, cells.names[c].c_str());
        }
        std::printf("\n");
        for (const auto& [name, axis] : {std::pair("right", Vec3{-1, 0, 0}), std::pair("crate", Vec3{-1, 0, 0})}) {
            const gaze::Face face = face_of(name, axis);
            const Result look = by_look(world, face, counts, looks, [](int c) { return c; });
            const Result hand = by_hand(world, face, lines, [&](Vec3 o, Vec3 d) {
                CarrierHit hit;
                std::vector<std::pair<int, double>> out;
                const int owner = first_owner(o, d);
                if (carrier.first_region(o, d, face.cell, 0, &hit) && owner >= 0 && owner != hit.cell) {
                    out.push_back({owner, 1.0});
                }
                return out;
            });
            print(name, look, hand, cells.names);
        }
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    setup::Arguments given;
    if (!setup::take_arguments(argc, argv, {"[lines] [n] [K] [looks] [side] [points]", 6, {}}, &given)) {
        return 2;
    }
    const auto number = [&](std::size_t k, long otherwise) {
        return given.positional.size() > k ? std::stol(given.positional[k]) : otherwise;
    };
    gaze::GazeCounts counts;
    counts.look_side = static_cast<int>(number(4, 4));
    counts.line_price = 1;
    const int looks = static_cast<int>(number(3, 64));
    counts.max_tries = 256;
    counts.look_points = static_cast<int>(number(5, 2));
    counts.line_steps = 64;
    counts.branch_target = Real(1e-3);
    counts.stream = 7;
    const long lines = number(0, 400000);
    const int n = static_cast<int>(number(1, 8)), K = static_cast<int>(number(2, 4));
    glass(lines, looks, counts, n, K);
    std::fflush(stdout);
    doorway(std::max(1L, lines / 16), looks, counts, n, K);  // (every triangle a line)
    return 0;
}

int main(int argc, char** argv) {
    return setup::run_program(program_main, argc, argv);
}
