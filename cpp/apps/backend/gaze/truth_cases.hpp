// Situations on cells made by hand whose light is a closed form or a short calculation (docs/gaze.md 9). Each
// is a list of unified cells, a camera, and the radiance that must LEAVE a point of certain faces; the
// calculation stands above each. Lengths are the scene's; y is up; L is a radiance, rho an albedo. `share(P)`
// below is the view share of a polygon P from a point (closed_forms.hpp): its irradiance with radiance 1, over pi,
// so that a Lambert surface of albedo rho that sees P with radiance L sends out rho L share(P).
// Header only.
#pragma once

#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "bolt/backend/carry/camera.hpp"
#include "bolt/frontend/empty/empty_space.hpp"
#include "bolt/frontend/handmade/cells.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"
#include "chain_model.hpp"
#include "closed_forms.hpp"
#include "sky_forms.hpp"

namespace bolt::truth {

    constexpr int MINUS_X = 0, PLUS_X = 1, MINUS_Y = 2, PLUS_Y = 3, MINUS_Z = 4, PLUS_Z = 5;

    constexpr Real EVERYWHERE = std::numeric_limits<Real>::max();

    // The counts of a case's cells, and those of its own calculation: the directions a side for the glass ball.
    struct CaseCounts {
        int n = 0, K = 0;
        int ball_side = 0;
        FieldBuildCounts passage;
    };

    // A face whose leaving light is known; of a wall that reaches past the room, on the pieces with their middle in
    // the box [lo, hi] (a slab's rim lies under its neighbours and sees only them).
    struct KnownFace {
        std::string name;
        int cell = -1, face = -1;
        std::function<Colour(Vec3)> leaving;
        Vec3 lo{-EVERYWHERE, -EVERYWHERE, -EVERYWHERE}, hi{EVERYWHERE, EVERYWHERE, EVERYWHERE};
        // The channels the calculation holds for (the others are left out).
        std::array<bool, 3> channels{true, true, true};
        // What leaves it while no side is asked, where that is another light: that of the sources alone, by one bounce.
        std::function<Colour(Vec3)> held{};
        bool holds(Vec3 x) const {
            return x.x >= lo.x && x.x <= hi.x && x.y >= lo.y && x.y <= hi.y && x.z >= lo.z && x.z <= hi.z;
        }
    };

    struct TruthCase {
        std::string name, calculation;
        std::vector<UnifiedCell> cells;
        std::vector<std::string> names;
        CarryCamera camera;
        std::vector<KnownFace> known;
        // The chain's panes, where the case is a chain (their cells are the first ones), and the share of a pane's
        // view of the next one that is a straight line's.
        std::vector<ChainPane> chain;
        Real straight = 1.0;
        // Where the case is a chain before a light that no pane is: the chain's panes, their cells the first ones, and
        // last one that stands for that light, with the mean radiance that arrives from it as what it emits; and
        // whether the cell after the panes is a clear pane that the light comes through.
        std::vector<ChainPane> before_light;
        bool clear_pane = false;
        // What arrives on the front of a chain's first pane.
        Colour before{};
        // Faces of other cells beside the chain, with the light that leaves them, the same at every price.
        struct Beside {
            int cell = -1, face = -1;
            Colour leaving{};
        };
        std::vector<Beside> beside;
        // A Lambert panel inside a cell, whose light no out-entry holds alone: its cell, area and what leaves it.
        struct Panel {
            int cell = -1;
            Real area = 0.0;
            Colour leaving{};
        } panel;
        // Whether the path tracer finds the emitters by its lines alone (their surfaces are large or behind a mirror,
        // an opening or glass) and not by a connection from each event.
        bool by_lines = false;
        // The triangles of a piece are cut in four this many times for the mean of the closed form over it, and once
        // less for the error of the second order, which the two together remove; their difference is printed.
        int mean_levels = 4;

        int add(const std::string& cell_name, HandmadeCell h, Vec3 lo, Vec3 hi) {
            h.cell.placement.origin = 0.5 * (lo + hi);
            cells.push_back(std::move(h.cell));
            names.push_back(cell_name);
            return static_cast<int>(cells.size()) - 1;
        }
    };

    namespace case_parts {

        constexpr Real T = 0.2;  // the walls' thickness

        inline Colour grey(Real v) {
            return {v, v, v};
        }
        inline Colour over(Colour a, Colour b) {
            return {a.x / b.x, a.y / b.y, a.z / b.z};
        }

        inline int lambert(TruthCase& c, const std::string& name, const CaseCounts& k, Vec3 lo, Vec3 hi,
                           const std::vector<int>& lit, Colour reflect, Colour emit, Colour transmit = {},
                           bool source_by_lines = false) {
            LambertFaces f;
            for (const int face : lit) {
                f.lit[static_cast<std::size_t>(face)] = true;
            }
            f.reflect = reflect;
            f.transmit = transmit;
            f.emit = emit;
            f.source_by_lines = source_by_lines;
            return c.add(name, lambert_box(0.5 * (hi - lo), k.n, k.K, f), lo, hi);
        }

        // A cell of triangles makes its tables by as many lines as the framework's builder is told to.
        inline KindChoice triangles_by(const CaseCounts& k) {
            KindChoice kind;
            kind.lattice.l_p = k.passage.l_p;
            kind.lattice.l_d = k.passage.l_d;
            return kind;
        }

        inline void look(TruthCase& c, Vec3 from, Vec3 at, Vec3 up, Real degrees) {
            c.camera.position = from;
            c.camera.forward = at - from;
            c.camera.up = up;
            c.camera.fov_x_degrees = degrees;
        }

        // The six walls of the closed room [lo, hi], each lit on its inner face; `skip` a wall left out, named by the
        // face it would look by (without the wall x+ the others end at hi.x: something else stands there).
        inline std::vector<int> room(TruthCase& c, const std::string& name, const CaseCounts& k, Vec3 lo, Vec3 hi,
                                     Colour rho, Colour emit, int skip = -1) {
            const Vec3 a = lo - Vec3{T, T, T}, b = hi + Vec3{skip == MINUS_X ? Real(0.0) : T, T, T};
            struct Wall {
                const char* name;
                Vec3 lo, hi;
                int face;
            };
            const Wall walls[6] = {{" floor", a, {b.x, lo.y, b.z}, PLUS_Y},
                                   {" ceiling", {a.x, hi.y, a.z}, b, MINUS_Y},
                                   {" wall x-", {a.x, lo.y, a.z}, {lo.x, hi.y, b.z}, PLUS_X},
                                   {" wall x+", {hi.x, lo.y, a.z}, {b.x, hi.y, b.z}, MINUS_X},
                                   {" wall z-", {lo.x, lo.y, a.z}, {hi.x, hi.y, lo.z}, PLUS_Z},
                                   {" wall z+", {lo.x, lo.y, hi.z}, {hi.x, hi.y, b.z}, MINUS_Z}};
            std::vector<int> made;
            for (const Wall& w : walls) {
                if (w.face != skip) {
                    made.push_back(lambert(c, name + w.name, k, w.lo, w.hi, {w.face}, rho, emit));
                }
            }
            return made;
        }

    }  // namespace case_parts

    // FACING. The floor (albedo a, emits e) and the ceiling (albedo b) of a room whose four sides are perfect
    // mirrors. A line that leaves one of them reaches the other, whatever the mirrors do to it on the way:
    //     L_floor = e + a L_ceiling,  L_ceiling = b L_floor   =>   L_floor = e / (1 - a b),  L_ceiling = b L_floor.
    // First channel e = 1, a = .5, b = .4: 1.25 and .5. The others: a b = .24 and .45.
    inline TruthCase facing(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "facing";
        c.calculation = "e / (1 - a b) and b e / (1 - a b): 1.25 and .5 in the first channel";
        const Colour e = grey(1.0), a{0.5, 0.3, 0.9}, b{0.4, 0.8, 0.5};
        const Real W = 2.0, H = 1.0;
        const int floor = lambert(c, "floor", k, {0.0, -T, 0.0}, {W, 0.0, W}, {PLUS_Y}, a, e);
        const int ceiling = lambert(c, "ceiling", k, {0.0, H, 0.0}, {W, H + T, W}, {MINUS_Y}, b, {});
        const auto mirror = [&](const char* name, Vec3 lo, Vec3 hi, int face) {
            c.add(name, mirror_slab(0.5 * (hi - lo), k.n, k.K, face, grey(1.0)), lo, hi);
        };
        mirror("mirror x-", {-T, -T, -T}, {0.0, H + T, W + T}, PLUS_X);
        mirror("mirror x+", {W, -T, -T}, {W + T, H + T, W + T}, MINUS_X);
        mirror("mirror z-", {0.0, -T, -T}, {W, H + T, 0.0}, PLUS_Z);
        mirror("mirror z+", {0.0, -T, W}, {W, H + T, W + T}, MINUS_Z);
        const Colour low = over(e, grey(1.0) - a * b), high = b * low;
        c.known.push_back({"floor", floor, PLUS_Y, [low](Vec3) { return low; }});
        c.known.push_back({"ceiling", ceiling, MINUS_Y, [high](Vec3) { return high; }});
        look(c, {0.9, 0.55, 0.8}, {1.3, 0.0, 1.1}, {0.0, 0.0, 1.0}, 80.0);
        return c;
    }

    // FURNACE. A closed room, every wall albedo rho and emission e. With L everywhere, L = e + rho L, so
    //     L = e / (1 - rho)     on every surface, at every place and in every direction.
    // What stands inside changes nothing if it keeps that balance: a box of albedo s that emits L (1 - s); a
    // mirror of weight 1 in a wall; a glass ball, which loses nothing. `what`: 0 the room alone, 1 with the box,
    // 2 with the box, the mirror and the ball.
    inline TruthCase furnace(const CaseCounts& k, int what) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = what == 0 ? "furnace" : what == 1 ? "furnace_box" : "furnace_all";
        c.calculation = "e / (1 - rho) = 2, 1.25, 5 on every surface";
        const Colour e = grey(1.0), rho{0.5, 0.2, 0.8}, L = over(e, grey(1.0) - rho);
        const Real W = 2.0, H = 1.5, D = 2.0;
        const auto same = [L](Vec3) { return L; };
        const std::vector<int> walls = room(c, "room", k, {0.0, 0.0, 0.0}, {W, H, D}, rho, e, what == 2 ? PLUS_Z : -1);
        const int faces[6] = {PLUS_Y, MINUS_Y, PLUS_X, MINUS_X, PLUS_Z, MINUS_Z};
        std::size_t w = 0;
        for (const int f : faces) {
            if (!(what == 2 && f == PLUS_Z)) {
                const int cell = walls[w++];
                c.known.push_back({c.names[static_cast<std::size_t>(cell)], cell, f, same, {0.0, 0.0, 0.0}, {W, H, D}});
            }
        }
        if (what >= 1) {
            const Colour s{0.1, 0.9, 0.4};
            // Its bottom too: between it and the floor under it the balance is the same.
            const std::vector<int> all{MINUS_X, PLUS_X, MINUS_Y, PLUS_Y, MINUS_Z, PLUS_Z};
            const int box = lambert(c, "box", k, {0.3, 0.0, 0.4}, {0.9, 0.7, 1.0}, all, s, L * (grey(1.0) - s));
            for (const int f : all) {
                c.known.push_back({"box face " + std::to_string(f), box, f, same});
            }
        }
        if (what == 2) {
            // The wall z- in four parts about the mirror [.6, 1.6] x [.4, 1.2].
            const auto part = [&](Vec3 lo, Vec3 hi) {
                const int cell = lambert(c, "room wall z-", k, lo, hi, {PLUS_Z}, rho, e);
                c.known.push_back({"wall z- part", cell, PLUS_Z, same});
            };
            part({0.0, 0.0, -T}, {W, 0.4, 0.0});
            part({0.0, 1.2, -T}, {W, H, 0.0});
            part({0.0, 0.4, -T}, {0.6, 1.2, 0.0});
            part({1.6, 0.4, -T}, {W, 1.2, 0.0});
            const Vec3 mlo{0.6, 0.4, -T}, mhi{1.6, 1.2, 0.0};
            c.add("mirror", mirror_slab(0.5 * (mhi - mlo), k.n, k.K, PLUS_Z, grey(1.0)), mlo, mhi);
            const Vec3 blo{1.1, 0.3, 0.5}, bhi{1.7, 0.9, 1.1};
            c.add("glass ball", glass_ball(0.5 * (bhi - blo), k.n, k.K, 0.27, 1.5), blo, bhi);
        }
        look(c, {1.7, 1.1, 1.8}, {0.7, 0.4, 0.3}, {0.0, 1.0, 0.0}, 75.0);
        return c;
    }

    // OPENING. The next room's walls are black and emit L; this room's walls are black but for the floor (rho). A
    // floor point x sees radiance L in every direction that passes the opening, the whole of its two rims (the wall
    // has a thickness and black jambs), and nothing elsewhere; the floor does not see itself and nothing comes back:
    //     L_floor(x) = rho L share(near rim seen through the far rim).
    inline TruthCase opening(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "opening";
        c.calculation = "rho L share(the opening), black walls";
        const Colour rho{0.6, 0.3, 0.9}, L{4.0, 5.0, 3.0};
        const Real X = 2.0, H = 1.5, D = 2.0, near = 0.0, far = -T;
        const Real y0 = 0.4, y1 = 1.1, z0 = 0.5, z1 = 1.3;
        const int floor = lambert(c, "floor", k, {0.0, -T, -T}, {X + T, 0.0, D + T}, {PLUS_Y}, rho, {});
        lambert(c, "ceiling", k, {0.0, H, -T}, {X + T, H + T, D + T}, {}, {}, {});
        lambert(c, "wall x+", k, {X, 0.0, -T}, {X + T, H, D + T}, {}, {}, {});
        lambert(c, "wall z-", k, {0.0, 0.0, -T}, {X, H, 0.0}, {}, {}, {});
        lambert(c, "wall z+", k, {0.0, 0.0, D}, {X, H, D + T}, {}, {}, {});
        lambert(c, "wall below the opening", k, {far, -T, -T}, {near, y0, D + T}, {}, {}, {});
        lambert(c, "wall above the opening", k, {far, y1, -T}, {near, H + T, D + T}, {}, {}, {});
        lambert(c, "wall before the opening", k, {far, y0, -T}, {near, y1, z0}, {}, {}, {});
        lambert(c, "wall behind the opening", k, {far, y0, z1}, {near, y1, D + T}, {}, {}, {});
        room(c, "next room", k, {far - Real(1.5), 0.0, 0.0}, {far, H, D}, {}, L, MINUS_X);
        const Corners near_rim = rectangle({near, y0, z0}, {near, y1, z1});
        const Corners far_rim = rectangle({far, y0, z0}, {far, y1, z1});
        c.known.push_back({"floor",
                           floor,
                           PLUS_Y,
                           [=](Vec3 x) {
                               const Corners seen = seen_through(x, far_rim, near_rim);
                               return view_share(x, {0.0, 1.0, 0.0}, seen) * (rho * L);
                           },
                           {0.0, 0.0, 0.0},
                           {X, H, D}});
        look(c, {1.8, 1.2, 1.0}, {0.7, 0.0, 1.0}, {0.0, 1.0, 0.0}, 60.0);
        return c;
    }

    // MIRROR. A lamp that faces up, beside a floor tile that sees only its body; above both a mirror of weight m that
    // faces down. The tile (rho) sees the lamp's image, at twice the mirror's height less the lamp's, through the
    // mirror's rectangle, and its own image; all else is black:
    //     L(x) = rho m (L_lamp share(lamp's image in the mirror) + mean(L) share(tile's image in the mirror)),
    // the second term, below a hundredth of the first, with the tile's mean light for its light.
    inline TruthCase mirror(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "mirror";
        c.calculation = "rho m L share(the lamp's image seen in the mirror), and the tile's own image";
        const Colour rho{0.6, 0.3, 0.9}, m{0.8, 0.9, 0.7}, L{10.0, 8.0, 12.0};
        const Real up = 1.5, top = 0.3;
        const Vec3 tile_lo{1.0, 0.0, 0.3}, tile_hi{2.0, 0.0, 1.3}, lamp_lo{-0.1, top, 0.4}, lamp_hi{0.5, top, 1.2};
        const Vec3 window_lo{0.2, up, 0.2}, window_hi{1.4, up, 1.4};
        const int tile = lambert(c, "tile", k, tile_lo - Vec3{0.0, T, 0.0}, tile_hi, {PLUS_Y}, rho, {});
        lambert(c, "lamp", k, {lamp_lo.x, 0.0, lamp_lo.z}, lamp_hi, {PLUS_Y}, {}, L);
        const Vec3 mirror_hi = window_hi + Vec3{0.0, T, 0.0};
        c.add("mirror", mirror_slab(0.5 * (mirror_hi - window_lo), k.n, k.K, MINUS_Y, m), window_lo, mirror_hi);
        const auto image = [up](Vec3 p) { return Vec3{p.x, Real(2.0) * up - p.y, p.z}; };
        const Corners window = rectangle(window_lo, window_hi);
        const Corners lamp_image = rectangle(image(lamp_lo), image(lamp_hi));
        const Corners tile_image = rectangle(image(tile_lo), image(tile_hi));
        const Vec3 n{0.0, 1.0, 0.0};
        const auto first = [=](Vec3 x) {
            return view_share(x, n, seen_through(x, lamp_image, window)) * (rho * m * L);
        };
        const Colour mean =
            mean_over({{tile_lo.x, tile_lo.z}, {tile_hi.x, tile_lo.z}, {tile_hi.x, tile_hi.z}, {tile_lo.x, tile_hi.z}},
                      4, [&](Vec2 p) { return first({p.x, 0.0, p.y}); });
        c.known.push_back({"tile", tile, PLUS_Y, [=](Vec3 x) {
                               const Real own = view_share(x, n, seen_through(x, tile_image, window));
                               return first(x) + own * (rho * m * mean);
                           }});
        look(c, {1.5, 1.2, 2.2}, {1.5, 0.0, 0.8}, {0.0, 1.0, 0.0}, 50.0);
        return c;
    }

    // GLASS. A lamp above, a glass ball under it, a floor tile (rho) under the ball, all else black. Backward from
    // x every direction is followed by hand through the ball (ball_shares: Fresnel, Snell, the chain of chords):
    //     L(x) = rho (L_lamp share_ball(lamp) + mean(L) share_ball(tile)).
    inline TruthCase glass(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "glass";
        c.mean_levels = 2;
        c.calculation = "rho L share(the lamp seen by and through the ball), " + std::to_string(k.ball_side) +
                        "^2 "
                        "directions followed by hand";
        const Colour rho{0.6, 0.3, 0.9}, L{10.0, 8.0, 12.0};
        const Real radius = 0.35, index = 1.5, up = 1.6;
        const Vec3 tile_lo{-0.4, 0.0, -0.4}, tile_hi{0.4, 0.0, 0.4}, lamp_lo{-0.5, up, -0.4}, lamp_hi{0.5, up, 0.4};
        const Vec3 centre{0.0, 0.7, 0.0}, half{0.4, 0.4, 0.4};
        const int tile = lambert(c, "tile", k, tile_lo - Vec3{0.0, T, 0.0}, tile_hi, {PLUS_Y}, rho, {});
        lambert(c, "lamp", k, lamp_lo, lamp_hi + Vec3{0.0, T, 0.0}, {MINUS_Y}, {}, L);
        c.add("glass ball", glass_ball(half, k.n, k.K, radius, index), centre - half, centre + half);
        const Corners lamp_face = rectangle(lamp_lo, lamp_hi), tile_face = rectangle(tile_lo, tile_hi);
        const int side = k.ball_side, chords = 64;
        const auto shares = [=](Vec3 x, int directions) {
            return ball_shares(x, {0.0, 1.0, 0.0}, centre, radius, index, lamp_face, tile_face, directions, chords);
        };
        const Colour mean =
            mean_over({{tile_lo.x, tile_lo.z}, {tile_hi.x, tile_lo.z}, {tile_hi.x, tile_hi.z}, {tile_lo.x, tile_hi.z}},
                      2, [&](Vec2 p) { return shares({p.x, 0.0, p.y}, side).lamp * (rho * L); });
        c.known.push_back({"tile", tile, PLUS_Y, [=](Vec3 x) {
                               const BallShares s = shares(x, side);
                               return s.lamp * (rho * L) + s.back * (rho * mean);
                           }});
        look(c, {0.9, 0.5, 0.9}, {0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 60.0);
        return c;
    }

    // SPOT. A spot light over a floor (rho) and nothing else: with d from the light to x, theta its angle to the axis
    // and a(theta) the declared law (1 inside the inner cone, the square of a linear ramp in cos to the outer cone),
    //     L(x) = rho / pi  I a(theta) (n . -d / |d|) / |d|^2.
    inline TruthCase spot(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.name = "spot";
        c.calculation = "rho / pi I a(theta) cos / r^2";
        const Colour rho{0.6, 0.3, 0.9}, I{5.0, 7.0, 3.0};
        const Vec3 at{0.3, 1.4, -0.2}, axis = normalize(Vec3{-0.2, -1.0, 0.3});
        const Real inner = 0.25, outer = 0.55;
        const int floor = lambert(c, "floor", k, {-1.5, -T, -1.5}, {1.5, 0.0, 1.5}, {PLUS_Y}, rho, {});
        EmptySpace space({0.0, 0.0, 0.0}, 5.0);
        space.add(SpotSource{at, axis, inner, outer, I});
        c.cells.push_back(space.unified());
        c.names.push_back("empty space");
        c.known.push_back({"floor", floor, PLUS_Y, [=](Vec3 x) {
                               const Vec3 d = x - at;
                               const Real r2 = dot(d, d), r = std::sqrt(r2);
                               const Real ramp =
                                   (dot(axis, d) / r - std::cos(outer)) / (std::cos(inner) - std::cos(outer));
                               const Real s = std::min<Real>(1.0, std::max<Real>(0.0, ramp));
                               return (s * s * (-d.y / r) / (r2 * PI)) * (rho * I);
                           }});
        look(c, {0.0, 2.2, 1.8}, {0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 60.0);
        return c;
    }

    // LAMP. A lamp over a floor (rho), nothing else: L(x) = rho L share(lamp), whether the lamp's cell is in the solve,
    // is not, or the floor's face was not even asked. A black lamp cannot be in the solve, it has nothing to give
    // back; so with `reflects` the lamp reflects in the third channel alone, which brings it in at a low price and
    // leaves the first two as they are (the third is then left out here). What decides, by the document: every beam
    // on the floor reads rho of it, so D(floor) = max rho B with B the beams on the floor, and the lamp's T is
    // .5 rho_3 times the sum over the beams of share(lamp) at the piece the beam reads.
    inline TruthCase lamp_alone(const CaseCounts& k, bool reflects) {
        using namespace case_parts;
        TruthCase c;
        c.name = reflects ? "lamp_reflects" : "lamp";
        c.calculation = reflects ? "rho L share(the lamp), first two channels" : "rho L share(the lamp)";
        const Colour rho{0.6, 0.3, 0.9}, L{10.0, 8.0, 12.0};
        const Vec3 lamp_lo{-0.4, 1.2, -0.3}, lamp_hi{0.4, 1.2, 0.3};
        const int floor = lambert(c, "floor", k, {-1.5, -T, -1.5}, {1.5, 0.0, 1.5}, {PLUS_Y}, rho, {});
        const Vec3 top = lamp_hi + Vec3{0.0, T, 0.0};
        if (reflects) {
            lambert(c, "lamp", k, lamp_lo, top, {MINUS_Y}, {0.0, 0.0, 0.5}, L);
        } else {
            c.add("lamp", lamp(0.5 * (top - lamp_lo), k.n, k.K, MINUS_Y, {0.0, 0.0}, {1.0, 1.0}, L), lamp_lo, top);
        }
        const Corners face = rectangle(lamp_lo, lamp_hi);
        KnownFace known{"floor", floor, PLUS_Y,
                        [=](Vec3 x) { return view_share(x, {0.0, 1.0, 0.0}, face) * (rho * L); }};
        known.channels[2] = !reflects;
        c.known.push_back(known);
        look(c, {1.2, 0.9, 1.2}, {0.2, 0.0, 0.2}, {0.0, 1.0, 0.0}, 55.0);
        return c;
    }

    // The kinds of chain: CONTACT and ROOMS as below; EVEN; SLOW, in contact, of panes that throw most back and let
    // little through, so that demand and light go to and fro between them for many waves.
    enum class ChainKind { CONTACT, ROOMS, EVEN, SLOW };

    // CHAIN. `rooms` panes behind each other (chain_model.hpp): in contact (gap 0), or with rooms between them whose
    // sides are perfect mirrors. The first is nearest the camera; the last is the brightest. EVEN: the panes emit
    // what keeps the light the same on every side, 1, so that what is missing can be held against the demand alone.
    inline TruthCase chain(const CaseCounts& k, int rooms, ChainKind kind) {
        using namespace case_parts;
        const bool contact = kind != ChainKind::ROOMS, even = kind == ChainKind::EVEN, slow = kind == ChainKind::SLOW;
        TruthCase c;
        c.by_lines = true;
        c.name = even ? "chain_even" : slow ? "chain_slow" : contact ? "chain_contact" : "chain_rooms";
        c.calculation = "the sums of chain_model.hpp, a pane one number a side";
        const Real W = 1.0, gap = contact ? 0.0 : 0.6, thick = 0.2, pitch = gap + thick;
        c.straight = contact ? Real(1.0) : facing_squares(W, gap);
        for (int i = 0; i < rooms; ++i) {
            ChainPane p;
            p.reflect = {0.4, 0.3, 0.5};
            p.transmit = {0.4, 0.5, 0.3};
            if (slow) {
                p.reflect = {0.85, 0.8, 0.75};
                p.transmit = {0.1, 0.12, 0.2};
            }
            p.emit = grey(i + 1 == rooms ? 20.0 : 0.1 * (i + 1));
            if (even) {
                // With r = t = a every side that is seen sends 1: a pane between two others emits 1 - 2 a, an end 1 -
                // a.
                const Colour a{0.4, 0.45, 0.3};
                p.reflect = p.transmit = a;
                p.emit = grey(1.0) - (i == 0 || i + 1 == rooms ? Real(1.0) : Real(2.0)) * a;
            }
            c.chain.push_back(p);
            const Real z = -pitch * static_cast<Real>(i);
            lambert(c, "pane " + std::to_string(i), k, {0.0, 0.0, z - thick}, {W, W, z}, {MINUS_Z, PLUS_Z}, p.reflect,
                    p.emit, p.transmit);
        }
        for (int i = 0; !contact && i + 1 < rooms; ++i) {
            const Real hi = -pitch * static_cast<Real>(i) - thick, lo = hi - gap;
            const auto side = [&](Vec3 a, Vec3 b, int face) {
                c.add("mirror of room " + std::to_string(i), mirror_slab(0.5 * (b - a), k.n, k.K, face, grey(1.0)), a,
                      b);
            };
            side({-T, -T, lo}, {0.0, W + T, hi}, PLUS_X);
            side({W, -T, lo}, {W + T, W + T, hi}, MINUS_X);
            side({0.0, -T, lo}, {W, 0.0, hi}, PLUS_Y);
            side({0.0, W, lo}, {W, W + T, hi}, MINUS_Y);
        }
        const ChainAnswer whole = chain_answer(c.chain, c.straight, 1.0, 0.0);
        for (int i = 0; i < rooms; ++i) {
            const std::size_t s = static_cast<std::size_t>(i);
            const Colour front = whole.front[s], back = whole.back[s];
            c.known.push_back({c.names[s] + " front", i, PLUS_Z, [front](Vec3) { return front; }});
            c.known.push_back({c.names[s] + " back", i, MINUS_Z, [back](Vec3) { return back; }});
        }
        look(c, {0.5, 0.5, 0.8}, {0.5, 0.5, 0.0}, {0.0, 1.0, 0.0}, 40.0);
        return c;
    }

    // A CLEAR PANE BEFORE A LAMP. Two panes in contact, A before B, throw most light to and fro between them. Behind B,
    // in contact, a clear pane W, .05 thick, lets light straight through with the weight `tint`; behind it, in contact,
    // a black lamp sends e. So on the back of B arrives
    //     X(x) = tint e share(the lamp's face, W's thickness away),
    // what goes out by W's rim meets nothing, and as all else stays at its own place on the panes, what leaves A and B
    // is the sums of chain_model.hpp with a last pane that emits X(x). In them X enters linearly.
    //
    // It is made for a pane that joins late and stands before the lamp. The back of B, once asked, finds what comes
    // through W in one of two ways (docs/gaze.md 5): by lines, and then the demand goes past W, which never joins; or
    // in the field, when none of an entry's lines gets through, and then W takes the demand and joins when its price is
    // reached, after as many waves as one likes. Until then the lamp's light comes to B by connections past a cell that
    // is not in the solve, from then on in what W lets through (docs/gaze.md 7): X is the same before and after, and
    // twice X or none is a fault. With `own_lines` the lamp sends its light by its own lines, drawn once: they come to
    // B through W whether it is in the solve or not, and must not be taken by it as well. With `screen` W is a screen
    // of which only the share `SCREEN_OPEN` is open, before a lamp so much brighter, so that with few points a look
    // most entries find no way.
    constexpr Real SCREEN_OPEN = 0.05;

    // Three more by the same means. `screen_open` lets three lines in ten through, so that of the entries of one side
    // some find the lamp by lines and some take the field's way: the screen is passed by the first and joins by the
    // demand of the second. `screen_thin` lets one in a hundred through: on many streams no entry finds a way and a new
    // laying brings the whole of B nothing, and what it had must go all the same. And `screen_sky` has no lamp: behind
    // the screen, and before A, is the uniform sky L. A line that gets through finds it by whatever side it leaves, W's
    // rim too, so on the back of B arrives exactly the open share of L. It is made for the time before W joins: an
    // entry of B in the field's way finds no sky by its look, W stands before it, nor in W's `z`; so connections have
    // to bring it past W, as they do a lamp's light, and to stop when W joins. Without them B lacks half of its light.
    enum class Behind { LAMP, OWN_LINES, SKY };

    inline TruthCase window_late(const CaseCounts& k, const std::string& name, Real open, Behind behind) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        const bool screen = open < 1.0;
        c.name = name;
        c.calculation = std::string("the sums of chain_model.hpp behind which ") +
                        (behind == Behind::SKY ? "the sky" : "a lamp") + " is seen through a " +
                        (screen ? "screen" : "clear pane");
        const Colour e = grey(20.0 / open);
        const Real thick = 0.2, clear = 0.05;
        const Colour tint = screen ? grey(open) : Colour{0.9, 0.8, 0.7};
        const std::vector<ChainPane> panes = {{{0.85, 0.8, 0.75}, {0.1, 0.12, 0.2}, grey(0.1)},
                                              {{0.85, 0.8, 0.75}, {0.1, 0.12, 0.2}, grey(0.2)}};
        for (std::size_t i = 0; i < panes.size(); ++i) {
            const Real z = -thick * static_cast<Real>(i);
            lambert(c, i == 0 ? "pane A" : "pane B", k, {0.0, 0.0, z - thick}, {1.0, 1.0, z}, {MINUS_Z, PLUS_Z},
                    panes[i].reflect, panes[i].emit, panes[i].transmit);
        }
        const Real front = -2.0 * thick, back = front - clear;
        const Vec3 lo{0.0, 0.0, back}, hi{1.0, 1.0, front};
        c.add("clear pane",
              screen ? clear_box(0.5 * (hi - lo), k.n, k.K, grey(1.0), open)
                     : clear_box(0.5 * (hi - lo), k.n, k.K, tint),
              lo, hi);
        if (behind == Behind::SKY) {
            c.cells.push_back(Sky{{e}}.cell({0.5, 0.5, -0.2}, 3.0));
            c.names.push_back("empty space");
            c.before = e;
        } else {
            lambert(c, "lamp", k, {0.0, 0.0, back - thick}, {1.0, 1.0, back}, {PLUS_Z}, {}, e, {},
                    behind == Behind::OWN_LINES);
        }
        const auto seen = [=](Colour x) {
            std::vector<ChainPane> all = panes;
            all.push_back({{}, {}, x});
            return all;
        };
        c.clear_pane = true;
        c.before_light = seen((behind == Behind::SKY ? Real(1.0) : facing_squares(1.0, clear)) * (tint * e));
        const ChainAnswer dark = chain_answer(seen({}), 1.0, 1.0, 0.0, c.before),
                          lit = chain_answer(seen(grey(1.0)), 1.0, 1.0, 0.0, c.before);
        const Corners face = rectangle({0.0, 0.0, back}, {1.0, 1.0, back});
        for (int i = 0; i < 2; ++i) {
            const std::size_t s = static_cast<std::size_t>(i);
            for (const bool to_front : {true, false}) {
                const Colour none = to_front ? dark.front[s] : dark.back[s];
                const Colour gain = (to_front ? lit.front[s] : lit.back[s]) - none;
                c.known.push_back(
                    {c.names[s] + (to_front ? " front" : " back"), i, to_front ? PLUS_Z : MINUS_Z, [=](Vec3 x) {
                         const Vec3 at{x.x, x.y, front};
                         const Real share = behind == Behind::SKY ? Real(1.0) : view_share(at, {0.0, 0.0, -1.0}, face);
                         return none + gain * (share * (tint * e));
                     }});
            }
        }
        // Wide enough that a square picture's beams come to every piece: the light is not the same over a side.
        look(c, {0.5, 0.5, 0.8}, {0.5, 0.5, 0.0}, {0.0, 1.0, 0.0}, 62.0);
        return c;
    }

    // A SPOT ON A PANE THAT JOINS LATE. Three panes in contact throw most light to and fro between them, and a spot
    // light shines on the back of the last from the distance d, inside its inner cone, square on: there arrives, over
    // pi,
    //     X(x) = I / pi  d / |x - at|^3,        its mean over the unit side I / pi x the solid angle of the side,
    // the solid angle of a square of side 2 a being 4 asin(a^2 / (a^2 + d^2)), and all else is the sums of
    // chain_model.hpp with a last pane that emits X. A source without extent is found by its own lines alone, aimed at
    // what the cells in the solve span (docs/gaze.md 7): the last pane joins after many waves, and only then is there
    // anything that the lines can lay their light on.
    //
    // The path tracer cannot confirm this one: it finds a point by a connection alone, and an event that lets light
    // through gives none, so it reads the panes without the spot. The full solve, which follows the spot's lines, does.
    inline TruthCase spot_late(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.name = "spot_late";
        c.calculation = "the sums of chain_model.hpp with a spot light on the back of the last pane";
        const Colour I{40.0, 50.0, 30.0};
        const Real thick = 0.2, d = 1.5, a = 0.5;
        const std::vector<ChainPane> panes(3, {{0.85, 0.8, 0.75}, {0.1, 0.12, 0.2}, grey(0.1)});
        for (std::size_t i = 0; i < panes.size(); ++i) {
            const Real z = -thick * static_cast<Real>(i);
            lambert(c, "pane " + std::to_string(i), k, {0.0, 0.0, z - thick}, {1.0, 1.0, z}, {MINUS_Z, PLUS_Z},
                    panes[i].reflect, panes[i].emit, panes[i].transmit);
        }
        const Real back = -3.0 * thick;
        const Vec3 at{a, a, back - d};
        EmptySpace space({0.5, 0.5, -1.0}, 5.0);
        space.add(SpotSource{at, {0.0, 0.0, 1.0}, 0.5, 0.6, I});
        c.cells.push_back(space.unified());
        c.names.push_back("empty space");
        const auto seen = [=](Colour x) {
            std::vector<ChainPane> all = panes;
            all.push_back({{}, {}, x});
            return all;
        };
        c.before_light = seen((4.0 * std::asin(a * a / (a * a + d * d)) / PI) * I);
        const ChainAnswer dark = chain_answer(seen({}), 1.0, 1.0, 0.0),
                          lit = chain_answer(seen(grey(1.0)), 1.0, 1.0, 0.0);
        for (int i = 0; i < 3; ++i) {
            const std::size_t s = static_cast<std::size_t>(i);
            for (const bool to_front : {true, false}) {
                const Colour none = to_front ? dark.front[s] : dark.back[s];
                const Colour gain = (to_front ? lit.front[s] : lit.back[s]) - none;
                c.known.push_back(
                    {c.names[s] + (to_front ? " front" : " back"), i, to_front ? PLUS_Z : MINUS_Z, [=](Vec3 x) {
                         const Real r = length(Vec3{x.x, x.y, back} - at);
                         return none + gain * ((d / (PI * r * r * r)) * I);
                     }});
            }
        }
        look(c, {0.5, 0.5, 0.8}, {0.5, 0.5, 0.0}, {0.0, 1.0, 0.0}, 62.0);
        return c;
    }

    // A LAMP'S OWN LINES AND A PANE THAT JOINS LATE. Behind three panes in contact that throw most light to and fro,
    // and behind a fourth pane Q beside them, stands one wide lamp, in contact with both, that sends its light e by its
    // own lines. In contact all of it arrives: the chain is the sums of chain_model.hpp with a last pane that emits e,
    // and
    //     L_Q = t_Q e        leaves the front of Q, r_Q e its back.
    // Q is in the solve from the first wave and is lit by those lines; the last pane of the chain joins after many
    // waves, and only then may their light be laid on it. Q's light must stay as it was: not laid again, nor divided.
    // The beams fall on both, so the sums take those that the instrument says fell on the first pane.
    inline TruthCase own_late(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "own_late";
        c.calculation = "the sums of chain_model.hpp with a wide lamp behind the last pane, and a pane beside them";
        const Colour e{20.0, 16.0, 24.0}, r{0.3, 0.2, 0.4}, t{0.5, 0.6, 0.4};
        const Real thick = 0.2, back = -3.0 * thick;
        const std::vector<ChainPane> panes(3, {{0.85, 0.8, 0.75}, {0.1, 0.12, 0.2}, grey(0.1)});
        for (std::size_t i = 0; i < panes.size(); ++i) {
            const Real z = -thick * static_cast<Real>(i);
            lambert(c, "pane " + std::to_string(i), k, {0.0, 0.0, z - thick}, {1.0, 1.0, z}, {MINUS_Z, PLUS_Z},
                    panes[i].reflect, panes[i].emit, panes[i].transmit);
        }
        const int q = lambert(c, "pane Q", k, {1.2, 0.0, back}, {2.2, 1.0, 0.0}, {MINUS_Z, PLUS_Z}, r, {}, t);
        lambert(c, "lamp", k, {0.0, 0.0, back - thick}, {2.2, 1.0, back}, {PLUS_Z}, {}, e, {}, true);
        c.before_light = panes;
        c.before_light.push_back({{}, {}, e});
        c.beside = {{q, PLUS_Z, t * e}, {q, MINUS_Z, r * e}};
        const ChainAnswer whole = chain_answer(c.before_light, 1.0, 1.0, 0.0);
        for (int i = 0; i < 3; ++i) {
            const Colour front = whole.front[static_cast<std::size_t>(i)],
                         rear = whole.back[static_cast<std::size_t>(i)];
            c.known.push_back(
                {c.names[static_cast<std::size_t>(i)] + " front", i, PLUS_Z, [front](Vec3) { return front; }});
            c.known.push_back(
                {c.names[static_cast<std::size_t>(i)] + " back", i, MINUS_Z, [rear](Vec3) { return rear; }});
        }
        for (const TruthCase::Beside& b : c.beside) {
            const Colour leaving = b.leaving;
            c.known.push_back({b.face == PLUS_Z ? "pane Q front" : "pane Q back", b.cell, b.face,
                               [leaving](Vec3) { return leaving; }});
        }
        look(c, {1.1, 0.5, 1.6}, {1.1, 0.5, 0.0}, {0.0, 1.0, 0.0}, 75.0);
        return c;
    }

    // TURNED LIGHT ON A WIDE FLOOR. A small lamp whose light a mirror or glass turns onto a floor (rho) of many pieces,
    // all else black. The floor lies so that it never sees itself in the mirror, so its light is one closed form a
    // point, and smooth: what differs from piece to piece beyond that is the solve's. Read the pieces beside the mean.
    //
    // turned_mirror: a mirror (m) stands upright at x = 0; the lamp hangs before it and faces it, the floor lies behind
    // the lamp's back and has its light by the mirror alone, from the image at the other side:
    //     L(x) = rho m L share(the lamp's image, seen in the mirror).
    // `cell`: the same mirror inside a cell of triangles that holds a small matte panel (rho_p) above it as well, so
    // that the cell has something to give back and joins the solve, where the mirror alone never does. The floor has
    // the panel's light too:   + rho int L_P share,   L_P = rho_p L share(the lamp).
    // `both`: the lamp faces down, and the floor sees it straight and in the mirror: each once,
    //     L(x) = rho L (share(the lamp) + m share(its image)).
    enum class Turned { MIRROR, CELL, BOTH };

    inline TruthCase turned_mirror(const CaseCounts& k, Turned kind) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = kind == Turned::MIRROR ? "turned_mirror" : kind == Turned::CELL ? "turned_cell" : "turned_both";
        c.calculation = kind == Turned::BOTH ? "rho L (share(the lamp) + m share(its image))"
                                             : "rho m L share(the lamp's image seen in the mirror)";
        const Colour rho{0.6, 0.3, 0.9}, m{0.8, 0.9, 0.7}, L{50.0, 40.0, 60.0}, rho_p{0.5, 0.6, 0.4};
        const bool both = kind == Turned::BOTH;
        const Real from = both ? 0.1 : 1.2, plane = kind == Turned::CELL ? 0.05 : 0.0;
        const Vec3 lamp_lo = both ? Vec3{0.8, 1.3, -0.15} : Vec3{1.0, 1.0, -0.15};
        const Vec3 lamp_hi = both ? Vec3{1.1, 1.3, 0.15} : Vec3{1.0, 1.3, 0.15};
        const Vec3 mirror_lo{plane, 0.02, -1.0}, mirror_hi{plane, 1.05, 1.0};
        const int floor = lambert(c, "floor", k, {from, -T, -1.0}, {from + Real(2.0), 0.0, 1.0}, {PLUS_Y}, rho, {});
        lambert(c, "lamp", k, lamp_lo, lamp_hi + (both ? Vec3{0.0, 0.1, 0.0} : Vec3{0.1, 0.0, 0.0}),
                {both ? MINUS_Y : MINUS_X}, {}, L);
        const Vec3 panel_lo{plane, 1.15, -0.4}, panel_hi{plane, 1.35, 0.4};
        if (kind == Turned::CELL) {
            auto scene = std::make_shared<Scene>();
            Material glass_back, matte;
            glass_back.rho = m;
            glass_back.mirror = true;
            matte.rho = rho_p;
            scene->materials = {glass_back, matte};
            for (const int which : {0, 1}) {
                const Vec3 lo = which == 0 ? mirror_lo : panel_lo, hi = which == 0 ? mirror_hi : panel_hi;
                const Vec3 p[4] = {lo, {lo.x, hi.y, lo.z}, hi, {lo.x, lo.y, hi.z}};
                for (const int second : {1, 2}) {
                    Triangle t;
                    t.p = {p[0], p[second], p[second + 1]};
                    t.material = which;
                    scene->triangles.push_back(t);
                }
            }
            Region region;
            region.name = "cell of the mirror";
            region.centre = {0.1, 1.0, 0.0};
            region.half = {0.1, 1.0, 1.05};
            region.axis = {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}};
            scene->regions = {region};
            scene->camera.forward = {0.0, 0.0, -1.0};
            scene->camera.up = {0.0, 1.0, 0.0};
            c.cells.push_back(unified_scene(scene, k.n, k.K, {}, triangles_by(k)).cells.front());
            c.names.push_back(region.name);
        } else {
            const Vec3 back = mirror_lo - Vec3{T, 0.0, 0.0};
            c.add("mirror", mirror_slab(0.5 * (mirror_hi - back), k.n, k.K, PLUS_X, m), back, mirror_hi);
        }
        const auto image = [plane](Vec3 p) { return Vec3{Real(2.0) * plane - p.x, p.y, p.z}; };
        const Corners window = rectangle(mirror_lo, mirror_hi), lamp = rectangle(lamp_lo, lamp_hi);
        const Corners lamp_image = rectangle(image(lamp_lo), image(lamp_hi));
        // The panel in parts, each lit by the lamp at its middle.
        std::vector<std::pair<Corners, Colour>> panel;
        for (int i = 0; kind == Turned::CELL && i < 32; ++i) {
            const Real w = (panel_hi.z - panel_lo.z) / 16.0, h = 0.5 * (panel_hi.y - panel_lo.y);
            const Vec3 lo{plane, panel_lo.y + h * static_cast<Real>(i / 16),
                          panel_lo.z + w * static_cast<Real>(i % 16)};
            const Vec3 hi = lo + Vec3{0.0, h, w};
            panel.push_back({rectangle(lo, hi), view_share(0.5 * (lo + hi), {1.0, 0.0, 0.0}, lamp) * (rho_p * L)});
        }
        c.known.push_back({"floor", floor, PLUS_Y, [=](Vec3 x) {
                               const Vec3 up{0.0, 1.0, 0.0};
                               Colour sum = view_share(x, up, seen_through(x, lamp_image, window)) * (m * L);
                               if (both) {
                                   sum = sum + view_share(x, up, lamp) * L;
                               }
                               for (const auto& [part, light] : panel) {
                                   sum = sum + view_share(x, up, part) * light;
                               }
                               return rho * sum;
                           }});
        c.mean_levels = 2;
        look(c, {from + Real(1.0), 2.6, 1.2}, {from + Real(1.0), 0.0, 0.0}, {0.0, 1.0, 0.0}, 55.0);
        return c;
    }

    // TURNED TWICE. The lamp faces down; a mirror M1 lies before it and faces up, a second, M2, hangs beyond and faces
    // down, and the floor lies beyond that: it has the lamp's light by M2 and M1 and in no other way (a black board
    // keeps the straight view shut, and between the two mirrors there is no room for two turns more). With the image
    // over M2 (y -> 2 - y), then over M1's image (y = 2, y -> 4 - y),
    //     L(x) = rho m1 m2 L share(the lamp's second image, seen through M1's image and M2).
    // A light that is sent from the lamp and followed for one turn alone never comes here.
    inline TruthCase turned_twice(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "turned_twice";
        c.calculation = "rho m1 m2 L share(the lamp's image of its image)";
        const Colour rho{0.6, 0.3, 0.9}, m1{0.8, 0.9, 0.7}, m2{0.9, 0.7, 0.8}, L{400.0, 300.0, 500.0};
        const Vec3 lamp_lo{0.0, 1.0, -0.1}, lamp_hi{0.2, 1.0, 0.1};
        const Vec3 one_lo{0.3, 0.0, -0.6}, one_hi{1.1, 0.0, 0.6}, two_lo{1.0, 1.0, -0.6}, two_hi{1.8, 1.0, 0.6};
        const int floor = lambert(c, "floor", k, {1.9, -T, -0.3}, {2.3, 0.0, 0.3}, {PLUS_Y}, rho, {});
        lambert(c, "lamp", k, lamp_lo, lamp_hi + Vec3{0.0, 0.1, 0.0}, {MINUS_Y}, {}, L);
        const Vec3 below = one_lo - Vec3{0.0, T, 0.0}, above = two_hi + Vec3{0.0, T, 0.0};
        c.add("mirror 1", mirror_slab(0.5 * (one_hi - below), k.n, k.K, PLUS_Y, m1), below, one_hi);
        c.add("mirror 2", mirror_slab(0.5 * (above - two_lo), k.n, k.K, MINUS_Y, m2), two_lo, above);
        lambert(c, "board", k, {0.36, 0.78, -0.6}, {0.4, 1.0, 0.6}, {}, {}, {});
        // The way unfolded upwards: M2 at y = 1, M1's image at 2, the lamp's image of its image at 3.
        const auto at = [](Vec3 p, Real y) { return Vec3{p.x, y, p.z}; };
        const Corners window2 = rectangle(two_lo, two_hi), window1 = rectangle(at(one_lo, 2.0), at(one_hi, 2.0));
        const Corners lamp = rectangle(at(lamp_lo, 3.0), at(lamp_hi, 3.0));
        c.known.push_back({"floor", floor, PLUS_Y, [=](Vec3 x) {
                               const Corners seen = seen_through(x, seen_through(x, lamp, window1), window2);
                               return view_share(x, {0.0, 1.0, 0.0}, seen) * (rho * m1 * m2 * L);
                           }});
        c.mean_levels = 2;
        look(c, {2.1, 0.9, 1.0}, {2.1, 0.0, 0.0}, {0.0, 1.0, 0.0}, 45.0);
        return c;
    }

    // THROUGH A SLAB OF GLASS. A lamp faces down, a wide slab of clear glass (index 1.5, .1 thick) lies under it, a
    // floor (rho) under that. A line that leaves x at the angle t goes on after 2 j reflections inside the slab in the
    // same direction with the weight (1 - F)^2 F^(2 j), F the unpolarised Fresnel reflectance at t, set over by the way
    // through it, so it comes to the lamp's plane at the distance
    //     r_j(t) = (h - d) tan t + (2 j + 1) d tan t',        sin t = 1.5 sin t'
    // from x's foot. By the lamp's area, with t_j(r) its inverse,
    //     L(x) = rho / pi  sum over j of  int L w_j cos t sin t / (r dr_j / dt) dA.
    // The floor sees itself in the slab: with the reflectance 2 F / (1 + F) of both sides, a hundredth of its light,
    // taken with its mean light and the image over the slab's middle. The slab is 10 wide for its rim's sake: a line
    // that enters from below near the rim is thrown back there and leaves at the top toward the lamp, which is 1.7 % of
    // the light in a slab 3 wide and not seen beside .15 % in this one.
    inline TruthCase turned_slab(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "turned_slab";
        c.calculation = "the lamp through a slab of glass, by Snell and Fresnel over the lamp's area";
        const Colour rho{0.6, 0.3, 0.9}, L{50.0, 40.0, 60.0};
        const Real h = 1.5, d = 0.1, bottom = 0.7, index = 1.5, side = 0.6, clear = 0.99;
        const Vec3 lamp_lo{-0.15, h, -0.15}, lamp_hi{0.15, h, 0.15};
        const int floor = lambert(c, "floor", k, {-side, -T, -side}, {side, 0.0, side}, {PLUS_Y}, rho, {});
        lambert(c, "lamp", k, lamp_lo, lamp_hi + Vec3{0.0, 0.1, 0.0}, {MINUS_Y}, {}, L);
        auto scene = std::make_shared<Scene>();
        Material glass;
        glass.rho = grey(clear);
        glass.gltf = true;
        glass.roughness = 0.0;
        glass.transmission = 1.0;
        glass.ior = index;
        scene->materials = {glass};
        const Vec3 lo{-5.0, bottom, -5.0}, hi{5.0, bottom + d, 5.0};
        const auto corner = [&](int i) {
            return Vec3{(i & 1) != 0 ? hi.x : lo.x, (i & 2) != 0 ? hi.y : lo.y, (i & 4) != 0 ? hi.z : lo.z};
        };
        const int faces[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
        for (const auto& f : faces) {
            for (const int second : {1, 2}) {
                Triangle t;
                t.p = {corner(f[0]), corner(f[second]), corner(f[second + 1])};
                t.mesh = 0;
                scene->triangles.push_back(t);
            }
        }
        Region region;
        region.name = "cell of the slab";
        region.centre = 0.5 * (lo + hi);
        region.half = {5.1, 0.1, 5.1};
        region.axis = {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}};
        scene->regions = {region};
        scene->camera.forward = {0.0, 0.0, -1.0};
        scene->camera.up = {0.0, 1.0, 0.0};
        c.cells.push_back(unified_scene(scene, k.n, k.K, {}, triangles_by(k)).cells.front());
        c.names.push_back(region.name);
        const auto fresnel = [index](Real cosine) {
            const Real sine = std::sqrt(std::max<Real>(0.0, 1.0 - cosine * cosine)) / index;
            const Real inside = std::sqrt(1.0 - sine * sine);
            const Real s = (cosine - index * inside) / (cosine + index * inside);
            const Real p = (index * cosine - inside) / (index * cosine + inside);
            return 0.5 * (s * s + p * p);
        };
        // The weight by which the light of the lamp's point at the distance r from x's foot counts, all orders.
        const auto exact = [=](Real r) {
            Real sum = 0.0;
            for (int j = 0; j < 4; ++j) {
                const Real thick = static_cast<Real>(2 * j + 1) * d;
                const auto reach = [&](Real t) {
                    const Real sine = std::sin(t) / index;
                    return (h - d) * std::tan(t) + thick * sine / std::sqrt(1.0 - sine * sine);
                };
                Real low = 0.0, high = 0.5 * PI * (1.0 - 1e-6);
                for (int i = 0; i < 60; ++i) {
                    const Real middle = 0.5 * (low + high);
                    (reach(middle) < r ? low : high) = middle;
                }
                const Real t = 0.5 * (low + high), sine = std::sin(t), cosine = std::cos(t);
                const Real inside = std::sqrt(1.0 - sine * sine / (index * index));
                const Real slope = (h - d) / (cosine * cosine) + thick * cosine / (index * inside * inside * inside);
                // sin t / r tends to 1 / (dr / dt) at the foot.
                const Real across = r > 0.0 ? sine / r : 1.0 / slope;
                const Real F = fresnel(cosine);
                sum += clear * (1.0 - F) * (1.0 - F) * std::pow(F, 2 * j) * cosine * across / slope;
            }
            return sum;
        };
        // Kept by the distance, up to beyond the farthest two points of the floor and the lamp, straight between.
        constexpr int STEPS = 4096;
        const Real farthest = 2.0 * (side + lamp_hi.x);
        auto kept = std::make_shared<std::vector<Real>>();
        for (int i = 0; i <= STEPS; ++i) {
            kept->push_back(exact(farthest * static_cast<Real>(i) / STEPS));
        }
        const auto weight = [=](Real r) {
            const Real at = std::min<Real>(r / farthest * STEPS, STEPS - Real(1e-6));
            const std::size_t i = static_cast<std::size_t>(at);
            const Real part = at - static_cast<Real>(i);
            return (Real(1.0) - part) * (*kept)[i] + part * (*kept)[i + 1];
        };
        const auto through = [=](Vec3 x) {
            constexpr int N = 12;
            const Real w = (lamp_hi.x - lamp_lo.x) / N, v = (lamp_hi.z - lamp_lo.z) / N;
            Real sum = 0.0;
            for (int i = 0; i < N * N; ++i) {
                const Real u = lamp_lo.x + w * (static_cast<Real>(i % N) + Real(0.5)) - x.x;
                const Real q = lamp_lo.z + v * (static_cast<Real>(i / N) + Real(0.5)) - x.z;
                sum += w * v * weight(std::sqrt(u * u + q * q));
            }
            return sum / PI;
        };
        const auto itself = [=](Vec3 x) {
            constexpr int N = 12;
            const Real w = 2.0 * side / N, y = 2.0 * bottom + d;
            Real sum = 0.0;
            for (int i = 0; i < N * N; ++i) {
                const Vec3 a{-side + w * static_cast<Real>(i % N), y, -side + w * static_cast<Real>(i / N)};
                const Vec3 to = a + Vec3{0.5 * w, 0.0, 0.5 * w} - x;
                const Real F = fresnel(to.y / length(to));
                sum += view_share(x, {0.0, 1.0, 0.0}, rectangle(a, a + Vec3{w, 0.0, w})) * 2.0 * F / (1.0 + F);
            }
            return sum;
        };
        const Real mean = mean_over({{-side, -side}, {side, -side}, {side, side}, {-side, side}}, 3, [&](Vec2 p) {
                              const Real v = through({p.x, 0.0, p.y});
                              return Colour{v, v, v};
                          }).x;
        c.known.push_back({"floor", floor, PLUS_Y,
                           [=](Vec3 x) { return rho * ((through(x)) * L + (itself(x) * mean) * (rho * L)); }});
        c.mean_levels = 2;
        look(c, {0.0, 0.6, 1.3}, {0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 60.0);
        return c;
    }

    // THE SKY (sky_forms.hpp): uniform, or with the ending `_g` a gradient, with `_s` the arcade's, or with `_h` bright
    // at the horizon alone.
    inline std::string ending(SkyKind kind) {
        return kind == SkyKind::GRADIENT ? "_g" : kind == SkyKind::SUNSET ? "_s" : kind == SkyKind::HORIZON ? "_h" : "";
    }

    // BOARDS. A board A (rho) that faces up and above it, 0.8 away, a board B (rho_b) that faces down, both a unit
    // square. Each sees the sky but where the other stands, and the other:
    //     L_A(x) = rho (S_up - S_up(directions of B) + int L_B share),   L_B the same with S_down and A,
    // solved on 24 x 24 points of each board, where the shares of the squares about them are exact. Beside them, 3 away
    // and too low and small to matter to them, nothing stands.
    inline TruthCase sky_boards(const CaseCounts& k, SkyKind kind) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "sky_boards" + ending(kind);
        c.calculation = "two boards that face each other under the sky, by their two equations";
        const Sky sky = sky_of(kind);
        const Colour rho[2] = {{0.8, 0.7, 0.6}, {0.6, 0.8, 0.7}};
        const Real h = 0.8;
        const int low = lambert(c, "board A", k, {0.0, -T, 0.0}, {1.0, 0.0, 1.0}, {PLUS_Y}, rho[0], {});
        const int high = lambert(c, "board B", k, {0.0, h, 0.0}, {1.0, h + T, 1.0}, {MINUS_Y}, rho[1], {});
        c.cells.push_back(sky.cell({0.5, 0.4, 0.5}, 3.0));
        c.names.push_back("empty space");
        constexpr int N = 24;
        const Real w = 1.0 / N;
        const auto normal = [](int board) { return Vec3{0.0, board == 0 ? 1.0 : -1.0, 0.0}; };
        const auto square = [=](int board, int i) {
            const Real x = w * static_cast<Real>(i % N), z = w * static_cast<Real>(i / N), y = board == 0 ? 0.0 : h;
            return rectangle({x, y, z}, {x + w, y, z + w});
        };
        const auto direct = [=](int board, Vec3 x) {
            const Real y = board == 0 ? h : Real(0.0);
            return sky.level(board == 0) - sky.through(x, normal(board), rectangle({0.0, y, 0.0}, {1.0, y, 1.0}), 4);
        };
        auto light = std::make_shared<std::array<std::vector<Colour>, 2>>();
        const auto from_other = [=](int board, Vec3 x) {
            Colour sum{};
            const std::vector<Colour>& other = (*light)[static_cast<std::size_t>(1 - board)];
            for (int i = 0; i < static_cast<int>(other.size()); ++i) {
                sum = sum + view_share(x, normal(board), square(1 - board, i)) * other[static_cast<std::size_t>(i)];
            }
            return sum;
        };
        const auto leaving = [=](int board, Vec3 x) { return rho[board] * (direct(board, x) + from_other(board, x)); };
        // From the direct light on, bounce by bounce: each brings at most .8 x the share .3 of the last.
        std::array<std::vector<Colour>, 2> first;
        const auto middle = [=](int board, int i) {
            const Corners s = square(board, i);
            return 0.5 * (s[0] + s[2]);
        };
        for (int board = 0; board < 2; ++board) {
            for (int i = 0; i < N * N; ++i) {
                first[static_cast<std::size_t>(board)].push_back(direct(board, middle(board, i)));
            }
        }
        for (int bounce = 0; bounce < 12; ++bounce) {
            std::array<std::vector<Colour>, 2> next;
            for (int board = 0; board < 2; ++board) {
                const std::size_t b = static_cast<std::size_t>(board);
                for (int i = 0; i < N * N; ++i) {
                    next[b].push_back(rho[board] *
                                      (first[b][static_cast<std::size_t>(i)] + from_other(board, middle(board, i))));
                }
            }
            *light = next;
        }
        c.known.push_back({"board A", low, PLUS_Y, [=](Vec3 x) { return leaving(0, x); }});
        c.known.back().held = [=](Vec3 x) { return rho[0] * direct(0, x); };
        c.known.push_back({"board B", high, MINUS_Y, [=](Vec3 x) { return leaving(1, x); }});
        c.known.back().held = [=](Vec3 x) { return rho[1] * direct(1, x); };
        c.mean_levels = 1;
        look(c, {2.4, 0.45, 2.4}, {0.5, 0.35, 0.5}, {0.0, 1.0, 0.0}, 40.0);
        return c;
    }

    // ROOM. The room of OPENING with nothing behind its opening but the sky: the floor (rho) sees it through both rims,
    // all else is black; the small opening shows it nothing of the lowest degrees, so there only UNIFORM says anything.
    // `wide`: the whole wall is open, so that beside it the sky spans half of the floor's view.
    //     L(x) = rho S(directions of the opening seen from x).
    inline TruthCase sky_room(const CaseCounts& k, SkyKind kind, bool wide) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = (wide ? "sky_wide" : "sky_room") + ending(kind);
        c.calculation = "rho S(the opening), black walls";
        const Sky sky = sky_of(kind);
        const Colour rho{0.6, 0.3, 0.9};
        const Real X = 2.0, H = 1.5, D = 2.0, near = 0.0, far = -T;
        const Real y0 = wide ? 0.0 : 0.4, y1 = wide ? H : 1.1, z0 = wide ? 0.0 : 0.5, z1 = wide ? D : 1.3;
        const int floor = lambert(c, "floor", k, {0.0, -T, -T}, {X + T, 0.0, D + T}, {PLUS_Y}, rho, {});
        lambert(c, "ceiling", k, {0.0, H, -T}, {X + T, H + T, D + T}, {}, {}, {});
        lambert(c, "wall x+", k, {X, 0.0, -T}, {X + T, H, D + T}, {}, {}, {});
        lambert(c, "wall z-", k, {0.0, 0.0, -T}, {X, H, 0.0}, {}, {}, {});
        lambert(c, "wall z+", k, {0.0, 0.0, D}, {X, H, D + T}, {}, {}, {});
        lambert(c, "wall below the opening", k, {far, -T, -T}, {near, y0, D + T}, {}, {}, {});
        lambert(c, "wall above the opening", k, {far, y1, -T}, {near, H + T, D + T}, {}, {}, {});
        lambert(c, "wall before the opening", k, {far, y0, -T}, {near, y1, z0}, {}, {}, {});
        lambert(c, "wall behind the opening", k, {far, y0, z1}, {near, y1, D + T}, {}, {}, {});
        c.cells.push_back(sky.cell({1.0, 0.75, 1.0}, 4.0));
        c.names.push_back("empty space");
        const Corners near_rim = rectangle({near, y0, z0}, {near, y1, z1});
        const Corners far_rim = rectangle({far, y0, z0}, {far, y1, z1});
        c.known.push_back(
            {"floor",
             floor,
             PLUS_Y,
             [=](Vec3 x) { return rho * sky.through(x, {0.0, 1.0, 0.0}, seen_through(x, far_rim, near_rim), 5); },
             {0.0, 0.0, 0.0},
             {X, H, D}});
        c.mean_levels = kind == SkyKind::UNIFORM ? 4 : 2;
        look(c, {1.8, 1.2, 1.0}, {0.7, 0.0, 1.0}, {0.0, 1.0, 0.0}, 60.0);
        return c;
    }

    // FURNACE UNDER A SKY. The same room, every inner wall of albedo rho emitting (1 - rho) L under the uniform sky L.
    // What stands in the way sends what it hides, so L leaves every point, after any number of bounces.
    inline TruthCase sky_furnace(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "sky_furnace";
        c.calculation = "L on every side: what is not sky emits (1 - rho) L and reflects rho";
        const Sky sky = sky_of(SkyKind::UNIFORM);
        const Colour L = sky.row[0], rho{0.8, 0.7, 0.6}, e = (grey(1.0) - rho) * L;
        const Real X = 2.0, H = 1.5, D = 2.0;
        const auto all = {MINUS_X, PLUS_X, MINUS_Y, PLUS_Y, MINUS_Z, PLUS_Z};
        const auto wall = [&](const std::string& name, Vec3 lo, Vec3 hi, int face) {
            const int cell = lambert(c, name, k, lo, hi, all, rho, e);
            c.known.push_back({name, cell, face, [L](Vec3) { return L; }, {0.0, 0.0, 0.0}, {X, H, D}});
            // Of its view the share of the open side is sky and the rest is walls, which send (1 - rho) L.
            const Vec3 n =
                c.cells[static_cast<std::size_t>(cell)].geometry.faces[static_cast<std::size_t>(face)].normal();
            const Corners open = rectangle({0.0, 0.0, 0.0}, {0.0, H, D});
            c.known.back().held = [=](Vec3 x) {
                const Real share = view_share(x, n, open);
                return e + rho * (share * L + (Real(1.0) - share) * e);
            };
        };
        wall("floor", {0.0, -T, -T}, {X + T, 0.0, D + T}, PLUS_Y);
        wall("ceiling", {0.0, H, -T}, {X + T, H + T, D + T}, MINUS_Y);
        wall("wall x+", {X, 0.0, -T}, {X + T, H, D + T}, MINUS_X);
        wall("wall z-", {0.0, 0.0, -T}, {X, H, 0.0}, PLUS_Z);
        wall("wall z+", {0.0, 0.0, D}, {X, H, D + T}, MINUS_Z);
        c.cells.push_back(sky.cell({1.0, 0.75, 1.0}, 4.0));
        c.names.push_back("empty space");
        look(c, {-1.2, 0.8, 1.0}, {1.0, 0.7, 1.0}, {0.0, 1.0, 0.0}, 60.0);
        return c;
    }

    // PANEL IN AN OPEN CELL. One cell of triangles, a box of air, holds a matte panel (rho) that faces up, .3 above the
    // box's floor. The sky reaches it through the open faces of its own cell and nothing is in the way:
    //     L = rho S_up.
    // Both solves hold the sky by the direction squares of the cell's open faces, and the panel is lit out of these: a
    // sky that changes within a square is spread over it. Under HORIZON the panel gets 56 % too much at K 4, 7 % at K 8
    // and 3 % at K 16 (n 2; 8 lines a side of a piece and of a square), under GRADIENT up to 4 %, .8 % and nothing.
    inline TruthCase sky_panel(const CaseCounts& k, SkyKind kind) {
        using namespace case_parts;
        TruthCase c;
        c.name = "sky_panel" + ending(kind);
        c.calculation = "rho S on a panel inside an open cell";
        const Sky sky = sky_of(kind);
        const Colour rho{0.7, 0.8, 0.5};
        const Vec3 lo{0.2, 0.3, 0.2}, hi{0.8, 0.3, 0.8};
        auto scene = std::make_shared<Scene>();
        Material matte;
        matte.rho = rho;
        scene->materials = {matte};
        const Vec3 p[4] = {lo, {lo.x, lo.y, hi.z}, hi, {hi.x, lo.y, lo.z}};
        for (const int second : {1, 2}) {
            Triangle t;
            t.p = {p[0], p[second], p[second + 1]};
            t.material = 0;
            scene->triangles.push_back(t);
        }
        Region region;
        region.name = "open cell";
        region.centre = {0.5, 0.5, 0.5};
        region.half = {0.5, 0.5, 0.5};
        region.axis = {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}};
        scene->regions = {region};
        scene->camera.forward = {0.0, 0.0, -1.0};
        scene->camera.up = {0.0, 1.0, 0.0};
        c.cells.push_back(unified_scene(scene, k.n, k.K, {}, triangles_by(k)).cells.front());
        c.names.push_back(region.name);
        c.cells.push_back(sky.cell({0.5, 0.5, 0.5}, 3.0));
        c.names.push_back("empty space");
        c.panel = {0, (hi.x - lo.x) * (hi.z - lo.z), rho * sky.level(true)};
        look(c, {0.5, 1.8, 1.4}, {0.5, 0.3, 0.5}, {0.0, 1.0, 0.0}, 40.0);
        return c;
    }

    // A CHAIN OPEN TO THE SKY. Three panes in contact that throw most light to and fro, nothing behind the last and
    // nothing before the first but the sky: each of the two upright sides sees all of its half of it, so there arrives
    //     X = S_upright,
    // on the back as the emission of a last pane, on the front as `before`, and the rest is the sums of
    // chain_model.hpp.
    inline TruthCase sky_late(const CaseCounts& k, SkyKind kind) {
        using namespace case_parts;
        TruthCase c;
        c.name = "sky_late" + ending(kind);
        c.calculation = "the sums of chain_model.hpp with the sky on both of its ends";
        const Sky sky = sky_of(kind);
        c.before_light.assign(3, {{0.85, 0.8, 0.75}, {0.1, 0.12, 0.2}, grey(0.1)});
        const Real thick = 0.2;
        for (int i = 0; i < 3; ++i) {
            const Real z = -thick * static_cast<Real>(i);
            const ChainPane& p = c.before_light[static_cast<std::size_t>(i)];
            lambert(c, "pane " + std::to_string(i), k, {0.0, 0.0, z - thick}, {1.0, 1.0, z}, {MINUS_Z, PLUS_Z},
                    p.reflect, p.emit, p.transmit);
        }
        c.cells.push_back(sky.cell({0.5, 0.5, -0.3}, 3.0));
        c.names.push_back("empty space");
        c.before = sky.upright();
        c.before_light.push_back({{}, {}, c.before});
        const ChainAnswer whole = chain_answer(c.before_light, 1.0, 1.0, 0.0, c.before);
        for (int i = 0; i < 3; ++i) {
            const std::size_t s = static_cast<std::size_t>(i);
            const Colour front = whole.front[s], back = whole.back[s];
            c.known.push_back({c.names[s] + " front", i, PLUS_Z, [front](Vec3) { return front; }});
            c.known.push_back({c.names[s] + " back", i, MINUS_Z, [back](Vec3) { return back; }});
        }
        look(c, {0.5, 0.5, 0.8}, {0.5, 0.5, 0.0}, {0.0, 1.0, 0.0}, 62.0);
        return c;
    }

    // FAR LAMP. A lamp a tenth wide, eight above a floor (rho): from the floor it spans some
    // fifty millionths of the hemisphere's measure, so hardly a direction of a look meets it, and its light must
    // arrive:
    //     L(x) = rho L share(lamp).
    inline TruthCase far_lamp(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.name = "far_lamp";
        c.calculation = "rho L share(a lamp .1 wide at the height 8)";
        const Colour rho{0.6, 0.3, 0.9}, L{5000.0, 4000.0, 6000.0};
        const Vec3 lamp_lo{0.23, 8.0, -0.31}, lamp_hi{0.33, 8.0, -0.21};
        const int floor = lambert(c, "floor", k, {-1.0, -T, -1.0}, {1.0, 0.0, 1.0}, {PLUS_Y}, rho, {});
        lambert(c, "lamp", k, lamp_lo, lamp_hi + Vec3{0.0, T, 0.0}, {MINUS_Y}, {}, L);
        const Corners face = rectangle(lamp_lo, lamp_hi);
        c.known.push_back(
            {"floor", floor, PLUS_Y, [=](Vec3 x) { return view_share(x, {0.0, 1.0, 0.0}, face) * (rho * L); }});
        look(c, {0.9, 1.2, 1.2}, {0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 60.0);
        return c;
    }

    // MIRROR IN THE CELL. One cell of triangles holds an upright mirror (weight m, the plane x = a) and, facing it, a
    // matte panel P (rho_p). A lamp above lights the panel straight and by the mirror, and the panel sees itself in it:
    //     L_P(x) = rho_p (L share(lamp) + m L share(lamp's image in the mirror) + m mean(L_P) share(P's image)).
    // A tile R (rho) behind the panel's back, above the plane of the lamp's face, sees neither the panel nor any
    // light but the panel in the mirror, past the panel's upper edge and under the lamp:
    //     L_R(x) = rho m sum over parts of P of L_P(part) share(the part's image in the mirror),
    // with P cut in parts x parts, each by its own middle. What R sends back to P by the mirror is some 1e-5 of L_P.
    //
    // Both solves are far from it at few entries, and the truth is not at fault (the path tracer through the cells
    // confirms it). The mean of R, with 2 x 2 points and directions a column of the cell's table: at n 4, K 4 the gaze
    // is 81 to 83 % too dark (three streams) and the full solve 96 %; at n 16, K 8 the gaze 9 to 10 % and the full
    // solve 19 %. Piece by piece both are off by two fifths there (root mean square). The cause is not shown. With one
    // line a column the gaze's mean at n 16 comes within 3 %, by luck: its pieces are then off by two thirds.
    inline TruthCase mirror_in_cell(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.name = "mirror_in_cell";
        c.calculation = "a tile that sees a matte panel only in the mirror of the panel's own cell";
        const Colour rho{0.6, 0.3, 0.9}, rho_p{0.7, 0.8, 0.5}, m{0.8, 0.9, 0.7}, L{100.0, 80.0, 120.0};
        const Real a = 0.1, at = 0.8;
        const Vec3 mirror_lo{a, 0.05, 0.05}, mirror_hi{a, 1.15, 0.95}, panel_lo{at, 0.3, 0.3}, panel_hi{at, 0.7, 0.7};
        const Vec3 lamp_lo{0.2, 1.3, 0.3}, lamp_hi{0.6, 1.3, 0.7}, tile_lo{2.0, 1.5, 0.3}, tile_hi{2.0, 1.9, 0.7};
        auto scene = std::make_shared<Scene>();
        Material glass_back, matte;
        glass_back.rho = m;
        glass_back.mirror = true;
        matte.rho = rho_p;
        scene->materials = {glass_back, matte};
        // Two triangles whose front looks along +x (`plus`) or -x.
        const auto quad = [&](Vec3 lo, Vec3 hi, bool plus, int material) {
            const Vec3 p[4] = {lo, {lo.x, hi.y, lo.z}, hi, {lo.x, lo.y, hi.z}};
            for (const int second : {1, 2}) {
                Triangle t;
                t.p = plus ? std::array<Vec3, 3>{p[0], p[second], p[second + 1]}
                           : std::array<Vec3, 3>{p[0], p[second + 1], p[second]};
                t.material = material;
                scene->triangles.push_back(t);
            }
        };
        quad(mirror_lo, mirror_hi, true, 0);
        quad(panel_lo, panel_hi, false, 1);
        Region region;
        region.name = "cell of the mirror";
        region.centre = {0.5, 0.6, 0.5};
        region.half = {0.5, 0.6, 0.5};
        region.axis = {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}};
        scene->regions = {region};
        scene->camera.forward = {0.0, 0.0, -1.0};
        scene->camera.up = {0.0, 1.0, 0.0};
        c.cells.push_back(unified_scene(scene, k.n, k.K, {}, triangles_by(k)).cells.front());
        c.names.push_back(region.name);
        const int tile = lambert(c, "tile", k, tile_lo, tile_hi + Vec3{T, 0.0, 0.0}, {MINUS_X}, rho, {});
        lambert(c, "lamp", k, lamp_lo, lamp_hi + Vec3{0.0, T, 0.0}, {MINUS_Y}, {}, L);
        const auto image = [a](Vec3 p) { return Vec3{Real(2.0) * a - p.x, p.y, p.z}; };
        const Corners window = rectangle(mirror_lo, mirror_hi), lamp_face = rectangle(lamp_lo, lamp_hi);
        const Corners lamp_image = rectangle(image(lamp_lo), image(lamp_hi));
        const Corners panel_image = rectangle(image(panel_lo), image(panel_hi));
        const Vec3 back{-1.0, 0.0, 0.0};
        const auto lit = [=](Vec3 x) {
            return view_share(x, back, lamp_face) * (rho_p * L) +
                   view_share(x, back, seen_through(x, lamp_image, window)) * (rho_p * m * L);
        };
        constexpr int PARTS = 16;
        struct Part {
            Corners image;
            Colour light;
        };
        std::vector<Part> parts;
        Colour mean{};
        const Real step = (panel_hi.y - panel_lo.y) / PARTS;
        for (int i = 0; i < PARTS; ++i) {
            for (int j = 0; j < PARTS; ++j) {
                const Vec3 lo{at, panel_lo.y + static_cast<Real>(i) * step, panel_lo.z + static_cast<Real>(j) * step};
                const Vec3 hi = lo + Vec3{0.0, step, step};
                parts.push_back({rectangle(image(lo), image(hi)), lit(0.5 * (lo + hi))});
                mean = mean + (1.0 / (PARTS * PARTS)) * parts.back().light;
            }
        }
        // The panel in its own mirror, its mean light by the sum of the bounces.
        const Vec3 middle = 0.5 * (panel_lo + panel_hi);
        const Real own = view_share(middle, back, seen_through(middle, panel_image, window));
        const Colour whole = over(mean, grey(1.0) - own * (rho_p * m));
        for (int i = 0; i < PARTS; ++i) {
            for (int j = 0; j < PARTS; ++j) {
                const Vec3 x{at, panel_lo.y + (static_cast<Real>(i) + Real(0.5)) * step,
                             panel_lo.z + (static_cast<Real>(j) + Real(0.5)) * step};
                Colour& light = parts[static_cast<std::size_t>(i * PARTS + j)].light;
                light = light + view_share(x, back, seen_through(x, panel_image, window)) * (rho_p * m * whole);
            }
        }
        c.known.push_back({"tile", tile, MINUS_X, [=](Vec3 x) {
                               Colour sum{};
                               for (const Part& p : parts) {
                                   sum = sum + view_share(x, back, seen_through(x, p.image, window)) * p.light;
                               }
                               return rho * m * sum;
                           }});
        c.mean_levels = 2;
        look(c, {1.3, 1.8, 0.5}, {2.0, 1.7, 0.5}, {0.0, 1.0, 0.0}, 60.0);
        return c;
    }

    // SPECK. A box .04 wide whose top (rho) lies under a lamp, in front of a floor: L(x) = rho L share(lamp) on the
    // top, which sees nothing else that is lit. From the camera it spans less than a degree: whether the beams find it
    // is a question to the instrument, and where they do not the read must say that it is unknown (docs/gaze.md 3, 8).
    inline TruthCase speck(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.name = "speck";
        c.calculation = "rho L share(the lamp) on a box less than a degree wide";
        const Colour rho{0.6, 0.3, 0.9}, L{10.0, 8.0, 12.0};
        const Vec3 lamp_lo{-0.3, 2.0, -0.3}, lamp_hi{0.3, 2.0, 0.3};
        const int box = lambert(c, "speck", k, {-0.02, 0.96, -0.02}, {0.02, 1.0, 0.02}, {PLUS_Y}, rho, {});
        lambert(c, "floor", k, {-1.5, -T, -1.5}, {1.5, 0.0, 1.5}, {PLUS_Y}, {0.4, 0.4, 0.4}, {});
        lambert(c, "lamp", k, lamp_lo, lamp_hi + Vec3{0.0, T, 0.0}, {MINUS_Y}, {}, L);
        const Corners face = rectangle(lamp_lo, lamp_hi);
        c.known.push_back(
            {"speck", box, PLUS_Y, [=](Vec3 x) { return view_share(x, {0.0, 1.0, 0.0}, face) * (rho * L); }});
        look(c, {0.0, 2.6, 2.2}, {0.0, 0.7, 0.0}, {0.0, 1.0, 0.0}, 50.0);
        return c;
    }

    // BRIGHT BESIDE DIM. Two chains in contact side by side, their fronts in one plane, so that neither sees the other:
    // the lamps at their ends differ by ten million. Each has the light of its own sums; a stop that looks at the
    // brightest light, or at all of it, ends while the dim one is still dark.
    inline TruthCase bright_beside(const CaseCounts& k) {
        using namespace case_parts;
        TruthCase c;
        c.by_lines = true;
        c.name = "bright_beside";
        c.calculation = "two chains, each the sums of chain_model.hpp, one ten million times the other";
        constexpr int PANES = 6;
        for (const bool bright : {false, true}) {
            const Real x = bright ? 1.2 : 0.0, thick = 0.2;
            std::vector<ChainPane> panes;
            for (int i = 0; i < PANES; ++i) {
                panes.push_back({{0.4, 0.3, 0.5},
                                 {0.4, 0.5, 0.3},
                                 grey(i + 1 < PANES ? 0.0
                                      : bright      ? 1000000.0
                                                    : 0.1)});
            }
            const ChainAnswer whole = chain_answer(panes, 1.0, 1.0, 0.0);
            for (int i = 0; i < PANES; ++i) {
                const ChainPane& p = panes[static_cast<std::size_t>(i)];
                const Real z = -thick * static_cast<Real>(i);
                const std::string name = (bright ? "bright pane " : "dim pane ") + std::to_string(i);
                const int cell = lambert(c, name, k, {x, 0.0, z - thick}, {x + Real(1.0), 1.0, z}, {MINUS_Z, PLUS_Z},
                                         p.reflect, p.emit, p.transmit);
                const Colour front = whole.front[static_cast<std::size_t>(i)];
                c.known.push_back({name + " front", cell, PLUS_Z, [front](Vec3) { return front; }});
            }
        }
        look(c, {1.1, 0.5, 1.5}, {1.1, 0.5, 0.0}, {0.0, 1.0, 0.0}, 75.0);
        return c;
    }

    // NEIGHBOUR. A bright closed room, black outside, set against the outside of the case's cell `wall`. No light
    // leaves it, so the answers are the case's own.
    inline TruthCase with_neighbour(TruthCase c, const CaseCounts& k) {
        using namespace case_parts;
        c.name += "+neighbour";
        c.calculation += "; the closed room beside it sends nothing";
        Real right = 0.0;
        for (const UnifiedCell& cell : c.cells) {
            for (const FaceGeometry& f : cell.geometry.faces) {
                for (const Vec2 v : f.polygon) {
                    right = std::max(right, cell.placement.to_world(f.point(v)).x);
                }
            }
        }
        const Real lo = right + T;
        room(c, "bright room", k, {lo, 0.0, 0.0}, {lo + Real(1.0), 1.0, 1.0}, grey(0.5), grey(100.0));
        return c;
    }

    inline std::vector<std::string> case_names() {
        return {"facing",        "furnace",       "furnace_box", "furnace_all",   "opening",       "mirror",
                "glass",         "spot",          "lamp",        "lamp_reflects", "chain_contact", "chain_rooms",
                "chain_even",    "chain_slow",    "window_late", "screen_late",   "screen_open",   "screen_thin",
                "screen_sky",    "spot_late",     "own_screen",  "own_late",      "far_lamp",      "mirror_in_cell",
                "speck",         "bright_beside", "sky_boards",  "sky_boards_g",  "sky_boards_s",  "sky_boards_h",
                "sky_room",      "sky_wide",      "sky_wide_g",  "sky_wide_s",    "sky_wide_h",    "sky_furnace",
                "sky_panel",     "sky_panel_g",   "sky_panel_h", "sky_late",      "sky_late_g",    "sky_late_h",
                "turned_mirror", "turned_cell",   "turned_both", "turned_twice",  "turned_slab",   "opening+neighbour"};
    }

    inline TruthCase make_case(const std::string& name, const CaseCounts& k, int rooms) {
        const std::size_t plus = name.find("+neighbour");
        if (plus != std::string::npos) {
            return with_neighbour(make_case(name.substr(0, plus), k, rooms), k);
        }
        if (name == "facing") {
            return facing(k);
        }
        if (name == "furnace" || name == "furnace_box" || name == "furnace_all") {
            return furnace(k, name == "furnace" ? 0 : name == "furnace_box" ? 1 : 2);
        }
        if (name == "opening") {
            return opening(k);
        }
        if (name == "mirror") {
            return mirror(k);
        }
        if (name == "glass") {
            return glass(k);
        }
        if (name == "spot") {
            return spot(k);
        }
        if (name == "lamp" || name == "lamp_reflects") {
            return lamp_alone(k, name == "lamp_reflects");
        }
        if (name == "chain_even") {
            return chain(k, rooms, ChainKind::EVEN);
        }
        if (name == "chain_slow") {
            return chain(k, rooms, ChainKind::SLOW);
        }
        if (name.rfind("sky_", 0) == 0) {
            const std::string last = name.substr(name.size() - 2);
            const SkyKind kind = last == "_h"   ? SkyKind::HORIZON
                                 : last == "_g" ? SkyKind::GRADIENT
                                 : last == "_s" ? SkyKind::SUNSET
                                                : SkyKind::UNIFORM;
            const std::string sky = kind == SkyKind::UNIFORM ? name : name.substr(0, name.size() - 2);
            if (sky == "sky_boards") {
                return sky_boards(k, kind);
            }
            if (sky == "sky_room" || sky == "sky_wide") {
                return sky_room(k, kind, sky == "sky_wide");
            }
            if (sky == "sky_furnace" && kind == SkyKind::UNIFORM) {
                return sky_furnace(k);
            }
            if (sky == "sky_panel") {
                return sky_panel(k, kind);
            }
            if (sky == "sky_late" && kind != SkyKind::SUNSET) {
                return sky_late(k, kind);
            }
        }
        if (name == "turned_mirror" || name == "turned_cell" || name == "turned_both") {
            return turned_mirror(k, name == "turned_mirror" ? Turned::MIRROR
                                    : name == "turned_cell" ? Turned::CELL
                                                            : Turned::BOTH);
        }
        if (name == "turned_twice") {
            return turned_twice(k);
        }
        if (name == "turned_slab") {
            return turned_slab(k);
        }
        if (name == "spot_late") {
            return spot_late(k);
        }
        if (name == "window_late" || name == "screen_late" || name == "screen_open" || name == "screen_thin") {
            const Real open = name == "window_late"   ? 1.0
                              : name == "screen_late" ? SCREEN_OPEN
                              : name == "screen_open" ? 0.3
                                                      : 0.01;
            return window_late(k, name, open, Behind::LAMP);
        }
        if (name == "own_screen" || name == "screen_sky") {
            return window_late(k, name, SCREEN_OPEN, name == "own_screen" ? Behind::OWN_LINES : Behind::SKY);
        }
        if (name == "own_late") {
            return own_late(k);
        }
        if (name == "chain_contact" || name == "chain_rooms") {
            return chain(k, rooms, name == "chain_contact" ? ChainKind::CONTACT : ChainKind::ROOMS);
        }
        if (name == "far_lamp") {
            return far_lamp(k);
        }
        if (name == "mirror_in_cell") {
            return mirror_in_cell(k);
        }
        if (name == "speck") {
            return speck(k);
        }
        if (name == "bright_beside") {
            return bright_beside(k);
        }
        throw std::invalid_argument("no truth of the name " + name);
    }

}  // namespace bolt::truth
