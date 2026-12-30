// No line passes between two triangles that share an edge or a corner (docs/implementation/ownership.md 2, "A line on an
// edge"): from inside closed bodies lines are aimed at every shared edge and at every corner, through each search that the
// front ends make, and every one of them meets the body. The bodies: a ball of uneven triangles, the same far from the
// origin and the same made small, and a box whose faces are cut along their diagonals and seen from its middle, so that
// lines lie on the edges exactly. Then a ball that four regions cut, cell by cell, with the pieces that the ownership
// makes: lines from inside a cell at the edges in it, close to the cut corners. Then points on the cuts of a face's plane, one of whose parts always holds them.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "../../../src/frontend/formula/geometry/formula_geometry.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/pieces/piece_tree.hpp"
#include "bolt/frontend/triangles/pieces/primitive.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;
    using Triangles = std::vector<std::array<Vec3, 3>>;

    constexpr int ORIGINS = 20, ON_EDGE = 40, POINTS = 200000;
    constexpr Real FAR = 1000;
    // What is left out at either end of an edge's stretch in a cell.
    constexpr Real INNER = Real(1) / 512;
    int failures = 0;

    Real number(std::uint64_t a, std::uint64_t b, std::uint64_t c) {
        return keyed_uniform(11, a, b, c);
    }
    void hold(const std::string& what, long passed, long of) {
        failures += passed == 0 ? 0 : 1;
        std::printf("%-58s %ld of %ld pass%s\n", what.c_str(), passed, of, passed == 0 ? "" : "  FAILED");
        std::fflush(stdout);
    }

    // An octahedron whose triangles are cut in four `times` times, its corners at uneven distances from `middle`; two
    // triangles that share a corner hold the same numbers.
    Triangles ball(int times, Vec3 middle, Real size) {
        std::vector<Vec3> at{{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
        std::vector<std::array<int, 3>> faces;
        for (const int x : {0, 1}) {
            for (const int y : {2, 3}) {
                for (const int z : {4, 5}) {
                    faces.push_back({x, y, z});
                }
            }
        }
        for (int k = 0; k < times; ++k) {
            std::map<std::pair<int, int>, int> middles;
            const auto between = [&](int a, int b) {
                const auto [found, fresh] = middles.try_emplace({std::min(a, b), std::max(a, b)}, static_cast<int>(at.size()));
                if (fresh) {
                    at.push_back(normalize(at[static_cast<std::size_t>(a)] + at[static_cast<std::size_t>(b)]));
                }
                return found->second;
            };
            std::vector<std::array<int, 3>> finer;
            for (const auto& [a, b, c] : faces) {
                const int ab = between(a, b), bc = between(b, c), ca = between(c, a);
                finer.insert(finer.end(), {{a, ab, ca}, {ab, b, bc}, {ca, bc, c}, {ab, bc, ca}});
            }
            faces = std::move(finer);
        }
        for (std::size_t i = 0; i < at.size(); ++i) {
            at[i] = middle + (size * (Real(0.9) + Real(0.2) * number(i, 0, 0))) * at[i];
        }
        Triangles out;
        for (const auto& f : faces) {
            out.push_back({at[static_cast<std::size_t>(f[0])], at[static_cast<std::size_t>(f[1])], at[static_cast<std::size_t>(f[2])]});
        }
        return out;
    }

    Triangles box() {
        Triangles out;
        for (int axis = 0; axis < 3; ++axis) {
            for (const Real side : {Real(-1), Real(1)}) {
                const auto at = [&](Real u, Real v) {
                    return axis == 0 ? Vec3{side, u, v} : axis == 1 ? Vec3{v, side, u} : Vec3{u, v, side};
                };
                out.push_back({at(-1, -1), at(1, -1), at(1, 1)});
                out.push_back({at(-1, -1), at(1, 1), at(-1, 1)});
            }
        }
        return out;
    }

    // The searches of the front ends over some triangles: which of them find nothing on a line.
    constexpr std::size_t SEARCHES = 5;
    using Passed = std::array<long, SEARCHES>;
    class Searches {
    public:
        explicit Searches(const Triangles& body)
            : body_(body), numbers_(made(body.size())), pieces_(made(body)), tree_(pieces_, numbers_), formula_(body_, numbers_, numbers_) {}
        Searches(const Searches&) = delete;
        Searches& operator=(const Searches&) = delete;

        void ask(Vec3 o, Vec3 d, bool view, Passed& passed) const {
            const Real none = std::numeric_limits<Real>::infinity();
            std::array<detail::TriangleTree::Layers, 2> pair;
            detail::TriangleTree::Layers layers;
            Real t = none;
            passed[0] += tree_.nearest(pieces_, o, d, -1, &t) < 0;
            t = none;
            passed[1] += formula_.nearest(o, d, -1, &t) < 0;
            formula_.all_hits(o, d, none, &layers);
            passed[2] += layers.empty();
            formula_.paired_hits({o, o}, d, {none, none}, pair);
            passed[3] += pair[0].empty() || pair[1].empty();
            if (view) {
                std::vector<detail::TriangleTree::EntrySample> sample(1);
                sample[0].origin = o;
                sample[0].leaves = false;
                formula_.raster_entries(d, sample);
                passed[4] += sample[0].hits.empty();
            }
        }

    private:
        static std::vector<int> made(std::size_t count) {
            std::vector<int> out;
            for (std::size_t i = 0; i < count; ++i) {
                out.push_back(static_cast<int>(i));
            }
            return out;
        }
        static std::vector<Piece> made(const Triangles& body) {
            std::vector<Piece> out(body.size());
            for (std::size_t i = 0; i < body.size(); ++i) {
                out[i].p = body[i];
                out[i].plane = static_cast<int>(i);
            }
            return out;
        }

        const Triangles body_;
        const std::vector<int> numbers_;
        const std::vector<Piece> pieces_;
        const PieceTree tree_;
        const detail::TriangleTree formula_;
    };

    void say(const std::string& name, const Passed& passed, long lines, long views) {
        const char* const searches[] = {"the pieces' nearest", "the formula's nearest", "all layers", "two at once", "a view's"};
        for (std::size_t s = 0; s < SEARCHES; ++s) {
            hold(name + ", " + searches[s], passed[s], s == 4 ? views : lines);
        }
    }

    // `spread`: how far from `middle` the lines begin, as a part of `size`.
    void aim(const std::string& name, const Triangles& body, Vec3 middle, Real size, Real spread) {
        const Searches searches(body);
        Passed passed{};
        long lines = 0;
#pragma omp parallel for reduction(+ : lines) schedule(dynamic, 8)
        for (std::size_t i = 0; i < body.size(); ++i) {
            Passed here{};
            for (int k = 0; k < 3; ++k) {
                const Vec3 a = body[i][static_cast<std::size_t>(k)], b = body[i][static_cast<std::size_t>((k + 1) % 3)];
                for (int n = 0; n < ORIGINS * ON_EDGE; ++n) {
                    const auto key = static_cast<std::uint64_t>(n);
                    const std::uint64_t edge = 3 * i + static_cast<std::uint64_t>(k);
                    const Vec3 off{number(edge, key, 1) - Real(0.5), number(edge, key, 2) - Real(0.5), number(edge, key, 3) - Real(0.5)};
                    const Vec3 o = middle + (spread * size) * off;
                    // (Every eighth at the corner.)
                    const Vec3 d = normalize(a + (n % 8 == 0 ? Real(0) : number(edge, key, 4)) * (b - a) - o);
                    searches.ask(o, d, n % 8 < 2, here);
                    ++lines;
                }
            }
#pragma omp critical
            for (std::size_t s = 0; s < passed.size(); ++s) {
                passed[s] += here[s];
            }
        }
        say(name, passed, lines, lines / 4);
    }

    // The ball in four regions that meet beside its middle.
    void cut_by_regions() {
        constexpr Real AT_X = Real(0.125), AT_Y = Real(-0.0625), OUT = 1.5;
        const Triangles body = ball(3, {}, 1);
        Scene scene;
        scene.name = "a ball in four regions";
        scene.materials.resize(1);
        for (const auto& p : body) {
            Triangle t;
            t.p = p;
            t.two_sided = true;
            scene.triangles.push_back(t);
        }
        for (const Real x : {Real(-1), Real(1)}) {
            for (const Real y : {Real(-1), Real(1)}) {
                scene.regions.push_back({"region", {(AT_X + x * OUT) / 2, (AT_Y + y * OUT) / 2, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                                         {(OUT - x * AT_X) / 2, (OUT - y * AT_Y) / 2, OUT}});
            }
        }
        const Ownership own = own_scene(scene);
        Passed passed{};
        long lines = 0, views = 0, cut = 0;
        for (std::size_t c = 0; c < own.cells.size(); ++c) {
            Triangles pieces;
            for (const Piece& p : own.cells[c]) {
                pieces.push_back(p.p);
            }
            const Searches searches(pieces);
            const Real x = c / 2 == 0 ? -1 : 1, y = c % 2 == 0 ? -1 : 1;
            for (std::size_t e = 0; e < 3 * body.size(); ++e) {
                const Vec3 a = body[e / 3][e % 3], b = body[e / 3][(e + 1) % 3];
                // The stretch of the edge in the cell.
                Real from = 0, to = 1;
                for (const auto& [at_a, at_b] : {std::pair{x * (a.x - AT_X), x * (b.x - AT_X)}, std::pair{y * (a.y - AT_Y), y * (b.y - AT_Y)}}) {
                    if (at_a <= 0 && at_b <= 0) {
                        to = -1;
                    } else if (at_a < 0) {
                        from = std::max(from, at_a / (at_a - at_b));
                    } else if (at_b < 0) {
                        to = std::min(to, at_a / (at_a - at_b));
                    }
                }
                if (!(to > from) || (from == 0 && to == 1)) {
                    continue;
                }
                ++cut;
                for (int n = 0; n < ORIGINS * ON_EDGE; ++n) {
                    const auto key = static_cast<std::uint64_t>(n);
                    // (Not at the cut corner itself: a line there may meet the body in the next cell. Half of them near it.)
                    const Real part = number(e, key, 4), near = from > 0 ? part * part * part : 1 - part * part * part;
                    const Real along = from + (to - from) * (INNER + (1 - 2 * INNER) * (n % 2 == 0 ? part : near));
                    const Vec3 o{AT_X + x * Real(0.3) * number(e, key, 1), AT_Y + y * Real(0.3) * number(e, key, 2), Real(0.6) * number(e, key, 3) - Real(0.3)};
                    searches.ask(o, normalize(a + along * (b - a) - o), n % 8 == 0, passed);
                    ++lines;
                    views += n % 8 == 0;
                }
            }
        }
        hold("cells whose edges are all whole", cut == 0, 4);
        say("a ball in four regions", passed, lines, views);
    }

    // A square cut into the triangles about an uneven point inside it: points on the cuts.
    void in_a_plane() {
        long passed = 0;
        for (int n = 0; n < POINTS; ++n) {
            const auto key = static_cast<std::uint64_t>(n);
            const Vec2 c{Real(0.2) + Real(0.6) * number(key, 1, 7), Real(0.2) + Real(0.6) * number(key, 2, 7)};
            const std::array<Vec2, 4> corner{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}, Vec2{0, 1}};
            const Vec2 q = c + number(key, 3, 7) * (corner[static_cast<std::size_t>(n % 4)] - c);
            bool met = false;
            for (std::size_t k = 0; k < 4; ++k) {
                met = met || point_in_triangle_2d(q, {c, corner[k], corner[(k + 1) % 4]});
            }
            passed += !met;
        }
        hold("a point on the cuts of a face", passed, POINTS);
    }
}  // namespace

int main() {
    aim("a ball", ball(3, {}, 1), {}, 1, 1);
    aim("the ball far away", ball(3, {FAR, -FAR / 3, FAR / 7}, 1), {FAR, -FAR / 3, FAR / 7}, 1, 1);
    aim("the ball small", ball(3, {}, Real(1e-3)), {}, Real(1e-3), 1);
    aim("a box from its middle", box(), {}, 1, 0);
    aim("the box from beside it", box(), {}, 1, 1);
    cut_by_regions();
    in_a_plane();
    std::printf("%s\n", failures == 0 ? "all hold" : "NOT GOOD");
    return failures;
}
