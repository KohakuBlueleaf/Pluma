// The connection to a lamp of several pieces (region_emitters.hpp, `toward`): a glowing bar of two radiances that a wall
// point sees from close by, and bulbs of some hundred and some thousand pieces, half of them turned away from any point. The mean of the
// draws is the irradiance in closed form (each piece a polygon above the horizon, by its edges), no density is below the
// bound the cell states, no draw of the few pieces of the bar is lost on one turned away, and the scatter of one draw is
// printed.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <random>
#include <vector>

#include "bolt/core/squares.hpp"
#include "bolt/core/sum.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int DRAWS = 1 << 20;
    constexpr Real STANDARD_ERRORS = 4, DIM = 5, BRIGHT = 15;

    // Outward, counter-clockwise.
    struct Piece {
        std::array<Vec3, 3> p;
        Real radiance;
    };
    using Lamp = std::vector<Piece>;

    Lamp bar() {
        const Vec3 lo{-0.7, 0.0, 0.0}, d{1.4, 0.02, 0.03}, x{d.x, 0, 0}, y{0, d.y, 0}, z{0, 0, d.z};
        struct Face {
            Vec3 corner, u, v;
            Real radiance;
        };
        Lamp out;
        for (const Face& f : {Face{lo, x, z, BRIGHT}, Face{lo + y, z, x, DIM}, Face{lo, y, x, DIM}, Face{lo + z, x, y, DIM},
                              Face{lo, z, y, BRIGHT}, Face{lo + x, y, z, BRIGHT}}) {
            const Vec3 a = f.corner, b = a + f.u, c = b + f.v, e = a + f.v;
            out.push_back({{a, b, c}, f.radiance});
            out.push_back({{a, c, e}, f.radiance});
        }
        return out;
    }
    // A ball of radius .03, `around` x `up`.
    Lamp bulb(int around, int up) {
        const auto at = [&](int i, int j) {
            const Real phi = 2 * PI * i / around, theta = PI * j / up;
            return Real(0.03) * Vec3{std::sin(theta) * std::cos(phi), std::cos(theta), -std::sin(theta) * std::sin(phi)};
        };
        Lamp out;
        for (int i = 0; i < around; ++i) {
            for (int j = 0; j < up; ++j) {
                const Vec3 a = at(i, j), b = at(i, j + 1), c = at(i + 1, j + 1), d = at(i + 1, j);
                if (j + 1 < up) {
                    out.push_back({{a, b, c}, BRIGHT});
                }
                if (j > 0) {
                    out.push_back({{a, c, d}, BRIGHT});
                }
            }
        }
        return out;
    }

    std::vector<UnifiedCell> cells_of(const Lamp& lamp) {
        auto scene = std::make_shared<Scene>();
        scene->name = "lamp";
        scene->camera.width = scene->camera.height = 1;
        scene->materials.resize(2);
        scene->materials[0].emitted = {DIM, DIM, DIM};
        scene->materials[1].emitted = {BRIGHT, BRIGHT, BRIGHT};
        scene->regions.push_back({"lamp", {}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, 1, 1}});
        for (const Piece& piece : lamp) {
            Triangle t;
            t.material = piece.radiance > DIM ? 1 : 0;
            t.p = piece.p;
            scene->triangles.push_back(t);
        }
        return unified_scene(scene, 2, 2, {}, {}).cells;
    }

    // At x, on a surface that looks along `normal` and has the whole lamp above it; the lamp is convex.
    Real irradiance(const Lamp& lamp, Vec3 x, Vec3 normal) {
        CompensatedSum sum;
        for (const Piece& piece : lamp) {
            if (!(dot(cross(piece.p[1] - piece.p[0], piece.p[2] - piece.p[0]), x - piece.p[0]) > 0)) {
                continue;  // turned away
            }
            for (std::size_t k = 0; k < 3; ++k) {
                const Vec3 a = normalize(piece.p[k] - x), b = normalize(piece.p[(k + 1) % 3] - x), across = cross(a, b);
                sum += -0.5 * piece.radiance * std::atan2(length(across), dot(a, b)) * dot(normal, normalize(across));
            }
        }
        return sum.value();
    }

    int failed = 0;
    void check(const char* name, const Lamp& lamp, const std::vector<Vec3>& points, Vec3 normal, bool none_lost) {
        const std::vector<UnifiedCell> cells = cells_of(lamp);
        const auto cell = std::find_if(cells.begin(), cells.end(), [](const UnifiedCell& c) { return static_cast<bool>(c.source.toward) && c.source.analytic_count > 0; });
        if (cell == cells.end() || cell->source.analytic_count != static_cast<int>(lamp.size())) {
            std::printf("%s: the lamp was not made: FAILED\n", name);
            ++failed;
            return;
        }
        std::printf("%s of %zu pieces\n", name, lamp.size());
        std::mt19937 draw(5);
        std::uniform_real_distribution<Real> number(0, 1);
        for (const Vec3 x : points) {
            const Real right = irradiance(lamp, x, normal);
            const Vec3 local = cell->placement.to_local(x);
            const Real bound = cell->source.toward_density_lower(local);
            CompensatedSum sum, square;
            int none = 0, under = 0;
            Real least = std::numeric_limits<Real>::infinity();
            for (int i = 0; i < DRAWS; ++i) {
                const SourceToward t = cell->source.toward(local, {number(draw), number(draw)});
                if (!(t.density > 0)) {
                    ++none;
                    continue;
                }
                under += t.density < bound ? 1 : 0;
                least = std::min(least, t.density);
                const Vec3 way = normalize(cell->placement.to_world(t.point) - x);
                const Real value = std::max<Real>(0, dot(way, normal)) * t.radiance.x / t.density;
                sum += value;
                square += value * value;
            }
            const Real n = DRAWS, mean = sum.value() / n, off = std::abs(mean / right - 1);
            const Real scatter = std::sqrt(std::max<Real>(0, square.value() / n - mean * mean)) / mean;
            const Real most = STANDARD_ERRORS * scatter / std::sqrt(n);
            const bool ok = off < most && under == 0 && bound > 0 && !(none_lost && none > 0);
            failed += ok ? 0 : 1;
            std::printf("  from (%5.2f %5.2f %5.2f): %.6f, by the draws %.6f (off %.1e, at most %.1e); lost %.1f %%; below the bound %d, bound over the least drawn %.2f; scatter of one draw %.2f: %s\n",
                        static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z), static_cast<double>(right), static_cast<double>(mean), static_cast<double>(off), static_cast<double>(most), static_cast<double>(100 * none / n), under, static_cast<double>(bound / least), static_cast<double>(scatter), ok ? "ok" : "FAILED");
        }
    }
}  // namespace

int main() {
    // A wall behind the bar, below it; a ceiling over the bulb, near and far, straight above and aside.
    check("a bar", bar(), {{0.2, -0.01, -0.01}, {0.2, -0.05, -0.01}, {0.2, -0.3, -0.01}, {0.2, -1.0, -0.01}}, {0, 0, 1}, true);
    check("a bulb", bulb(16, 8), {{0, 0.04, 0}, {0.02, 0.2, 0.01}, {0.3, 0.1, 0}, {1.0, 1.0, 0.4}}, {0, -1, 0}, false);
    check("a bulb", bulb(32, 16), {{0, 0.04, 0}, {0.02, 0.2, 0.01}, {0.3, 0.1, 0}, {1.0, 1.0, 0.4}}, {0, -1, 0}, false);
    check("a bulb", bulb(64, 32), {{0, 0.04, 0}, {0.02, 0.2, 0.01}, {0.3, 0.1, 0}, {1.0, 1.0, 0.4}}, {0, -1, 0}, false);
    std::printf(failed ? "%d FAILED\n" : "all hold\n", failed);
    return failed ? 1 : 0;
}
