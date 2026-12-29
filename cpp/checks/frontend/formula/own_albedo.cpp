// The reflectance of a patch is that of its own surface (docs/implementation/unified_cell.md 5.5 C, PatchSet): the mean of its texture
// over what is open of it, whatever lines the tables have. A floor in a cell of 8 by 8 bins, with (a) a picture that varies
// over many patches, (b) black and white squares finer than a patch, (c) one colour, as a number and as a picture, and
// (d) a dark picture with a white part under the foot of a block that stands on it, which has a second shell in its first. Held: the reflectance of every patch
// against the mean of a fine even grid of points of the floor that asks nothing of the patch but which one holds the point;
// of one colour to the bit; under the block nothing of the white, for every patch that is open in part, and all of it in the
// patches the block covers whole. And the tables hold that number, by one line a side.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <vector>

#include "../../../src/frontend/formula/operator/formula_closed.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/base_colour.hpp"

namespace {
    using namespace bolt;

    constexpr int BINS = 8, GRID = 1536, TEXELS = 16;
    constexpr Real HALF = 0.8, FLOOR = -0.5;
    // The block's foot: whole texels of (d), and parts of bins, which are 0.25 wide.
    constexpr Real FOOT_LO = 0, FOOT_HI = 0.4;
    int failures = 0;

    void hold(const char* what, Real value, Real allowed) {
        const bool good = value <= allowed;
        failures += good ? 0 : 1;
        std::printf("  %-74s %.3e (allowed %.1e)%s\n", what, double(value), double(allowed), good ? "" : "  FAILED");
    }

    // A picture of n by n texels, from 0 to 255 by its texel.
    Texture picture(int n, const std::function<int(int, int)>& of) {
        Texture t;
        t.nearest = true;
        t.image.width = t.image.height = n;
        t.image.channels = 3;
        for (int y = 0; y < n; ++y) {
            for (int x = 0; x < n; ++x) {
                t.image.bytes.insert(t.image.bytes.end(), 3, static_cast<std::uint8_t>(of(x, y)));
            }
        }
        return t;
    }

    // A floor that shows the picture `repeats` times a side, with a block on it or not.
    std::shared_ptr<Scene> floor(const Texture* texture, Real repeats, bool block) {
        auto s = std::make_shared<Scene>();
        s->name = "floor";
        s->camera.width = s->camera.height = 1;
        s->materials.resize(2);
        s->materials[0].rho = {0.7, 0.6, 0.5};
        s->materials[1].rho = {0.3, 0.3, 0.3};
        if (texture != nullptr) {
            s->textures.push_back(*texture);
            s->materials[0].base_texture = 0;
        }
        s->regions.push_back({"floor", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, 1, 1}});
        const auto add = [&](Vec3 a, Vec3 b, Vec3 c, int material, int mesh) {
            Triangle t;
            t.p = {a, b, c};
            t.material = material;
            t.mesh = mesh;
            for (int k = 0; k < 3; ++k) {
                const Vec3 p = t.p[static_cast<std::size_t>(k)];
                t.uv[static_cast<std::size_t>(k)] = {repeats * (p.x + HALF) / (2 * HALF), repeats * (p.z + HALF) / (2 * HALF)};
            }
            s->triangles.push_back(t);
        };
        const auto quad = [&](Vec3 a, Vec3 b, Vec3 c, Vec3 d, int material, int mesh) {
            add(a, b, c, material, mesh);
            add(a, c, d, material, mesh);
        };
        quad({-HALF, FLOOR, -HALF}, {-HALF, FLOOR, HALF}, {HALF, FLOOR, HALF}, {HALF, FLOOR, -HALF}, 0, -1);
        // A block of one mesh with a second shell that runs into the first: a leg in its rail.
        const auto box = [&](Vec3 l, Vec3 h) {
            quad({l.x, l.y, l.z}, {h.x, l.y, l.z}, {h.x, l.y, h.z}, {l.x, l.y, h.z}, 1, 0);
            quad({l.x, h.y, l.z}, {l.x, h.y, h.z}, {h.x, h.y, h.z}, {h.x, h.y, l.z}, 1, 0);
            quad({l.x, l.y, l.z}, {l.x, h.y, l.z}, {h.x, h.y, l.z}, {h.x, l.y, l.z}, 1, 0);
            quad({l.x, l.y, h.z}, {h.x, l.y, h.z}, {h.x, h.y, h.z}, {l.x, h.y, h.z}, 1, 0);
            quad({l.x, l.y, l.z}, {l.x, l.y, h.z}, {l.x, h.y, h.z}, {l.x, h.y, l.z}, 1, 0);
            quad({h.x, l.y, l.z}, {h.x, h.y, l.z}, {h.x, h.y, h.z}, {h.x, l.y, h.z}, 1, 0);
        };
        if (block) {
            const Real middle = (FOOT_LO + FOOT_HI) / 2;
            box({FOOT_LO, FLOOR, FOOT_LO}, {FOOT_HI, FLOOR + Real(0.2), FOOT_HI});
            box({middle, FLOOR + Real(0.1), middle}, {FOOT_HI - Real(0.05), FLOOR + Real(0.6), FOOT_HI - Real(0.05)});
        }
        return s;
    }

    bool under(Vec3 x) {
        return x.x > FOOT_LO && x.x < FOOT_HI && x.z > FOOT_LO && x.z < FOOT_HI;
    }

    struct Found {
        // Of a patch of the floor: its number, what a fine grid finds over its open part, and the part that is open.
        Real rho = 0, truth = 0, open = 0;
    };

    // The patches of the floor; `tables`: the largest difference of the number the tables hold.
    std::vector<Found> patches(const std::shared_ptr<Scene>& scene, bool block, Real* tables) {
        KindChoice choice;
        choice.formula = false;
        UnifiedScene u = unified_scene(scene, BINS, 2, {}, choice);
        const AssembledScene assembled = assemble(u.cells, BINS, BINS, 1);
        const UnifiedCell& cell = u.cells[0];
        const std::vector<Piece> pieces = own_scene(*scene).cells[0];
        const CellEntries& entries = assembled.cell_entries[0];
        const detail::PatchSet set(*scene, pieces, cell.placement.origin, cell.geometry, entries, nullptr, false);
        const detail::ClosedTau made =
            detail::closed_tau(cell, *scene, set, pieces, entries, FormulaCounts{}, nullptr, nullptr);
        std::vector<Real> sum(static_cast<std::size_t>(set.count()), 0), open(sum), all(sum);
        for (int i = 0; i < GRID; ++i) {
            for (int j = 0; j < GRID; ++j) {
                const Vec3 x{HALF * (2 * (i + Real(0.5)) / GRID - 1), FLOOR, HALF * (2 * (j + Real(0.5)) / GRID - 1)};
                for (std::size_t p = 0; p < pieces.size(); ++p) {
                    const Triangle& t = scene->triangles[static_cast<std::size_t>(pieces[p].triangle)];
                    const Vec3 w = detail::barycentric(t.p, x), here = detail::barycentric(pieces[p].p, x);
                    if (t.material != 0 || std::min({here.x, here.y, here.z}) < 0) {
                        continue;
                    }
                    const int q = set.find(static_cast<int>(p), 1, x, -1);
                    if (q >= 0) {
                        const auto n = static_cast<std::size_t>(q);
                        all[n] += 1;
                        if (!block || !under(x)) {
                            open[n] += 1;
                            sum[n] += base_colour(*scene, pieces[p].triangle, w).x;
                        }
                    }
                    break;
                }
            }
        }
        std::vector<Found> found;
        *tables = 0;
        for (int q = 0; q < set.count(); ++q) {
            const auto n = static_cast<std::size_t>(q);
            if (all[n] > 0) {
                const Real rho = set.patch(q).rho.x;
                found.push_back({rho, open[n] > 0 ? sum[n] / open[n] : Real(0), open[n] / all[n]});
                const auto& column = made.tau.matrix_z[static_cast<std::size_t>(set.arriving_first(q))];
                *tables = std::max(*tables, column.empty() ? Real(1) : std::abs(column.front().second.x - rho));
            }
        }
        return found;
    }

    Real furthest(const std::vector<Found>& found) {
        Real most = 0;
        for (const Found& f : found) {
            most = std::max(most, std::abs(f.rho - f.truth));
        }
        return most;
    }
}  // namespace

int main() {
    // What an even rule of so many points may miss of a mean of numbers from 0 to 0.7.
    constexpr Real MISS = 0.02;
    Real tables = 0, worst_tables = 0;
    const Texture waves = picture(256, [](int x, int y) { return static_cast<int>(127.5 + 60 * std::sin(x * 0.05) + 60 * std::cos(y * 0.031 + x * 0.02)); });
    std::printf("a picture of slow waves\n");
    std::vector<Found> found = patches(floor(&waves, 1, false), false, &tables);
    worst_tables = std::max(worst_tables, tables);
    hold("a patch and the mean of its picture", furthest(found), MISS);
    const Texture squares = picture(2, [](int x, int y) { return x == y ? 255 : 0; });
    std::printf("black and white squares, seven and a bit to a patch\n");
    found = patches(floor(&squares, Real(23.7), false), false, &tables);
    worst_tables = std::max(worst_tables, tables);
    hold("a patch and the mean of its squares", furthest(found), MISS);

    std::printf("one colour\n");
    Real apart = 0;
    for (const Found& f : patches(floor(nullptr, 1, true), true, &tables)) {
        apart = std::max(apart, std::abs(f.rho - Real(0.7)));
    }
    worst_tables = std::max(worst_tables, tables);
    hold("a patch and its colour", apart, 0);
    const Texture grey = picture(4, [](int, int) { return 140; });
    const std::shared_ptr<Scene> plain = floor(&grey, 1, true);
    const Real colour = base_colour(*plain, 0, {1, 0, 0}).x;
    apart = 0;
    for (const Found& f : patches(plain, true, &tables)) {
        apart = std::max(apart, std::abs(f.rho - colour));
    }
    worst_tables = std::max(worst_tables, tables);
    hold("the same as a picture", apart, 0);

    std::printf("white under a block's foot, dark beside it\n");
    const Texture foot = picture(TEXELS, [](int x, int y) {
        const auto in = [](int k) { return k >= TEXELS / 2 && k < TEXELS / 2 + 4; };
        return in(x) && in(y) ? 255 : 60;
    });
    const std::shared_ptr<Scene> stood = floor(&foot, 1, true);
    Real lit = 0, shut = 0;
    int in_part = 0, whole = 0;
    for (const Found& f : patches(stood, true, &tables)) {
        if (f.open > 0) {
            in_part += f.open < 1 ? 1 : 0;
            lit = std::max(lit, std::abs(f.rho - f.truth));
        } else {
            ++whole;
            shut = std::max(shut, std::abs(f.rho - Real(0.7)));
        }
    }
    worst_tables = std::max(worst_tables, tables);
    std::printf("  %d patches open in part, %d covered whole\n", in_part, whole);
    hold("a patch and the mean of what is open of it", lit, 4 * numerics().check_two_level);
    hold("a patch covered whole, and white", shut, 4 * numerics().check_two_level);
    hold("no patch open in part, or none covered whole (0: both are)", in_part > 0 && whole > 0 ? 0 : 1, 0);
    hold("the number the tables hold, from the patch's", worst_tables, 0);
    std::printf(failures == 0 ? "PASS\n" : "%d FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}
