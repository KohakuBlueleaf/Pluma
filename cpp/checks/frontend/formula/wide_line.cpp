// The one line of an event's wide response (formulation 9.1; docs/implementation/unified_cell.md 5.5, I): a plate of dark plastic whose gloss is
// wider than a direction square, bare and under a coat, and a coated matt one, seen at several angles. (a) The density of
// the line, over the sphere, is 1 less what falls below the plate, and the mean of its weights is the integral of the
// kernel. (b) Weight times density is the kernel at every draw. (c) Each part is drawn by its share of what the event
// answers: far from the gloss the density of the bare plate is the matt part's share of the cosine law. (d) Of a few draws
// whose first numbers are laid evenly the gloss takes its share by no chance: their count about the mirror direction varies
// by less than half of what independent draws would.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/material/gltf.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int DRAWS = 1 << 18, POLAR = 1024, AZIMUTH = 1024, FEW = 12, TIMES = 4096;
    constexpr Real BASE = 0.2, ROUGHNESS = 0.3, STANDARD_ERRORS = 4.5;
    int failures = 0;

    void hold(const char* what, bool good, const char* numbers) {
        failures += good ? 0 : 1;
        std::printf("  %-62s %s%s\n", what, numbers, good ? "" : "  FAILED");
    }

    std::shared_ptr<Scene> plate(bool matt, bool coat) {
        auto s = std::make_shared<Scene>();
        s->name = "plate";
        s->camera.width = s->camera.height = 1;
        s->materials.resize(1);
        Material& m = s->materials[0];
        m.rho = {BASE, BASE, BASE};
        m.gltf = !matt;
        m.roughness = ROUGHNESS;
        if (coat) {
            m.coat.factor = 1;
            m.coat.roughness = Real(0.4);
        }
        s->regions.push_back({"plate", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, Real(0.1), 1}});
        const Vec3 at{-1, 0, -1}, u{0, 0, 2}, v{2, 0, 0};
        for (const auto& corners : {std::array<Vec3, 3>{at, at + u, at + u + v}, std::array<Vec3, 3>{at, at + u + v, at + v}}) {
            Triangle t;
            t.p = corners;
            s->triangles.push_back(t);
        }
        s->environment = {1, 1, 1};
        return s;
    }

    class Nothing final : public Receiver {
        void add(const Unknown&, Colour) override {}
    };

    Real even(int k, Real step) {
        const Real x = static_cast<Real>(k) * step;
        return x - std::floor(x);
    }

    int seen(const char* name, bool matt, bool coat) {
        std::printf("%s\n", name);
        const std::shared_ptr<Scene> scene = plate(matt, coat);
        const UnifiedScene made = unified_scene(scene, 8, 4, {}, {});
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : made.cells) {
            cells.push_back(&c);
        }
        const Carrier bare(cells);
        gaze::AssetStore store;
        gaze::World held(bare, {4, 4, 16, 1}, 1, store);
        const UnifiedCell& cell = held.asset(0).bound;
        int wide = 0;
        for (const Real cos_o : {Real(0.9), Real(0.6), Real(0.35)}) {
            Line line;
            line.start = Line::Start::INSIDE;
            line.carries = Line::Carries::RADIANCE;
            line.weight = {1, 1, 1};
            line.direction = {std::sqrt(1 - cos_o * cos_o), -cos_o, 0};
            line.origin = Vec3{Real(0.1), 0, Real(0.13)} - (Real(0.05) / cos_o) * line.direction;
            Nothing nothing;
            const Answer a = cell.rays.answer(line, nothing);
            if (a.kind != Answer::Kind::EVENT || a.handle.lattice > 0) {
                continue;
            }
            ++wide;
            const auto about = [&](Vec3 d) { return dot(normalize(d - line.direction), Vec3{0, 1, 0}) > Real(0.97); };
            // By midpoints of the polar cosine and the azimuth over the upper half; nothing goes below.
            Real density = 0, value = 0, near = 0;
#pragma omp parallel for reduction(+ : density, value, near)
            for (int i = 0; i < POLAR; ++i) {
                Real d1 = 0, v1 = 0, n1 = 0;
                for (int j = 0; j < AZIMUTH; ++j) {
                    const Real y = (i + Real(0.5)) / POLAR, r = std::sqrt(1 - y * y), phi = 2 * PI * (j + Real(0.5)) / AZIMUTH;
                    const Vec3 d{r * std::cos(phi), y, r * std::sin(phi)};
                    const KernelValue k = cell.rays.kernel(a.handle, Toward{false, d});
                    d1 += k.density;
                    v1 += k.value.x;
                    n1 += about(d) ? k.density : Real(0);
                }
                const Real one = 2 * PI / (Real(POLAR) * AZIMUTH);
                density += one * d1;
                value += one * v1;
                near += one * n1;
            }
            const Vec3 weigh{Real(0.7548776662466927), Real(0.5698402909980532), 0};
            Real sum = 0, squares = 0, below = 0, close = 0, apart = 0;
#pragma omp parallel for reduction(+ : sum, squares, below, close) reduction(max : apart)
            for (int b = 0; b < 256; ++b) {
                Real s1 = 0, s2 = 0, b1 = 0, c1 = 0;
                for (int k = b * (DRAWS / 256); k < (b + 1) * (DRAWS / 256); ++k) {
                    const LineDraw d = cell.rays.line(a.handle, a.lines, {even(k, weigh.x), even(k, weigh.y)});
                    if (!(d.density > 0) || !(d.direction.y > 0)) {
                        b1 += 1;
                        continue;
                    }
                    s1 += d.weight.x;
                    s2 += d.weight.x * d.weight.x;
                    c1 += about(d.direction) ? Real(1) : Real(0);
                    const Real there = cell.rays.kernel(a.handle, Toward{false, d.direction}).value.x;
                    apart = std::max(apart, std::fabs(d.weight.x * d.density - there) / std::max(there, numerics().check_legal_round));
                }
                sum += s1 / DRAWS;
                squares += s2 / DRAWS;
                below += b1 / DRAWS;
                close += c1 / DRAWS;
            }
            // (The error of independent draws: more than that of even ones.)
            const Real scatter = std::sqrt(std::max(squares - sum * sum, Real(0)) / DRAWS), half = std::sqrt(Real(0.25) / DRAWS);
            char text[220];
            std::snprintf(text, sizeof text, "%.5f and %.5f below; %.5f against %.5f", double(density), double(below), double(sum), double(value));
            hold("the density and what falls below; the weights, the kernel", std::fabs(density + below - 1) < STANDARD_ERRORS * half && std::fabs(sum - value) < STANDARD_ERRORS * std::max(scatter, half * value), text);
            std::snprintf(text, sizeof text, "apart by %.2g", double(apart));
            hold("weight times density is the kernel", apart <= 16 * numerics().check_legal_round, text);
            std::snprintf(text, sizeof text, "%.4f of the draws, %.4f of the density", double(close), double(near));
            hold("about the mirror", std::fabs(close - near) < STANDARD_ERRORS * half, text);
            if (!matt && !coat) {
                // Backwards along the line and low: no gloss of this width goes there.
                const RoughBudgets b = rough_budgets(scene->materials[0], cos_o);
                const Vec3 back = normalize(Vec3{-line.direction.x, Real(0.6), Real(1.5)});
                const Real share = cell.rays.kernel(a.handle, Toward{false, back}).density * PI / back.y,
                           due = b.diffuse.x / (b.diffuse.x + b.reflected.x);
                std::snprintf(text, sizeof text, "%.4f, by the albedos %.4f", double(share), double(due));
                hold("the matt part's share of the draws", std::fabs(share - due) < Real(0.03) * due, text);
            }
            Real count = 0, count2 = 0;
            for (int t = 0; t < TIMES; ++t) {
                Real found = 0;
                for (int k = 0; k < FEW; ++k) {
                    const LineDraw d = cell.rays.line(a.handle, a.lines, {(k + even(t, weigh.x)) / FEW, even(k + 31 * t, weigh.y)});
                    found += d.density > 0 && about(d.direction) ? Real(1) : Real(0);
                }
                count += found / TIMES;
                count2 += found * found / TIMES;
            }
            const Real varies = count2 - count * count, independent = FEW * near * (1 - near);
            std::snprintf(text, sizeof text, "%.2f of %d, variance %.3f, of independent ones %.3f", double(count), FEW, double(varies), double(independent));
            hold("a few even draws: those about the mirror", varies < Real(0.5) * independent, text);
        }
        return wide;
    }
}  // namespace

int main() {
    const int wide = seen("plastic", false, false) + seen("plastic under a coat", false, true) + seen("matt under a coat", true, true);
    char text[60];
    std::snprintf(text, sizeof text, "%d of 9", wide);
    hold("views whose lobes are all wide", wide >= 6, text);
    std::printf("%s\n", failures == 0 ? "PASSED" : "FAILED");
    return failures == 0 ? 0 : 1;
}
