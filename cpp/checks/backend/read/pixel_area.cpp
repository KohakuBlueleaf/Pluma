// The lines of a pixel among closed groups (docs/read_halves.md 4c): the cells that each goes through, and where it enters them,
// against the same line followed from region to region; that no pixel that meets a group is left out; and the mean of what the
// lines leave against a fine lattice of lines.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/camera/pixel_cut.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/frontend/handmade/lambert_box.hpp"

namespace {
    using namespace bolt;

    constexpr int SIDE = 32;  // the lattice's lines a side of a pixel
    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-72s %.8f  expected %.8f  allowed %.1e%s\n", what.c_str(), double(got), double(expected), double(allowed),
                    good ? "" : "  FAILED");
    }

    UnifiedCell body(Vec3 lo, Vec3 hi, Real albedo) {
        LambertFaces f;
        f.lit.fill(true);
        f.reflect = {albedo, albedo, albedo};
        HandmadeCell h = lambert_box(Real(0.5) * (hi - lo), 2, 2, f);
        h.cell.placement.origin = Real(0.5) * (lo + hi);
        return std::move(h.cell);
    }
    // A group of 8 bodies in the box [at, at + 1].
    UnifiedCell group(Vec3 at) {
        std::vector<UnifiedCell> members;
        for (int k = 0; k < 8; ++k) {
            const Vec3 lo = at + Vec3{Real(0.1) + Real(0.5) * (k & 1), Real(0.1) + Real(0.45) * (k >> 1 & 1), Real(0.05) + Real(0.5) * (k >> 2)};
            members.push_back(body(lo, lo + Vec3{0.3, 0.25, 0.35}, 0.6));
        }
        return group_cell(std::move(members), at, at + Vec3{1, 1, 1}, {2, 4, 8, 8, 16, 1024, 3}, nullptr);
    }

    class Rows : public Receiver {
    public:
        void add(const Unknown&, Colour) override {}
    };

}  // namespace

int main() {
    std::vector<UnifiedCell> cells;
    for (const Vec3 at : {Vec3{0, 0, 0}, Vec3{0.6, 0.3, -1.5}, Vec3{-0.8, -0.4, -3}, Vec3{0.2, -1.2, -1.2}}) {
        cells.push_back(group(at));
    }
    cells.push_back(body({-4, -4, -5}, {4, 4, -4.5}, 0.5));
    // A body that hides the last group from the pixels whose middle it covers.
    cells.push_back(body({-0.9, -0.9, -1.6}, {-0.5, 0.2, -1.4}, 0.5));
    std::vector<const UnifiedCell*> pointers;
    for (const UnifiedCell& c : cells) {
        pointers.push_back(&c);
    }
    const Carrier carrier(pointers);
    for (const Real away : {Real(6), Real(60)}) {
        CarryCamera camera;
        camera.position = {0.4, 0.7, away};
        camera.forward = Vec3{0.1, -0.1, -1} - camera.position;
        camera.fov_x_degrees = 50;
        camera.width = 48;
        camera.height = 27;
        const PixelCutter cutter(carrier, camera);
        int cut = 0, missed = 0, apart = 0;
        std::size_t most = 0;
        Real sum = 0, fine = 0, square = 0;
        const Vec3 forward = normalize(camera.forward), right = normalize(cross(forward, camera.up)), above = cross(right, forward);
        const Real step = 2 * std::tan(camera.fov_x_degrees * PI / 360) / camera.width;
        // What a line goes through before it meets a body, and what the groups leave of it.
        const auto followed = [&](Vec3 d, std::vector<PixelCut::Entered>* through) {
            Vec3 from = camera.position;
            int skip = -1;
            CarrierHit hit;
            Real weight = 1;
            while (carrier.first_region(from, d, skip, 1, &hit) && hit.cell < 4) {
                through->push_back({hit.cell, hit.face, hit.st});
                Rows rows;
                Line line;
                line.carries = Line::Carries::RADIANCE;
                line.face = hit.face;
                line.st = hit.st;
                line.direction = d;
                line.weight = {weight, weight, weight};
                const Answer a = cells[static_cast<std::size_t>(hit.cell)].rays.answer(line, rows);
                weight = a.weight.x;
                from = cells[static_cast<std::size_t>(hit.cell)].placement.to_world(a.point);
                skip = hit.cell;
            }
            return weight;
        };
        for (int p = 0; p < camera.width * camera.height; ++p) {
            const int i = p % camera.width, j = p / camera.width;
            const auto toward = [&](Vec2 at) {
                return normalize(forward + step * (i + Real(0.5) + at.x - Real(camera.width) / 2) * right -
                                 step * (j + Real(0.5) + at.y - Real(camera.height) / 2) * above);
            };
            const auto pixel = cutter.cut(i, j, {});
            Real mean = 0, all = 0;
            for (int k = 0; k < SIDE * SIDE; ++k) {
                std::vector<PixelCut::Entered> through;
                all += followed(toward({(k % SIDE + Real(0.5)) / SIDE - Real(0.5), (k / SIDE + Real(0.5)) / SIDE - Real(0.5)}), &through) / (SIDE * SIDE);
                missed += !through.empty() && !cutter.near(i, j) ? 1 : 0;
            }
            if (!pixel) {
                continue;
            }
            ++cut;
            for (const PixelCut::Way& way : pixel->ways) {
                std::vector<PixelCut::Entered> through;
                mean += followed(toward(way.at), &through) / static_cast<Real>(pixel->ways.size());
                bool same = through.size() == way.through.size();
                for (std::size_t k = 0; same && k < through.size(); ++k) {
                    const PixelCut::Entered &a = through[k], &b = way.through[k];
                    same = a.cell == b.cell && a.face == b.face && std::abs(a.st.x - b.st.x) + std::abs(a.st.y - b.st.y) <= numerics().check_two_level;
                }
                apart += same ? 0 : 1;
                most = std::max(most, way.through.size());
            }
            sum += mean;
            fine += all;
            square += (mean - all) * (mean - all);
        }
        std::printf("the eye at %g: %d pixels cut, at most %zu groups on a line\n", double(away), cut, most);
        hold("  lines that go through other groups, or enter elsewhere", apart, 0, 0);
        hold("  lines that meet a group in a pixel that is told to be free of them", missed, 0, 0);
        hold("  what the lines leave, over all such pixels, against the fine lattice", sum / fine, 1, 4 * std::sqrt(square) / fine);
    }
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
