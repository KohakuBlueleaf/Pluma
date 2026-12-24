// A pixel cut among closed groups (docs/read_halves.md 4c): its regions fill it; which cells the lines of the pixel go
// through, and in which order, by area against a lattice of lines; and what one group answers for an area against the mean
// of its answers to the lattice's lines there.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/pixel_cut.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/frontend/handmade/lambert_box.hpp"

namespace {
    using namespace bolt;

    constexpr int SIDE = 256;  // the lattice's lines a side of a pixel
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
        void add(const Unknown& u, Colour w) override { sum[u.index] += w.x; }
        std::map<int, Real> sum;
    };

    using Way = std::vector<int>;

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
        Real filled = 0, ways_apart = 0, straight_apart = 0, row_apart = 0;
        int cut = 0, alone = 0, borders = 0;
        std::size_t most = 0;
        for (int p = 0; p < camera.width * camera.height; ++p) {
            const auto pixel = cutter.cut(p % camera.width, p / camera.width, {});
            if (!pixel) {
                continue;
            }
            ++cut;
            most = std::max(most, pixel->regions.size());
            std::map<Way, Real> by_area, by_lines;
            Real whole = 0;
            for (const PixelCut::Region& r : pixel->regions) {
                Way way;
                for (const PixelCut::Entered& e : r.through) {
                    way.push_back(e.cell);
                }
                by_area[way] += r.area;
                whole += r.area;
            }
            filled = std::max(filled, std::abs(whole - 1));
            // The lattice, through the groups up to a depth where the pixel's own line stops.
            Real passed = 0;
            Rows rows;
            bool hidden = false;
            for (int k = 0; k < SIDE * SIDE; ++k) {
                const Vec2 at{(k % SIDE + Real(0.5)) / SIDE - Real(0.5), (k / SIDE + Real(0.5)) / SIDE - Real(0.5)};
                const Vec3 d = normalize(pixel->toward(at));
                Way way;
                Vec3 from = pixel->eye;
                int skip = -1;
                CarrierHit hit;
                Real weight = 1;
                while (carrier.first_region(from, d, skip, 1, &hit)) {
                    if (hit.cell >= 4) {
                        hidden = hidden || hit.cell == 5;
                        break;
                    }
                    way.push_back(hit.cell);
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
                by_lines[way] += Real(1) / (SIDE * SIDE);
                passed += weight / (SIDE * SIDE);
            }
            if (hidden) {
                continue;  // (what stands before a group is the pixel's own line's to say)
            }
            for (const auto& [way, area] : by_lines) {
                ways_apart = std::max(ways_apart, std::abs(area - by_area[way]));
            }
            for (const auto& [way, area] : by_area) {
                ways_apart = std::max(ways_apart, std::abs(area - by_lines[way]));
            }
            std::set<Way> met;
            for (const PixelCut::Region& r : pixel->regions) {
                met.insert(r.through.empty() ? Way{} : Way{r.through.front().cell, static_cast<int>(r.through.size())});
            }
            met.erase(Way{});
            if (met.size() != 1 || met.begin()->back() != 1) {
                continue;
            }
            // (A part of an area has the direction square of its middle line: a pixel that holds the border of two is left
            // out, and counted.)
            bool one_square = true;
            for (const PixelCut::Region& r : pixel->regions) {
                std::set<int> squares;
                for (std::size_t k = 0; !r.through.empty() && k < r.polygon.size(); ++k) {
                    const FaceGeometry& face = cells[static_cast<std::size_t>(r.through.front().cell)]
                                                   .geometry.faces[static_cast<std::size_t>(r.through.front().face)];
                    squares.insert(face_square_of(face.frame(), normalize(pixel->toward(r.polygon[k])), 8));
                }
                one_square = one_square && squares.size() <= 1;
            }
            borders += one_square ? 0 : 1;
            if (!one_square) {
                continue;
            }
            // One group alone: its answers.
            ++alone;
            Real left = 0;
            Rows mine;
            for (const PixelCut::Region& r : pixel->regions) {
                AreaLines lines;
                lines.weight = {r.area, r.area, r.area};
                if (!r.through.empty()) {
                    const UnifiedCell& c = cells[static_cast<std::size_t>(r.through.front().cell)];
                    const FaceGeometry& face = c.geometry.faces[static_cast<std::size_t>(r.through.front().face)];
                    lines.face = r.through.front().face;
                    lines.eye = c.placement.to_local(pixel->eye);
                    lines.forward = pixel->forward;
                    std::vector<Vec2> polygon;
                    for (const Vec2 at : r.polygon) {
                        const Vec3 d = pixel->toward(at);
                        polygon.push_back(face.coords(lines.eye + (dot(face.origin - lines.eye, face.normal()) / dot(d, face.normal())) * d));
                    }
                    lines.polygon = polygon;
                    left += c.rays.area(lines, mine).x;
                } else {
                    left += r.area;
                }
            }
            straight_apart = std::max(straight_apart, std::abs(left - passed));
            Real a = 0, b = 0;
            for (const auto& [k, w] : mine.sum) {
                a += w;
            }
            for (const auto& [k, w] : rows.sum) {
                b += w / (SIDE * SIDE);
            }
            row_apart = std::max(row_apart, std::abs(a - b) / b);
        }
        std::printf("from the distance %.0f: %d pixels cut, %d of them by one group alone within one direction square (%d hold a border), at most %zu "
                    "regions\n", double(away), cut, alone, borders, most);
        hold("  the areas of a pixel's regions, less the pixel", filled, 0, numerics().check_two_level);
        // The lattice misplaces an edge by less than a row of its lines, and a pixel holds a few edges.
        const Real lattice = Real(8) / SIDE;
        hold("  the area by the cells gone through and their order, the largest gap", ways_apart, 0, lattice);
        if (alone > 0) {
            hold("  what goes straight through one group, the largest gap", straight_apart, 0, lattice);
            hold("  the row of what it scatters, the largest gap over the row", row_apart, 0, 2 * lattice);
        }
    }
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
