// Check: the event of a line that is known to meet a piece (TriangleRegion::event_at) is the event the region's answer
// to the line says, bit for bit: lines from inside every region of a scene with opaque, glossy and glass surfaces. A
// partly covered piece is there at the points where a line toward it from close by meets it, and only there. And
// nothing is there where the line meets a one-sided piece from behind, nor between two pieces that touch. Arguments:
// the scene's name (none: workshop).
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/pieces/blocked.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/region/triangle_region.hpp"
#include "bolt/scene/named_scenes.hpp"
#include "bolt/unified/unified_cell.hpp"

namespace {
    using namespace bolt;

    struct Discard : Receiver {
        void add(const Unknown&, Colour) override {}
    };
}  // namespace

int main(int argc, char** argv) {
    constexpr int LINES = 4000, POINTS = 200;
    const auto scene = std::make_shared<const Scene>(load_scene(argc > 1 ? argv[1] : "workshop", 96, 54));
    const Ownership own = own_scene(*scene);
    const MeshIndex meshes = mesh_index(scene->triangles);
    std::vector<std::vector<ConvexSet>> blocked = blocked_sets(meshes, scene->regions);
    std::vector<std::uint64_t> texture_numbers;
    for (const Texture& t : scene->textures) {
        texture_numbers.push_back(texture_number(t));
    }
    long met = 0, glass = 0, other = 0, behind = 0, behind_there = 0, touching_there = 0;
    long covered = 0, holes = 0, unlike = 0;
    for (std::size_t c = 0; c < scene->regions.size(); ++c) {
        const Region& r = scene->regions[c];
        const TriangleRegion region(scene, static_cast<int>(c), own.cells[c], 8, 4, std::move(blocked[c]),
                                    numerics().plane_group_distance, texture_numbers, nullptr,
                                    body_sections(*scene, meshes, r));
        const UnifiedCell cell = region.unified_cell();
        const EventAtFn at = region.event_at();
        for (int k = 0; k < LINES; ++k) {
            const auto number = [&](int which) { return keyed_uniform(static_cast<std::uint64_t>(k), which, 0, 0); };
            Line line;
            line.start = Line::Start::INSIDE;
            line.carries = Line::Carries::LIGHT;
            line.weight = {1.0, 1.0, 1.0};
            line.origin = {(number(0) - Real(0.5)) * r.half.x, (number(1) - Real(0.5)) * r.half.y,
                           (number(2) - Real(0.5)) * r.half.z};
            line.direction = normalize(Vec3{number(3) - Real(0.5), number(4) - Real(0.5), number(5) - Real(0.5)});
            Discard discard;
            const Answer said = cell.rays.answer(line, discard);
            if (said.kind != Answer::Kind::EVENT) {
                continue;
            }
            const int piece = static_cast<int>(said.visibility.key);
            Answer made;
            ++met;
            glass += said.front_side_only ? 0 : 1;
            const bool there = at(piece, said.point, line.direction, -1, said.distance, &made);
            other += there && made.kind == said.kind && made.handle.word == said.handle.word &&
                             made.lines == said.lines && made.distance == said.distance &&
                             made.front_side_only == said.front_side_only
                         ? 0
                         : 1;
            // (the region holds glass and partly covered surfaces as two-sided)
            const Piece& pc = own.cells[c][static_cast<std::size_t>(piece)];
            if (!pc.two_sided && said.front_side_only &&
                !scene->materials[static_cast<std::size_t>(pc.material)].opacity.partial()) {
                ++behind;
                behind_there += at(piece, said.point, -1.0 * line.direction, -1, said.distance, &made) ? 1 : 0;
            }
            touching_there += at(piece, said.point, line.direction, piece, 0.0, &made) ? 1 : 0;
        }
        for (std::size_t i = 0; i < own.cells[c].size(); ++i) {
            const Piece& pc = own.cells[c][i];
            if (!scene->materials[static_cast<std::size_t>(pc.material)].opacity.partial()) {
                continue;
            }
            for (int k = 0; k < POINTS; ++k) {
                // A point of the piece in the cell's frame, and a line onto it from a hundredth of its size away.
                Vec3 point{};
                Real sum = 0.0;
                for (std::size_t j = 0; j < pc.p.size(); ++j) {
                    const Real w = keyed_uniform(static_cast<std::uint64_t>(k), j, i, 1);
                    point = point + w * (pc.p[j] - r.centre);
                    sum += w;
                }
                point = (Real(1.0) / sum) * point;
                const Real away = Real(0.01) * length(pc.p[1] - pc.p[0]);
                Line line;
                line.start = Line::Start::INSIDE;
                line.carries = Line::Carries::LIGHT;
                line.weight = {1.0, 1.0, 1.0};
                // (the front of a piece that lies in a face looks out of the region)
                line.direction = (pc.face >= 0 ? Real(1.0) : Real(-1.0)) * pc.frame.m;
                line.origin = point - away * line.direction;
                Discard discard;
                const Answer said = cell.rays.answer(line, discard);
                if (said.distance < Real(0.99) * away) {
                    continue;  // something stands between
                }
                const bool meets = said.kind == Answer::Kind::EVENT && said.visibility.key == i;
                Answer made;
                (meets ? covered : holes) += 1;
                unlike += at(static_cast<int>(i), point, line.direction, -1, away, &made) == meets ? 0 : 1;
            }
        }
    }
    const bool good = met > 0 && glass > 0 && other == 0 && behind > 0 && behind_there == 0 && touching_there == 0 &&
                      covered > 0 && holes > 0 && unlike == 0;
    std::printf(
        "%ld events, %ld of them of glass (at least 1); made from the crossing and another (0): %ld; %ld one-sided "
        "pieces met from behind, there all the same (0): %ld; between pieces that touch (0): %ld; "
        "partly covered pieces at %ld points covered and %ld in a hole (at least 1 each), told otherwise (0): "
        "%ld\n%s\n",
        met, glass, other, behind, behind_there, touching_there, covered, holes, unlike, good ? "PASS" : "FAILED");
    return good ? 0 : 1;
}
