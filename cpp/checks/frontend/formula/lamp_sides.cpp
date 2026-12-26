// The pencils of a lamp and the lines of the same lamp are one light: a cell's pencils have the power of its source,
// for a sheet that shines on one side and for one that shines on both, and the two sides' pencils look opposite ways
// from the same places (docs/implementation/solve.md 6.6 and read.md 7.2).
#include <cmath>
#include <cstdio>
#include <memory>

#include "bolt/core/numerics.hpp"
#include "bolt/frontend/formula/formula_cell.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;
    int failed = 0;

    void hold(const char* what, bool good, Real value) {
        std::printf("  %-70s %.6g  %s\n", what, static_cast<double>(value), good ? "good" : "NOT GOOD");
        failed += good ? 0 : 1;
    }

    // A sheet of two triangles in the middle of its region.
    UnifiedCell sheet(bool two_sided) {
        auto s = std::make_shared<Scene>();
        s->name = "sheet";
        s->camera.width = s->camera.height = 1;
        s->materials.resize(1);
        s->materials[0].emitted = {5, 3, 1};
        s->regions.push_back({"sheet", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, 1, 1}});
        const Vec3 p[4] = {{-0.5, 0, -0.5}, {-0.5, 0, 0.5}, {0.5, 0, 0.5}, {0.5, 0, -0.5}};
        for (const int k : {1, 2}) {
            Triangle t;
            t.p[0] = p[0];
            t.p[1] = p[k];
            t.p[2] = p[k + 1];
            t.material = 0;
            t.mesh = 0;
            t.two_sided = two_sided;
            s->triangles.push_back(t);
        }
        return unified_scene(s, 4, 4, {}, {}).cells.front();
    }
}  // namespace

int main() {
    Real one = 0;
    for (const bool both : {false, true}) {
        std::printf(both ? "a sheet that shines on both sides\n" : "a sheet that shines on one side\n");
        const UnifiedCell cell = sheet(both);
        const auto& pencils = cell.source.pencils;
        Colour power{};
        Real up = 0, across = 0;
        for (const SourcePencil& p : pencils) {
            power = power + p.power;
            up += p.axis.y;
            across += std::abs(p.axis.y);
        }
        const Colour whole = cell.source.bounds.power;
        const Real off = std::abs(power.x - whole.x) + std::abs(power.y - whole.y) + std::abs(power.z - whole.z);
        hold("the pencils' power less the source's, over it", off <= numerics().check_two_level * whole.x, off / whole.x);
        hold("groups, one a side of a triangle", cell.source.emitter_groups.size() == (both ? 4U : 2U),
             static_cast<Real>(cell.source.emitter_groups.size()));
        hold("the axes' sum over their number", std::abs(std::abs(up) / across - (both ? 0 : 1)) <= numerics().check_two_level, up / across);
        if (both) {
            hold("the power over that of the one side", std::abs(power.x / one - 2) <= numerics().check_two_level, power.x / one);
        }
        one = power.x;
        for (const EmitterGroup& g : cell.source.emitter_groups) {
            const auto points = g.points(2);
            Real worst = 0;
            for (const SourcePencil& p : points) {
                worst = std::max(worst, length(p.axis - pencils[g.first].axis) + std::abs(p.origin.y));
            }
            hold("  four points of a piece: on it, and with its axis", points.size() == 4 && worst <= numerics().check_two_level, worst);
        }
    }
    std::printf(failed ? "%d NOT GOOD\n" : "all good\n", failed);
    return failed ? 1 : 0;
}
