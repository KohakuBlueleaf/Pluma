// The surfaces of the lent triangles do not depend on how a scene is cut into cells, nor on the threads (docs/implementation/read.md
// 7.2). One scene is cut into a row of cells and left whole: floors that go on from cell to cell over an edge both cells
// have, an edge that three triangles share in two cells and that is no joint, and a folded mesh inside a cell. The hits and
// the records of the lattice cells are equal to the bit, a component has the same number, also where a view meets only one
// end of a surface; and one thread makes the same map as many. A seam whose two sides differ in their last digits is open
// where the triangles were made, and closed in a copy so far away that the world does not tell them apart.
#include <omp.h>

#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

#include "bolt/backend/pencil/visibility_map.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int CELLS = 4, FOLDS = 40, THREADS = 7;
    int failed = 0;

    void hold(const char* what, bool good, long value) {
        std::printf("  %-78s %ld  %s\n", what, value, good ? "good" : "NOT GOOD");
        failed += good ? 0 : 1;
    }

    // Coordinates that no frame rounds.
    Vec3 even(Vec3 p) {
        const auto r = [](Real v) { return std::round(v * 1024) / 1024; };
        return {r(p.x), r(p.y), r(p.z)};
    }
    void quad(Scene* s, Vec3 a, Vec3 b, Vec3 c, Vec3 d) {
        for (const auto& p : {std::array<Vec3, 3>{a, b, c}, std::array<Vec3, 3>{a, c, d}}) {
            Triangle t;
            t.p = {even(p[0]), even(p[1]), even(p[2])};
            t.two_sided = true;
            s->triangles.push_back(t);
        }
    }

    // The triangles in the order of the cells, so that they have the same numbers in both.
    std::vector<UnifiedCell> row(bool cut) {
        auto s = std::make_shared<Scene>();
        s->name = "row";
        s->camera.width = s->camera.height = 1;
        s->materials.resize(1);
        s->materials[0].rho = {0.5, 0.5, 0.5};
        const auto region = [&](Real lo, Real hi) {
            s->regions.push_back({"r", {Real(0.5) * (lo + hi), 0.5, 0.5}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {Real(0.5) * (hi - lo), 0.5, 0.5}});
        };
        if (!cut) {
            region(0, CELLS);
        }
        for (int k = 0; k < CELLS; ++k) {
            const Real x = k;
            if (cut) {
                region(x, x + 1);
            }
            quad(s.get(), {x, 0.25, 0.125}, {x, 0.25, 0.875}, {x + 1, 0.25, 0.875}, {x + 1, 0.25, 0.125});
            if (k == 1) {
                const auto at = [&](int i, int j) {
                    return Vec3{x + Real(0.125) + Real(0.75) * i / FOLDS, Real(0.625) + Real(0.1875) * std::sin(Real(0.5) * i) * std::cos(Real(0.375) * j), Real(0.125) + Real(0.75) * j / FOLDS};
                };
                for (int i = 0; i < FOLDS; ++i) {
                    for (int j = 0; j < FOLDS; ++j) {
                        quad(s.get(), at(i, j), at(i, j + 1), at(i + 1, j + 1), at(i + 1, j));
                    }
                }
            }
            if (k == CELLS - 1) {
                // From the edge where the floor before ends: with that floor and this cell's own, three.
                quad(s.get(), {x, 0.25, 0.875}, {x, 0.25, 0.125}, {x + Real(0.75), 0.875, 0.125}, {x + Real(0.75), 0.875, 0.875});
            }
        }
        return unified_scene(s, 4, 2, {}, {}).cells;
    }

    struct World {
        std::vector<UnifiedCell> cells;
        std::vector<const UnifiedCell*> pointers;
        std::unique_ptr<Carrier> carrier;
        // The number of a cell's first triangle.
        std::vector<int> first;
        explicit World(bool cut) : cells(row(cut)) {
            int next = 0;
            for (const UnifiedCell& c : cells) {
                pointers.push_back(&c);
                first.push_back(next);
                next += static_cast<int>(c.abilities.triangles.size());
            }
            first.push_back(next);
            carrier = std::make_unique<Carrier>(pointers);
        }
    };

    bool same(Vec3 a, Vec3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
    bool same(const PencilCell& a, const PencilCell& b) {
        bool good = a.partial == b.partial && a.count == b.count && a.overflow == b.overflow && a.groups == b.groups && a.group_overflow == b.group_overflow;
        for (int k = 0; good && k < a.count; ++k) {
            good = same(a.plane[k].normal, b.plane[k].normal) && a.plane[k].offset == b.plane[k].offset && a.plane[k].covered == b.plane[k].covered;
        }
        for (int k = 0; good && k < a.groups; ++k) {
            const PencilCell::Group &p = a.group[k], &q = b.group[k];
            good = p.component == q.component && p.open == q.open && p.sheets == q.sheets && p.nearest == q.nearest && p.farthest == q.farthest;
        }
        return good;
    }

    // How many hits, records and components of what was hit differ.
    struct Differ {
        long hits = 0, cells = 0, components = 0, crossings = 0, met = 0;
    };
    Differ compare(const World& wa, const PencilMap& a, const World& wb, const PencilMap& b, bool crossings) {
        Differ out;
        const auto number = [](const World& w, const PencilHit& h) { return h.cell < 0 ? -1 : w.first[static_cast<std::size_t>(h.cell)] + static_cast<int>(h.key); };
        for (std::size_t v = 0; v < a.pencil.views.size(); ++v) {
            for (int j = 0; j < a.pencil.views[v].height; ++j) {
                for (int i = 0; i < a.pencil.views[v].width; ++i) {
                    const PencilHit &p = a.at(v, i, j), &q = b.at(v, i, j);
                    out.met += p.cell >= 0;
                    out.hits += p.kind != q.kind || p.distance != q.distance || p.side != q.side || !same(p.normal, q.normal) || number(wa, p) != number(wb, q);
                    out.cells += !same(a.cells[v].at(i, j), b.cells[v].at(i, j));
                    out.components += p.key_known && a.component_of(v, p.cell, p.key) != b.component_of(v, q.cell, q.key);
                    if (crossings) {
                        const auto at = static_cast<std::size_t>(j * a.pencil.views[v].width + i);
                        const auto x = a.crossings[v].of(at), y = b.crossings[v].of(at);
                        bool good = x.size() == y.size();
                        for (std::size_t k = 0; good && k < x.size(); ++k) {
                            good = x[k].cell == y[k].cell && x[k].face == y[k].face && x[k].entering == y[k].entering && x[k].distance == y[k].distance && x[k].st.x == y[k].st.x && x[k].st.y == y[k].st.y && (k == 0 || x[k - 1].distance <= x[k].distance);
                        }
                        out.crossings += !good;
                    }
                }
            }
        }
        return out;
    }
}  // namespace

int main() {
    const World cut(true), whole(false);
    hold("triangles, the same in both", cut.first.back() == whole.first.back(), cut.first.back());
    CarryCamera camera;
    camera.width = 200;
    camera.height = 120;
    const auto look = [&](Vec3 from, Vec3 to, Real degrees) {
        camera.position = from;
        camera.forward = normalize(to - from);
        camera.fov_x_degrees = degrees;
        return camera_pencil(camera);
    };
    struct View {
        const char* name;
        Pencil pencil;
    };
    for (const View& view : {View{"all of the row, from above", look({2, 4, 3}, {2, 0.25, 0.5}, 70)},
                             View{"from under the floors", look({1.5, -2, 2}, {2, 0.25, 0.5}, 80)},
                             View{"the last cell alone", look({3.5, 3, 0.6}, {3.5, 0.25, 0.5}, 12)},
                             View{"into the wedge of the last floor and the slope on it, both seen from the front", look({4.5, 0.9, 0.5}, {3, 0.25, 0.5}, 60)},
                             View{"the second cell alone", look({1.5, 3, 0.6}, {1.5, 0.25, 0.5}, 12)}}) {
        std::printf("%s\n", view.name);
        PencilCounts one, other;
        const PencilMap a = make_map(*cut.carrier, view.pencil, PencilMode::RASTER, &one), b = make_map(*whole.carrier, view.pencil, PencilMode::RASTER, &other);
        const Differ d = compare(cut, a, whole, b, false);
        hold("the case: lattice points that meet something", d.met > 0, d.met);
        hold("hits that differ from the scene left whole", d.hits == 0, d.hits);
        hold("records that differ", d.cells == 0, d.cells);
        hold("components that differ", d.components == 0, d.components);
        const int threads = omp_get_max_threads();
        omp_set_num_threads(1);
        PencilCounts single, many;
        const PencilMap c = make_map(*cut.carrier, view.pencil, PencilMode::RASTER, &single, true);
        omp_set_num_threads(THREADS);
        const PencilMap e = make_map(*cut.carrier, view.pencil, PencilMode::RASTER, &many, true);
        omp_set_num_threads(threads);
        const Differ t = compare(cut, c, cut, e, true);
        hold("hits, records, components and crossings that differ by the threads", t.hits + t.cells + t.components + t.crossings == 0, t.hits + t.cells + t.components + t.crossings);
        hold("  points tested, one thread less many", single.points_tested == many.points_tested && single.points_covered == many.points_covered && single.face_points_tested == many.face_points_tested, single.points_tested - many.points_tested);
    }
    // The first floors are one surface over two edges; the third ends where three triangles meet.
    const PencilMap all = make_map(*cut.carrier, look({2, 4, 3}, {2, 0.25, 0.5}, 70), PencilMode::RASTER, nullptr);
    const auto floor = [&](int cell) { return all.component_of(0, cell, 0); };
    hold("the floors of three cells are one component", floor(0) == 0 && floor(1) == 0 && floor(2) == 0, floor(2));
    hold("the last floor is another, where three triangles share the edge", floor(3) == cut.first[3], floor(3));
    // Two triangles whose common edge is off by a hair, about the origin; and the same cell far away.
    for (const bool far : {false, true}) {
        auto s = std::make_shared<Scene>();
        s->name = "seam";
        s->camera.width = s->camera.height = 1;
        s->materials.resize(1);
        s->regions.push_back({"r", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, 1, 1}});
        const Real hair = std::numeric_limits<Real>::epsilon() / 8;
        for (const Real side : {Real(-1), Real(1)}) {
            Triangle t;
            const Real x = side < 0 ? 0 : hair;
            t.p = side < 0 ? std::array<Vec3, 3>{Vec3{x, 0, -0.5}, Vec3{-0.5, 0, -0.5}, Vec3{x, 0, 0.5}} : std::array<Vec3, 3>{Vec3{x, 0, 0.5}, Vec3{0.5, 0, 0.5}, Vec3{x, 0, -0.5}};
            t.two_sided = true;
            s->triangles.push_back(t);
        }
        std::vector<UnifiedCell> one = unified_scene(s, 4, 2, {}, {}).cells;
        one[0].placement.origin = {far ? Real(48) : Real(0), 0, 0};
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : one) {
            pointers.push_back(&c);
        }
        const Vec3 at = one[0].placement.origin;
        const PencilMap map = make_map(Carrier(pointers), look(at + Vec3{0.1, 3, 0.2}, at, 30), PencilMode::RASTER, nullptr);
        const int a = map.component_of(0, 0, 0), b = map.component_of(0, 0, 1);
        hold(far ? "far away: the seam is closed, one component" : "where it was made: the seam is open, two components", a >= 0 && b >= 0 && (a == b) == far, b - a);
    }
    std::printf(failed ? "%d NOT GOOD\n" : "all good\n", failed);
    return failed ? 1 : 0;
}
