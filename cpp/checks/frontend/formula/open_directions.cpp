// The joining of arriving light across the patches of a sheet of squares, some of whose states are open
// (docs/implementation/readers.md 7.1, "What the solve hands to Flight"): away from an open patch the value is that of a sheet
// without one, to the bit; what stands in an open state moves nothing; the value has no step at a border of patches,
// open ones beside it or not; a state open in one direction takes nothing from the others; and in the middle of a wide
// open field the query says no.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <optional>
#include <vector>

#include "bolt/unified/abilities.hpp"
#include "../../../src/frontend/formula/directional_projection.hpp"
#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr int SIDE = 81;        // the points a side
    constexpr Real STEP = 1e-6;     // the distance across a border, of the sheet's width
    constexpr Real WRONG = 1000;    // what stands in an open state
    int failures = 0;

    void hold(const char* what, bool good, Real value) {
        std::printf("  %-78s %.3e  %s\n", what, static_cast<double>(value), good ? "good" : "NOT GOOD");
        failures += good ? 0 : 1;
    }

    // A rough metal sheet, 2 x 2, in a flat region.
    std::shared_ptr<Scene> sheet() {
        auto s = std::make_shared<Scene>();
        s->name = "sheet";
        s->camera.width = s->camera.height = 1;
        Material m;
        m.gltf = true;
        m.rho = {0.8, 0.8, 0.8};
        m.metallic = 1;
        m.roughness = 0.6;
        s->materials.push_back(m);
        s->regions.push_back({"sheet", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, {1, 0.1, 1}});
        const Vec3 a{-1, 0, -1}, b{-1, 0, 1}, c{1, 0, 1}, d{1, 0, -1};
        for (const auto& t : {std::array<Vec3, 3>{a, b, c}, {a, c, d}}) {
            Triangle triangle;
            triangle.p = t;
            s->triangles.push_back(triangle);
        }
        return s;
    }

    std::optional<ProjectedRead> read(const DirectionalProjection& of, int chart, Vec3 x, Vec3 away,
                                      const std::vector<WideTerm>& law) {
        ProjectedRead r;
        return of.query(chart, x, away, law, r) ? std::optional(r) : std::nullopt;
    }
    bool same(const ProjectedRead& a, const ProjectedRead& b) {
        return a.arriving.x == b.arriving.x && a.leaving.x == b.leaving.x;
    }
}  // namespace

int main() {
    const auto scene = sheet();
    UnifiedScene u = unified_scene(scene, 8, 4, {}, KindChoice{});
    const AssembledScene assembled = assemble(u.cells, 8, 8, 1);
    std::vector<Piece> pieces = own_scene(*scene).cells[0];
    for (Piece& p : pieces) {
        for (Vec3& v : p.p) {
            v = v - u.cells[0].placement.origin;
        }
    }
    detail::PatchSet set(*scene, pieces, u.cells[0].placement.origin, u.cells[0].geometry,
                               assembled.cell_entries[0], nullptr, false);
    set.form_charts();
    // The side that looks up, and its patches.
    std::vector<int> up;
    for (int p = 0; p < set.count(); ++p) {
        const detail::Patch& patch = set.patch(p);
        if (!patch.box && !patch.uniform && patch.chart >= 0 && patch.frame.m.y > 0) {
            up.push_back(p);
        }
    }
    std::printf("%d patches, %zu of squares on the upper side\n", set.count(), up.size());
    if (up.size() < 16) {
        std::printf("the sheet does not hold the case: NOT GOOD\n");
        return 1;
    }
    const int chart = set.patch(up.front()).chart, squares = set.square_count();
    // Light that differs from patch to patch and from square to square.
    std::vector<Colour> in(static_cast<std::size_t>(set.arriving_count())), out(static_cast<std::size_t>(set.leaving_count()));
    for (const int p : up) {
        const Vec3 c = set.patch(p).centroid;
        for (int k = 0; k < squares; ++k) {
            const Real v = 2 + std::sin(3 * c.x + k) + std::cos(4 * c.z);
            in[static_cast<std::size_t>(set.arriving_first(p) + k)] = {v, v, v};
            out[static_cast<std::size_t>(set.leaving_first(p) + k)] = {1 + v, v, v};
        }
    }
    const Frame frame = set.patch(up.front()).frame;
    std::vector<WideTerm> law;
    for (int k = 0; k < squares; ++k) {
        const int side = static_cast<int>(std::lround(std::sqrt(static_cast<Real>(squares))));
        WideTerm t;
        t.direction = square_direction(frame, {(k % side + Real(0.5)) / side, (k / side + Real(0.5)) / side});
        t.weight = {0.1, 0.1, 0.1};
        law.push_back(t);
    }
    const Vec3 away = normalize(frame.m + Real(0.3) * frame.t1);
    const auto nearest = [&](Vec3 x) {
        return *std::min_element(up.begin(), up.end(), [&](int a, int b) {
            return length(set.patch(a).centroid - x) < length(set.patch(b).centroid - x);
        });
    };
    Real pitch = 0;
    for (const auto& c : surface_cubature(set, {}, {}, {}, {}, true)) {
        pitch = c.id == chart ? c.pitch : pitch;
    }
    const auto open_where = [&](auto which, int square) {
        std::vector<char> open(in.size());
        for (const int p : up) {
            for (int k = 0; which(p) && k < squares; ++k) {
                open[static_cast<std::size_t>(set.arriving_first(p) + k)] = square < 0 || k == square;
            }
        }
        return open;
    };
    const auto wrong = [&](const std::vector<char>& open) {
        std::vector<Colour> other = in;
        for (std::size_t j = 0; j < open.size(); ++j) {
            other[j] = open[j] ? Colour{WRONG, WRONG, WRONG} : other[j];
        }
        return other;
    };
    const auto points = [&](auto f) {
        const Real y = set.patch(up.front()).centroid.y;
        for (int i = 0; i < SIDE * SIDE; ++i) {
            f(Vec3{2 * (i % SIDE + Real(0.5)) / SIDE - 1, y, 2 * (i / SIDE + Real(0.5)) / SIDE - 1});
        }
    };

    const DirectionalProjection whole = detail::project_directions(set, in, out, {});
    const int one = nearest({0.1, 0, 0.1});
    const Vec3 middle = set.patch(one).centroid;
    std::printf("one patch open, the nodes' pitch %.3f\n", static_cast<double>(pitch));
    const auto open = open_where([&](int p) { return p == one; }, -1);
    const DirectionalProjection part = detail::project_directions(set, in, out, open),
                                moved = detail::project_directions(set, wrong(open), out, open);
    long far = 0, differ = 0, by_value = 0, refused = 0;
    Real largest_step = 0, patch_step = 0, slope = 0;
    points([&](Vec3 x) {
        const auto a = read(whole, chart, x, away, law), b = read(part, chart, x, away, law), c = read(moved, chart, x, away, law);
        refused += !b;
        by_value += b.has_value() != c.has_value() || (b && c && !same(*b, *c));
        // Farther than two nodes and the patch's own half width, nothing of it can reach.
        const Real reach = 2 * pitch + std::sqrt(set.patch(one).area);
        if (std::max(std::abs(x.x - middle.x), std::abs(x.z - middle.z)) > reach) {
            ++far;
            differ += !a || !b || !same(*a, *b);
        }
        // A hair to the right: a step would show, a slope does not.
        const auto d = read(part, chart, x + Vec3{2 * STEP, 0, 0}, away, law), e = read(part, chart, x + Vec3{Real(2) / SIDE, 0, 0}, away, law);
        if (b && d) {
            largest_step = std::max(largest_step, std::abs(b->arriving.x - d->arriving.x));
        }
        if (b && e) {
            slope = std::max(slope, std::abs(b->arriving.x - e->arriving.x));
        }
        const int here = nearest(x), next = nearest(x + Vec3{Real(2) / SIDE, 0, 0});
        if (here != next) {
            patch_step = std::max(patch_step, std::abs(in[static_cast<std::size_t>(set.arriving_first(here))].x -
                                                       in[static_cast<std::size_t>(set.arriving_first(next))].x));
        }
    });
    hold("points far from the open patch", far > 0, static_cast<Real>(far));
    hold("  of them, those that differ from a sheet with nothing open", differ == 0, static_cast<Real>(differ));
    hold("points that move with what stands in the open patch", by_value == 0, static_cast<Real>(by_value));
    hold("the case: neighbouring patches differ by up to", patch_step > 0.1, patch_step);
    hold("the largest change over a hair, over that between two points", largest_step < 0.01 * slope, largest_step / slope);
    std::printf("  (%ld of %d points are read by their own patch)\n", refused, SIDE * SIDE);

    std::printf("the same patch open in one direction only\n");
    const int square = squares / 2;
    const auto slit = open_where([&](int p) { return p == one; }, square);
    const DirectionalProjection narrow = detail::project_directions(set, wrong(slit), out, slit);
    std::vector<WideTerm> others = law;
    others.erase(others.begin() + square);
    long changed = 0;
    points([&](Vec3 x) {
        const auto a = read(whole, chart, x, away, others), b = read(narrow, chart, x, away, others);
        changed += !a || !b || !same(*a, *b);
    });
    hold("points whose other directions change", changed == 0, static_cast<Real>(changed));

    std::printf("a field of open patches\n");
    const auto field = open_where([&](int p) { return length(set.patch(p).centroid - middle) < 3 * pitch; }, -1);
    const DirectionalProjection holed = detail::project_directions(set, wrong(field), out, field);
    hold("the query in its middle says no", !read(holed, chart, middle, away, law), 0);
    long answered = 0, bad = 0;
    Real most = 0;
    points([&](Vec3 x) { most = std::max(most, read(whole, chart, x, away, law)->arriving.x); });
    points([&](Vec3 x) {
        if (const auto b = read(holed, chart, x, away, law)) {
            ++answered;
            bad += b->arriving.x > most * (1 + numerics().check_two_level);
        }
    });
    hold("points answered beside it", answered > 0, static_cast<Real>(answered));
    hold("  of them, those above all of the sheet with nothing open", bad == 0, static_cast<Real>(bad));
    std::printf(failures == 0 ? "all good\n" : "%d NOT GOOD\n", failures);
    return failures == 0 ? 0 : 1;
}
