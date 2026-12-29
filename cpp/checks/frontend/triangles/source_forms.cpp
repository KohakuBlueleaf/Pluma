// Check: a source's light is the same amount in every form its cell gives (docs/implementation/unified_cell.md 5.1): the power it
// states (SourceBounds::power), the light of its own lines (Source::emit) and, where the cell gives one, its form on
// the entries (Callbacks::express_source), each against the closed form: pi x radiance x area x sides x coverage, 4 pi
// j V for a volume. And what leaves the cell by the form on entries, after what the cell takes of it, against what
// leaves it by the lines, by face of the region: the difference falls to a half at least where the tables are made
// finer. One lamp a scene: seen from one side and from both, inside a region, in a face, in a face shared by two
// regions, reflecting, beside a plate that takes what one side sends, under glass, under a mirror, partly covered; and a plain lamp
// beside a partly covered one in one cell; and a medium that emits, 4 pi x extinction x emission x volume, alone and
// beside a lamp. Arguments: none.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/emitter/emitter_cell.hpp"
#include "bolt/frontend/handmade/lamp.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"

namespace {
    using namespace bolt;

    constexpr int LINES = 1 << 18;
    // The deviations of the lines' tally that are allowed.
    constexpr Real SPREAD = 5;
    // The lines a side, in position and in direction, of a cell's tables, coarse and fine.
    constexpr int COARSE = 1, FINE = 4;
    const Colour RADIANCE{3, 2, 1};

    int failures = 0;

    Real worst_of(Colour got, Colour want) {
        Real worst = 0;
        for (int h = 0; h < 3; ++h) {
            worst = std::max(worst, std::abs(got[h] - want[h]) / std::max(std::abs(want[h]), Real(1e-12)));
        }
        return worst;
    }

    Real largest(Colour c) {
        return std::max({c.x, c.y, c.z});
    }

    Colour sum_of(const std::vector<Colour>& values) {
        return std::accumulate(values.begin(), values.end(), Colour{});
    }

    void hold(const std::string& what, Real error, Real allowed) {
        const bool good = error <= allowed;
        failures += good ? 0 : 1;
        std::printf("    %-64s %.2e (allowed %.2e)%s\n", what.c_str(), double(error), double(allowed),
                    good ? "" : "  FAILED");
    }

    class Discard : public Receiver {
    public:
        void add(const Unknown&, Colour) override {}
    };

    // The light of the cell's own lines: all of it, and by face what leaves the cell without a broad event, with the
    // sum of the squares of its parts.
    struct Tally {
        Colour emitted{};
        // The squares of what the lines' weights differ by from the first line's: 0 where all are one.
        Colour uneven{};
        std::vector<Colour> by_face, squares;
    };

    Tally by_lines(const UnifiedCell& cell, std::uint64_t stream) {
        Tally t;
        t.by_face.resize(cell.geometry.faces.size());
        t.squares.resize(cell.geometry.faces.size());
        Discard row;
        Colour one{};
        for (int k = 0; k < LINES; ++k) {
            const auto u = [&](std::uint64_t what) {
                return keyed_uniform(stream, 0, static_cast<std::uint64_t>(k), what);
            };
            const Line first = cell.source.emit(k, LINES, {u(1), u(2)}, {u(3), u(4)});
            one = k == 0 ? first.weight : one;
            t.emitted = t.emitted + (first.weight - one);
            t.uneven = t.uneven + (first.weight - one) * (first.weight - one);
            const auto leaves = [&](int face, Colour w) {
                const auto f = static_cast<std::size_t>(face);
                t.by_face[f] = t.by_face[f] + w;
                t.squares[f] = t.squares[f] + w * w;
            };
            if (first.face >= 0 &&
                dot(first.direction, cell.geometry.faces[static_cast<std::size_t>(first.face)].normal()) > 0) {
                leaves(first.face, first.weight);
                continue;
            }
            // Through mirrors and glass, every ray line of an event followed; a broad event ends the line.
            std::vector<Line> stack{first};
            while (!stack.empty()) {
                const Line line = stack.back();
                stack.pop_back();
                const Answer a = cell.rays.answer(line, row);
                if (a.kind == Answer::Kind::PASS) {
                    leaves(a.face, a.weight);
                }
                for (int i = 0; a.kind == Answer::Kind::EVENT && cell.rays.line && i < a.lines; ++i) {
                    const LineDraw d = cell.rays.line(a.handle, i, {u(5), u(6)});
                    Line next;
                    next.start = Line::Start::LEAVE;
                    next.carries = line.carries;
                    next.handle = a.handle;
                    next.origin = d.origin;
                    next.direction = d.direction;
                    next.weight = line.weight * d.weight;
                    next.key = mix64(line.key + static_cast<std::uint64_t>(i) + 1);
                    if (largest(next.weight) > numerics().walk_cut_weight * largest(first.weight)) {
                        stack.push_back(next);
                    }
                }
            }
        }
        // Summed as what differs from the first weight, so that equal weights leave no rounding.
        t.emitted = t.emitted + static_cast<Real>(LINES) * one;
        return t;
    }

    // The form on entries: all of it, and by face what it sends out of the cell after any scattering inside.
    struct OnEntries {
        bool given = false;
        // The cell's table has a first ray (a line of an in-entry's first event that goes on as a line).
        bool first_rays = false;
        Colour emitted{};
        std::vector<Colour> by_face;
    };

    OnEntries on_entries(const UnifiedCell& cell, const CellEntries& e) {
        OnEntries o;
        o.by_face.resize(cell.geometry.faces.size());
        if (!cell.callbacks.express_source) {
            return o;
        }
        const FieldPart part = cell.callbacks.express ? cell.callbacks.express(e) : FieldPart{};
        if (part.first_rays) {
            for (const Colour& r : *part.first_rays) {
                o.first_rays = o.first_rays || r.x > 0 || r.y > 0 || r.z > 0;
            }
        }
        std::vector<Colour> out(static_cast<std::size_t>(e.out_count()));
        for (const SourceVector& v : cell.callbacks.express_source(e)) {
            o.given = true;
            o.emitted = o.emitted + sum_of(v.values);
            if (v.set.kind == SetKind::OUT) {
                for (std::size_t k = 0; k < out.size(); ++k) {
                    out[k] = out[k] + v.values[k];
                }
                continue;
            }
            // Until what still goes round inside the cell is lost in rounding.
            std::vector<Colour> wave = v.values;
            const Real all = largest(sum_of(wave));
            while (largest(sum_of(wave)) > numerics().check_legal_round * all) {
                std::vector<Colour> next(wave.size());
                for (const Block& b : part.blocks) {
                    if (b.from == v.set && b.to.kind == SetKind::OUT) {
                        apply_block(b, wave, out);
                    } else if (b.from == v.set && b.to == v.set) {
                        apply_block(b, wave, next);
                    }
                }
                wave = std::move(next);
            }
        }
        for (std::size_t j = 0; j < out.size(); ++j) {
            const auto piece = static_cast<std::size_t>(e.out_ref[j].piece);
            Colour& f = o.by_face[static_cast<std::size_t>(e.pieces[piece].face)];
            f = f + out[j];
        }
        return o;
    }

    // What of the light that leaves is compared: by face, all faces together, or nothing (a broad surface scatters
    // it, and the lines end there). A lamp whose cell holds a branch (a mirror, glass) gives no form on entries: the
    // matrix B holds a branch as a bin average over the squares of directions, which sent the light of a lamp under
    // glass to the wrong faces; its lines carry all of it.
    enum class Leaves { BY_FACE, TOGETHER, NOT };

    // The cells with tables of `lattice` lines a side.
    using Make = std::function<std::vector<UnifiedCell>(int lattice)>;

    // The sums over the cells, and the largest difference of what leaves with the spread of the lines' tally there.
    struct Sums {
        Colour stated{}, lines{}, entries{};
        bool given = false;
        // A form on entries in a cell whose table has a first ray: the two never stand in one cell.
        bool rays_beside_form = false;
        Real apart = 0, spread = 0, uneven = 0;
    };

    Sums sums_of(const std::vector<UnifiedCell>& cells, Leaves leaves) {
        Sums s;
        const AssembledScene scene = assemble(cells, 8, 8, 1);
        for (std::size_t c = 0; c < cells.size(); ++c) {
            const UnifiedCell& cell = cells[c];
            if (!cell.geometry.has_region() || !cell.source.present()) {
                continue;
            }
            const Tally t = by_lines(cell, 11 + c);
            const OnEntries o = on_entries(cell, scene.cell_entries[c]);
            s.stated = s.stated + cell.source.bounds.power;
            s.lines = s.lines + t.emitted;
            s.uneven = std::max(s.uneven, std::sqrt(largest(t.uneven)));
            s.entries = s.entries + o.emitted;
            s.given = s.given || o.given;
            s.rays_beside_form = s.rays_beside_form || (o.given && o.first_rays);
            std::vector<Colour> apart, squares;
            for (std::size_t f = 0; f < t.by_face.size(); ++f) {
                if (f == 0 || leaves == Leaves::BY_FACE) {
                    apart.push_back({});
                    squares.push_back({});
                }
                apart.back() = apart.back() + o.by_face[f] - t.by_face[f];
                squares.back() = squares.back() + t.squares[f];
            }
            for (std::size_t f = 0; o.given && f < apart.size(); ++f) {
                for (int h = 0; h < 3; ++h) {
                    s.apart = std::max(s.apart, std::abs(apart[f][h]));
                    s.spread = std::max(s.spread, std::sqrt(squares[f][h]));
                }
            }
        }
        return s;
    }

    // `want`: the light by the closed form. `exact`: the form on entries is no quadrature.
    void compare(const std::string& name, const Make& make, Colour want, Leaves leaves, bool exact = true) {
        std::printf("  %s\n", name.c_str());
        const Sums fine = sums_of(make(FINE), leaves);
        const Real round = numerics().check_legal_round;
        hold("the power stated against the closed form", worst_of(fine.stated, want), round);
        hold("the lines' light against the closed form", worst_of(fine.lines, want),
             round + SPREAD * fine.uneven / std::min({want.x, want.y, want.z}));
        if (!fine.given) {
            std::printf("    (no form on entries: its lines carry it)\n");
            return;
        }
        hold("a first ray beside a form on entries (0: none)", fine.rays_beside_form ? 1 : 0, 0);
        const Sums coarse = sums_of(make(COARSE), leaves);
        hold("the form on entries against the closed form", worst_of(fine.entries, want),
             exact ? round : worst_of(coarse.entries, want) / 2);
        if (leaves != Leaves::NOT) {
            hold("what leaves, on entries against lines", fine.apart, coarse.apart / 2 + SPREAD * fine.spread);
        }
    }

    struct Lamp {
        bool two_sided = false;
        Material material{{0, 0, 0}, RADIANCE};
        // The height of the lamp's square, half a unit wide, in regions of the unit cube.
        Real height = Real(0.5);
        bool up = true;
        int regions = 1;
        enum class Beside { NOTHING, PLATE, GLASS, MIRROR, ROUGH, BLENDED } beside = Beside::NOTHING;
        // The roughness of the metal of Beside::ROUGH.
        Real roughness = Real(0.3);
    };

    void add_square(Scene* s, Real lo, Real hi, Real y, bool up, int material, bool two_sided, int mesh = -1) {
        const Vec3 a{lo, y, lo}, b{lo, y, hi}, c{hi, y, hi}, d{hi, y, lo};
        const auto add = [&](Vec3 p, Vec3 q, Vec3 r) {
            Triangle t;
            t.p = up ? std::array<Vec3, 3>{p, q, r} : std::array<Vec3, 3>{p, r, q};
            t.material = material;
            t.two_sided = two_sided;
            t.mesh = mesh;
            s->triangles.push_back(t);
        };
        add(a, b, c);
        add(a, c, d);
    }

    std::vector<UnifiedCell> cells_of(const Lamp& lamp, bool formula, int lattice) {
        auto s = std::make_shared<Scene>();
        s->name = "one lamp";
        s->materials.push_back(lamp.material);
        s->camera.width = s->camera.height = 1;
        for (int r = 0; r < lamp.regions; ++r) {
            s->regions.push_back({"region " + std::to_string(r),
                                  {Real(0.5), Real(0.5) + static_cast<Real>(r), Real(0.5)},
                                  {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                                  {Real(0.5), Real(0.5), Real(0.5)}});
        }
        add_square(s.get(), Real(0.25), Real(0.75), lamp.height, lamp.up, 0, lamp.two_sided);
        if (lamp.beside == Lamp::Beside::PLATE) {
            s->materials.push_back({});
            add_square(s.get(), Real(0.125), Real(0.875), lamp.height - Real(0.125), true, 1, true);
        } else if (lamp.beside == Lamp::Beside::BLENDED) {
            // A second lamp of the same size, half covered.
            Material blended{{0, 0, 0}, RADIANCE};
            blended.opacity.mode = AlphaMode::BLEND;
            blended.opacity.factor = Real(0.5);
            s->materials.push_back(blended);
            add_square(s.get(), Real(0.25), Real(0.75), Real(0.75), true, 1, true);
        } else if (lamp.beside == Lamp::Beside::MIRROR || lamp.beside == Lamp::Beside::ROUGH) {
            // A mirror, or a metal whose lobe is wide along its normal and narrow at a slant, over the lamp, turned to send its light to the side, its front
            // looking down and to +x.
            Material mirror;
            mirror.rho = {Real(0.9), Real(0.9), Real(0.9)};
            if (lamp.beside == Lamp::Beside::ROUGH) {
                mirror.gltf = true;
                mirror.metallic = 1;
                mirror.roughness = lamp.roughness;
            } else {
                mirror.mirror = true;
            }
            s->materials.push_back(mirror);
            const Vec3 a{Real(0.25), Real(0.7), Real(0.25)}, b{Real(0.75), Real(0.9), Real(0.25)},
                c{Real(0.75), Real(0.9), Real(0.75)}, d{Real(0.25), Real(0.7), Real(0.75)};
            for (const auto& corners : {std::array<Vec3, 3>{a, b, c}, std::array<Vec3, 3>{a, c, d}}) {
                Triangle one;
                one.p = corners;
                one.material = 1;
                s->triangles.push_back(one);
            }
        } else if (lamp.beside == Lamp::Beside::GLASS) {
            Material glass;
            glass.rho = {Real(0.9), Real(0.9), Real(0.9)};
            glass.gltf = true;
            glass.roughness = 0;
            glass.transmission = 1;
            s->materials.push_back(glass);
            // A closed plate over the lamp.
            const Vec3 lo{Real(0.125), Real(0.75), Real(0.125)}, hi{Real(0.875), Real(0.8125), Real(0.875)};
            const auto quad = [&](Vec3 p, Vec3 q, Vec3 r, Vec3 t) {
                for (const auto& corners : {std::array<Vec3, 3>{p, q, r}, std::array<Vec3, 3>{p, r, t}}) {
                    Triangle one;
                    one.p = corners;
                    one.material = 1;
                    one.mesh = 0;
                    s->triangles.push_back(one);
                }
            };
            quad({lo.x, hi.y, lo.z}, {lo.x, hi.y, hi.z}, {hi.x, hi.y, hi.z}, {hi.x, hi.y, lo.z});
            quad({lo.x, lo.y, lo.z}, {hi.x, lo.y, lo.z}, {hi.x, lo.y, hi.z}, {lo.x, lo.y, hi.z});
            quad({lo.x, lo.y, lo.z}, {lo.x, lo.y, hi.z}, {lo.x, hi.y, hi.z}, {lo.x, hi.y, lo.z});
            quad({hi.x, lo.y, lo.z}, {hi.x, hi.y, lo.z}, {hi.x, hi.y, hi.z}, {hi.x, lo.y, hi.z});
            quad({lo.x, lo.y, lo.z}, {lo.x, hi.y, lo.z}, {hi.x, hi.y, lo.z}, {hi.x, lo.y, lo.z});
            quad({lo.x, lo.y, hi.z}, {hi.x, lo.y, hi.z}, {hi.x, hi.y, hi.z}, {lo.x, hi.y, hi.z});
        }
        KindChoice kind;
        kind.formula = formula;
        kind.lattice.l_p = kind.lattice.l_d = lattice;
        // The coarse tables are to be coarse: no element gets more lines.
        kind.lattice.loss_rounds = 0;
        return unified_scene(s, 4, 4, {}, kind).cells;
    }

    void triangles() {
        const Real area = Real(0.25);
        const Material black{{0, 0, 0}, RADIANCE}, half{{Real(0.5), Real(0.5), Real(0.5)}, RADIANCE};
        Material blended = black;
        blended.opacity.mode = AlphaMode::BLEND;
        blended.opacity.factor = Real(0.5);
        // `sides`: the sides that shine, each by its coverage.
        struct Case {
            std::string name;
            Lamp lamp;
            Real sides;
            Leaves leaves;
        };
        using Beside = Lamp::Beside;
        const Real inside = Real(0.5), face = 1;
        const std::vector<Case> cases{
            {"one side, inside", {false, black, inside}, 1, Leaves::BY_FACE},
            {"both sides, inside", {true, black, inside}, 2, Leaves::BY_FACE},
            {"both sides, a black plate under it", {true, black, inside, true, 1, Beside::PLATE}, 2, Leaves::BY_FACE},
            {"both sides, under glass", {true, black, inside, true, 1, Beside::GLASS}, 2, Leaves::BY_FACE},
            {"one side, under glass", {false, black, inside, true, 1, Beside::GLASS}, 1, Leaves::BY_FACE},
            {"one side, under a mirror turned aside", {false, black, inside, true, 1, Beside::MIRROR}, 1, Leaves::BY_FACE},
            {"one side, under a metal of roughness .6 turned aside",
             {false, black, inside, true, 1, Beside::ROUGH, Real(0.6)},
             1,
             Leaves::BY_FACE},
            {"one side, under a metal of roughness .3 turned aside",
             {false, black, inside, true, 1, Beside::ROUGH},
             1,
             Leaves::BY_FACE},
            {"both sides, inside, albedo one half", {true, half, inside}, 2, Leaves::NOT},
            {"one side, in a face, looking out", {false, black, face}, 1, Leaves::BY_FACE},
            {"one side, in a face two regions share", {false, black, face, true, 2}, 1, Leaves::BY_FACE},
            {"both sides, in a face two regions share", {true, black, face, true, 2}, 2, Leaves::BY_FACE},
            {"both sides, half covered, inside", {true, blended, inside}, 1, Leaves::NOT},
            {"both sides, half covered, in a face two regions share", {true, blended, face, true, 2}, 1, Leaves::NOT},
            {"both sides, beside another half covered",
             {true, black, inside, true, 1, Beside::BLENDED},
             3,
             Leaves::NOT},
        };
        for (const bool formula : {true, false}) {
            std::printf("cells of triangles, the %s kind\n", formula ? "formula" : "line-built");
            for (const Case& c : cases) {
                compare(
                    c.name, [&](int lattice) { return cells_of(c.lamp, formula, lattice); },
                    (PI * area * c.sides) * RADIANCE, c.leaves);
            }
        }
    }

    // A region whose medium emits, by itself and beside a lamp: its light has the lines alone (Source::volume).
    void media() {
        std::printf("a region whose medium emits\n");
        constexpr Real EXTINCTION = 2, SIDE = 0.5;
        for (const bool beside : {false, true}) {
            const auto cells = [&](int) {
                auto s = std::make_shared<Scene>();
                s->name = "medium";
                s->camera.width = s->camera.height = 1;
                s->regions.push_back({"cube",
                                      {0, 0, 0},
                                      {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                                      {Real(0.5), Real(0.5), Real(0.5)}});
                s->media.push_back({0, EXTINCTION, {}, 0, RADIANCE});
                if (beside) {
                    s->materials.push_back({{0, 0, 0}, RADIANCE});
                    const Vec3 a{-SIDE / 2, 0, -SIDE / 2}, u{SIDE, 0, 0}, v{0, 0, SIDE};
                    for (const auto& corners :
                         {std::array<Vec3, 3>{a, a + u, a + u + v}, std::array<Vec3, 3>{a, a + u + v, a + v}}) {
                        Triangle t;
                        t.p = corners;
                        t.material = 0;
                        s->triangles.push_back(t);
                    }
                }
                return unified_scene(s, 4, 4, {}, {}).cells;
            };
            compare(beside ? "beside a lamp" : "alone", cells,
                    (4 * PI * EXTINCTION + (beside ? PI * SIDE * SIDE : Real(0))) * RADIANCE, Leaves::NOT);
        }
    }

    void sources_only() {
        std::printf("cells that are only a source\n");
        const Vec3 half{Real(0.5), Real(0.5), Real(0.5)};
        const Region cube{"cube", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, half};
        compare(
            "an emitter by a face",
            [&](int) { return std::vector{EmitterCell::face(cube, 4, 4, 3, {}, RADIANCE).unified()}; }, PI * RADIANCE,
            Leaves::BY_FACE);
        const Vec2 lo{Real(0.25), Real(0.25)}, hi{Real(0.75), Real(0.75)};
        compare(
            "a lamp made by hand", [&](int) { return std::vector{lamp(half, 4, 4, 3, lo, hi, RADIANCE).cell}; },
            (PI * Real(0.25)) * RADIANCE, Leaves::BY_FACE);
        compare(
            "an emitter by its volume",
            [&](int lattice) { return std::vector{EmitterCell::volume(cube, 4, 4, RADIANCE, 2 * lattice).unified()}; },
            (4 * PI) * RADIANCE, Leaves::BY_FACE, false);
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    triangles();
    media();
    sources_only();
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
