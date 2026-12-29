// Check: the light of a sun that comes by a mirror, through a pane or by a bent mirror, which no line of a read finds
// (docs/read_halves.md 3a), by the Ray read behind a full solve. A plate, of metal with a narrow lobe seen at its mirror
// direction, or matt; the closed form is the law's value toward the light times the irradiance across the beam: 3 k by
// a flat mirror of reflectance k, 3 a (1 - F) / (1 + F) through a pane whose two crossings pass a, and by a mirror
// bent to radius R at the distance L behind the plate's point 3 k R cos / (R cos + 2 L). And a scene without such light
// makes no record. Where the sun comes by the mirror and by itself too, both are there, once each. A black ground of
// 100 round the pane changes nothing: the lattices of the sun go by what turns its light. A mirror much smaller than
// one cell of such a lattice sends its light in the mean. And a
// sheet's light is that of its own cell alone. Arguments: none.
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

#include "bolt/backend/carry/unfound/unfound_light.hpp"
#include "bolt/backend/frame/frame.hpp"
#include "bolt/backend/lamp/turning_sheets.hpp"
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/scenes.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;

    constexpr Real SUN = 3.0, K = 0.9, TINT = 0.99, INDEX = 1.5, ALBEDO = 0.1, ROUGH = 0.2, DEGREES = 24.0;
    constexpr Real RADIUS = 4.0, LITTLE = 0.2;
    constexpr int PIXELS = 16, EVENTS = 24, STEPS = 96, STREAM = 11, STRIPS = 16, GRID = 8, SIDE = 48, DRAWS = 8192;
    const Real S = std::sqrt(Real(0.5));
    // Of the picture's mean. The bent mirror is STRIPS flat pieces with their normals interpolated.
    constexpr Real ALLOWED = 0.02;
    // Of a sum that some thousand drawn lines bring, each all or nothing.
    constexpr Real ALLOWED_DRAWN = 0.12;

    enum class By { NOTHING, MIRROR, PANE, BENT, MIRROR_AND_ITSELF, SMALL };
    enum Materials { PLATE, BLACK, MIRROR, GLASS };

    int failures = 0;

    void quad(Scene* s, std::array<Vec3, 4> c, int material, bool two_sided, std::array<Vec3, 4> n = {}) {
        for (const auto& k : {std::array<std::size_t, 3>{0, 1, 2}, std::array<std::size_t, 3>{0, 2, 3}}) {
            Triangle t;
            t.p = {c[k[0]], c[k[1]], c[k[2]]};
            t.normal = {n[k[0]], n[k[1]], n[k[2]]};
            t.material = material;
            t.two_sided = two_sided;
            s->triangles.push_back(t);
        }
    }
    void level(Scene* s, Real x0, Real x1, Real z0, Real z1, Real y, int material, bool two_sided, bool up = true) {
        const std::array<Vec3, 4> c{Vec3{x0, y, z0}, Vec3{x0, y, z1}, Vec3{x1, y, z1}, Vec3{x1, y, z0}};
        quad(s, up ? c : std::array<Vec3, 4>{c[3], c[2], c[1], c[0]}, material, two_sided);
    }
    void region(Scene* s, const char* name, Vec3 lo, Vec3 hi) {
        s->regions.push_back({name, 0.5 * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, 0.5 * (hi - lo)});
    }

    // `ground`: the half side of a black ground under the scene; 0: none.
    Scene scene_of(By by, bool matt, Real ground) {
        Scene s;
        s.name = "a sun and a plate";
        s.materials.resize(4);
        Material& plate = s.materials[PLATE];
        plate.rho = matt ? Colour{ALBEDO, ALBEDO, ALBEDO} : Colour{K, K, K};
        if (!matt) {
            plate.gltf = true;
            plate.metallic = 1;
            plate.roughness = ROUGH;
        }
        s.materials[MIRROR].rho = {K, K, K};
        s.materials[MIRROR].mirror = true;
        Material& glass = s.materials[GLASS];
        glass.rho = {TINT, TINT, TINT};
        glass.gltf = true;
        glass.transmission = 1;
        glass.ior = INDEX;
        glass.roughness = 0;
        level(&s, -1, 1, -1, 1, 0, PLATE, false);
        region(&s, "plate", {Real(-1.1), Real(-0.05), Real(-1.1)}, {Real(1.1), Real(0.05), Real(1.1)});
        if (ground > 0) {
            level(&s, -ground, ground, -ground, ground, Real(-0.4), BLACK, false);
            region(&s, "ground", {-ground, Real(-0.5), -ground}, {ground, Real(-0.3), ground});
        }
        const bool turned = by == By::SMALL || by == By::MIRROR || by == By::BENT || by == By::MIRROR_AND_ITSELF;
        if (turned && by != By::MIRROR_AND_ITSELF) {
            // The sun's own way to the plate is shut.
            level(&s, -3, Real(-0.1), Real(-1.4), Real(1.4), Real(1.2), BLACK, true);
            region(&s, "blocker", {Real(-3.1), Real(1.15), Real(-1.5)}, {Real(-0.05), Real(1.25), Real(1.5)});
        }
        if (turned) {
            region(&s, "mirror", {Real(1.95), Real(0.4), Real(-2.1)}, {Real(2.4), Real(3.6), Real(2.1)});
        }
        if (by == By::MIRROR || by == By::MIRROR_AND_ITSELF) {
            const Real lo = 0.5, hi = 3.5;
            quad(&s, {Vec3{2, lo, -2}, Vec3{2, lo, 2}, Vec3{2, hi, 2}, Vec3{2, hi, -2}}, MIRROR, true);
        }
        if (by == By::SMALL) {
            const Real lo = 2, hi = 2 + LITTLE, z = LITTLE / 2;
            quad(&s, {Vec3{2, lo, -z}, Vec3{2, lo, z}, Vec3{2, hi, z}, Vec3{2, hi, -z}}, MIRROR, true);
        }
        if (by == By::BENT) {
            const Real most = std::asin(Real(1.5) / RADIUS);
            const auto normal = [&](int k) {
                const Real f = most * (Real(2 * k) / STRIPS - 1);
                return Vec3{-std::cos(f), std::sin(f), 0};
            };
            for (int k = 0; k < STRIPS; ++k) {
                const Vec3 n = normal(k), m = normal(k + 1), centre{2 + RADIUS, 2, 0}, side{0, 0, 2};
                const Vec3 p = centre + RADIUS * n, q = centre + RADIUS * m;
                quad(&s, {p - side, p + side, q + side, q - side}, MIRROR, true, {n, n, m, m});
            }
        }
        if (by == By::PANE) {
            const Vec3 lo{-4, Real(1.2), -4}, hi{4, Real(1.3), 4};
            level(&s, lo.x, hi.x, lo.z, hi.z, hi.y, GLASS, false);
            level(&s, lo.x, hi.x, lo.z, hi.z, lo.y, GLASS, false, false);
            const auto wall = [&](Vec3 a, Vec3 b) {  // its outer side to the right of the way from a to b, seen from above
                quad(&s, {Vec3{a.x, lo.y, a.z}, Vec3{b.x, lo.y, b.z}, Vec3{b.x, hi.y, b.z}, Vec3{a.x, hi.y, a.z}}, GLASS,
                     false);
            };
            wall({lo.x, 0, lo.z}, {lo.x, 0, hi.z});
            wall({lo.x, 0, hi.z}, {hi.x, 0, hi.z});
            wall({hi.x, 0, hi.z}, {hi.x, 0, lo.z});
            wall({hi.x, 0, lo.z}, {lo.x, 0, lo.z});
            for (std::size_t k = s.triangles.size() - 12; k < s.triangles.size(); ++k) {
                s.triangles[k].mesh = 0;
            }
            region(&s, "pane", {Real(-4.1), Real(1.15), Real(-4.1)}, {Real(4.1), Real(1.35), Real(4.1)});
        }
        // By a mirror it comes from the left and is turned back.
        s.directionals.push_back({{turned ? S : -S, -S, 0}, {SUN, SUN, SUN}, 0});
        s.camera = look_at({Real(-0.85), Real(0.85), 0}, {0, 0, 0}, DEGREES, PIXELS, PIXELS);
        return s;
    }

    // Toward the light, and its irradiance across the beam, at the point x of the plate.
    struct Light {
        Vec3 toward;
        Real across;
    };
    Light light_at(By by, Vec3 x) {
        const Light plain{{S, S, 0}, SUN};
        if (by == By::MIRROR || by == By::MIRROR_AND_ITSELF) {
            return {plain.toward, SUN * K};
        }
        if (by == By::PANE) {
            const Real inside = std::sqrt(1 - S * S / (INDEX * INDEX));
            const Real rs = (S - INDEX * inside) / (S + INDEX * inside), rp = (INDEX * S - inside) / (INDEX * S + inside);
            const Real f = Real(0.5) * (rs * rs + rp * rp);
            return {plain.toward, SUN * TINT * (1 - f) / (1 + f)};
        }
        if (by != By::BENT) {
            return plain;
        }
        // The angle on the mirror whose turned line meets the plate at x: a higher one lands farther to the left or
        // to the right, one way over the whole mirror.
        struct Turned {
            Vec3 direction;
            Real cosine, length, lands;
        };
        const auto at = [](Real f) {
            const Vec3 n{-std::cos(f), std::sin(f), 0}, d{S, -S, 0};
            const Vec3 p = Vec3{2 + RADIUS, 2, 0} + RADIUS * n, r = d - (2 * dot(d, n)) * n;
            const Real length = -p.y / r.y;
            return Turned{r, -dot(d, n), length, p.x + length * r.x};
        };
        Real lo = -std::asin(Real(1.5) / RADIUS), hi = -lo;
        const bool rises = at(hi).lands > at(lo).lands;
        for (int k = 0; k < 60; ++k) {
            const Real f = Real(0.5) * (lo + hi);
            ((at(f).lands < x.x) == rises ? lo : hi) = f;
        }
        const Turned t = at(Real(0.5) * (lo + hi));
        return {-1 * t.direction, SUN * K * RADIUS * t.cosine / (RADIUS * t.cosine + 2 * t.length)};
    }

    // The radiance toward o of the plate under light from i: rho / pi cos, or the metal's D G F / (4 cos_o).
    Real response(bool matt, Vec3 o, Vec3 i) {
        const Real pi = std::acos(Real(-1));
        if (matt) {
            return ALBEDO / pi * i.y;
        }
        const Vec3 h = normalize(o + i);
        const Real a2 = std::pow(ROUGH, Real(4)), across = h.x * h.x + h.z * h.z;
        // cos^2 (a^2 - 1) + 1 of the half vector, without the loss of 1 - 1.
        const Real d = across + a2 * h.y * h.y;
        const auto lambda = [&](Real c) { return std::sqrt(a2 + (1 - a2) * c * c); };
        const Real g = 2 * i.y * o.y / (o.y * lambda(i.y) + i.y * lambda(o.y));
        const Real f = K + (1 - K) * std::pow(1 - dot(o, h), Real(5));
        return a2 / (pi * d * d) * g * f / (4 * o.y);
    }

    struct Solved {
        Scene scene;
        CarryCamera camera;
        std::unique_ptr<FrameResult> frame;
        std::unique_ptr<Unfound> unfound(const std::vector<UnfoundSheet>& sheets) const {
            return unfound_light(frame->carrier(), frame->scene(), frame->solution(), sheets,
                                 {Real(0.05), 256, EVENTS, STEPS});
        }
    };
    Solved solved(By by, bool matt, Real ground = 0) {
        Solved out;
        out.scene = scene_of(by, matt, ground);
        KindChoice kind;
        kind.formula = true;
        UnifiedScene u = unified_scene(std::make_shared<const Scene>(out.scene), GRID, 4, {}, kind);
        LampCounts lamp;
        lamp.direction_side = 8;
        lamp.max_events = EVENTS;
        lamp.max_steps = STEPS;
        lamp.stream = STREAM;
        FrameCounts fc;
        fc.handover_m = fc.table_s = 8;
        fc.cut_side = 1;
        fc.builder.l_p = fc.builder.l_d = 1;
        fc.builder.max_events = EVENTS;
        fc.builder.stream = STREAM;
        fc.solve.max_rounds = 400;
        out.camera = u.camera;
        out.frame = std::make_unique<FrameResult>(run_frame(std::move(u.cells), fc, standard_stages(lamp)));
        return out;
    }

    void expect(const char* name, bool good, const char* what) {
        failures += good ? 0 : 1;
        std::printf("  %-30s %s%s\n", name, what, good ? "" : "  FAILED");
    }

    void picture(const char* name, By by, bool matt, Real ground = 0) {
        const Solved s = solved(by, matt, ground);
        const Scene& scene = s.scene;
        const CarryCamera& camera = s.camera;
        const FrameResult& frame = *s.frame;
        const std::unique_ptr<Unfound> unfound = s.unfound(turning_sheets(frame.carrier(), SIDE));
        if (by == By::NOTHING) {
            expect(name, unfound == nullptr, "no record");
        }
        ReadInputs inputs;
        inputs.scene = &frame.scene();
        inputs.solution = &frame.solution();
        inputs.unfound = unfound.get();
        ReadOptions o;
        o.strategy = ReadStrategy::RAY;
        o.push = 1;
        o.gather = GatherMode::SPLIT;
        o.g = 2;
        o.g_direct = 1;
        o.max_events = EVENTS;
        o.max_steps = STEPS;
        o.stream = STREAM;
        Reader reader(frame.carrier(), inputs, o);
        reader.prepare();
        const LookupPicture p = lookup_render(reader, frame.carrier(), camera, 1, 1, PencilMode::RASTER);
        const Camera& eye = scene.camera;
        Real got = 0, want = 0;
        for (int k = 0; k < PIXELS * PIXELS; ++k) {
            const Real u = (2 * (k % PIXELS + Real(0.5)) / PIXELS - 1) * eye.tan_half_x,
                       v = (1 - 2 * (k / PIXELS + Real(0.5)) / PIXELS) * eye.tan_half_y;
            const Vec3 d = normalize(eye.forward + u * eye.right + v * eye.up);
            const Light l = light_at(by, eye.eye - (eye.eye.y / d.y) * d);
            want += response(matt, -1 * d, l.toward) * l.across;
            if (by == By::MIRROR_AND_ITSELF) {
                want += response(matt, -1 * d, {-S, S, 0}) * SUN;
            }
            got += p.mean[static_cast<std::size_t>(3 * k + 1)];
        }
        const bool good = std::abs(got / want - 1) <= ALLOWED;
        failures += good ? 0 : 1;
        std::printf("  %-30s mean %.5f, closed form %.5f, off %+.2f %% (allowed %.0f %%)%s\n", name,
                    double(got / (PIXELS * PIXELS)), double(want / (PIXELS * PIXELS)), double(100 * (got / want - 1)),
                    double(100 * ALLOWED), good ? "" : "  FAILED");
    }

    UnfoundSheet sheet_of_mirror(const Carrier& carrier, int side) {
        for (UnfoundSheet& sheet : turning_sheets(carrier, side)) {
            if (carrier.cell(sheet.turned_by).placement.to_world(Vec3{}).x > 1) {
                return sheet;
            }
        }
        return {};
    }

    // A mirror of LITTLE x LITTLE, some eighth of a cell of its lattice: the light it sends to the floor is the closed
    // form in the mean of many draws, k E cos(45) LITTLE^2.
    void small_mirror() {
        const Solved s = solved(By::SMALL, true);
        UnfoundSheet sheet = sheet_of_mirror(s.frame->carrier(), 8);
        const std::vector<UnfoundSheet::Cell> once = sheet.cells;
        for (int k = 1; k < DRAWS; ++k) {
            sheet.cells.insert(sheet.cells.end(), once.begin(), once.end());
        }
        sheet.power = [whole = sheet.power](const UnfoundSheet::Cell& c) { return (Real(1) / DRAWS) * whole(c); };
        const std::unique_ptr<Unfound> unfound = s.unfound({sheet});
        const Real side = Real(2.2) / GRID, want = SUN * K * S * LITTLE * LITTLE;
        Real got = 0;
        for (const auto& products : unfound ? unfound->field.products : decltype(unfound->field.products){}) {
            const auto arrival = products.find("arrival_field");
            for (std::size_t k = 0; arrival != products.end() && k < arrival->second.size(); ++k) {
                got += side * side * arrival->second[k].y;
            }
        }
        const bool good = std::abs(got / want - 1) <= ALLOWED_DRAWN;
        failures += good ? 0 : 1;
        std::printf("  %-30s flux %.5f, closed form %.5f, off %+.2f %% (allowed %.0f %%)%s\n", "matt, by a small mirror",
                    double(got), double(want), double(100 * (got / want - 1)), double(100 * ALLOWED_DRAWN),
                    good ? "" : "  FAILED");
    }

    // The mirror's sheet said to be another cell's: no line of it is that cell's.
    void sheet_of_another() {
        const Solved s = solved(By::MIRROR, false);
        UnfoundSheet sheet = sheet_of_mirror(s.frame->carrier(), SIDE);
        expect("a sheet of the mirror", s.unfound({sheet}) != nullptr, "a record");
        sheet.turned_by = sheet.turned_by == 0 ? 1 : 0;
        expect("a sheet of another cell", s.unfound({sheet}) == nullptr, "no record");
    }
}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    picture("metal, the sun itself", By::NOTHING, false);
    picture("metal, by a mirror", By::MIRROR, false);
    picture("metal, through a pane", By::PANE, false);
    picture("metal, through a pane, ground", By::PANE, false, 100);
    picture("metal, by a bent mirror", By::BENT, false);
    picture("metal, by a mirror and direct", By::MIRROR_AND_ITSELF, false);
    picture("matt, the sun itself", By::NOTHING, true);
    picture("matt, by a mirror", By::MIRROR, true);
    picture("matt, through a pane", By::PANE, true);
    picture("matt, by a bent mirror", By::BENT, true);
    picture("matt, by a mirror and direct", By::MIRROR_AND_ITSELF, true);
    small_mirror();
    sheet_of_another();
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
