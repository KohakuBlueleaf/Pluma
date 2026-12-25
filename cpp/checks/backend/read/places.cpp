// Quill's places (docs/read_halves.md 4d) on light that is given: the solution of a small scene is replaced by one in which
// every cell's surfaces shine with one radiance, so that Q + N at an event is known. A closed room in which all shines alike
// (a furnace); a floor under a bright panel with a dark board between, against the closed form; the mean over the shifts of
// the lattice with every piece named and with none; the same scene a thousand times larger and smaller; and a polished
// floor whose diffuse base under the layer is read by the sums over functions of the cosine and by the answers toward all
// directions, the derivatives of these functions; and the light of a sky in a mirror,
// brought by the places and by the events' lines.
#include "../../../src/backend/gaze/sources/seen_polygon.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "bolt/material/gltf.hpp"
#include "bolt/backend/frame/frame.hpp"
#include "bolt/backend/lamp/lamp_side.hpp"
#include "bolt/backend/read/camera_read.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "bolt/backend/read/front/light.hpp"
#include "bolt/backend/read/front/places/places.hpp"
#include "bolt/backend/read/picture.hpp"
#include "bolt/backend/read/ray_read.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/scenes.hpp"
#include "bolt/scene/types.hpp"

using namespace bolt;

namespace {

    constexpr Real ALBEDO = 0.5, NONE_NAMED = std::numeric_limits<Real>::infinity(), ALL_NAMED = 1e-6;
    constexpr int PIXELS = 64, EVENTS = 8, STEPS = 64, STREAM = 11, SHIFTS = 16, POINTS = 8;
    constexpr Real STANDARD_ERRORS = 4;
    int failures = 0;

    void hold(const char* what, Real value, Real bound) {
        const bool good = value <= bound;
        failures += good ? 0 : 1;
        std::printf("  %-86s %.3e, at most %.3e%s\n", what, double(value), double(bound), good ? "" : "  FAILED");
    }

    void quad(Scene* s, Vec3 at, Vec3 u, Vec3 v) {
        for (const auto& corners : {std::array<Vec3, 3>{at, at + u, at + u + v}, std::array<Vec3, 3>{at, at + u + v, at + v}}) {
            Triangle t;
            t.p = corners;
            t.material = 0;
            s->triangles.push_back(t);
        }
    }
    void region(Scene* s, const char* name, Vec3 lo, Vec3 hi) {
        s->regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)});
    }
    Scene empty_scene(const char* name) {
        Scene s;
        s.name = name;
        Material m;
        m.rho = {ALBEDO, ALBEDO, ALBEDO};
        s.materials = {m};
        s.environment = {1, 1, 1};
        return s;
    }

    // A closed room of two cells: the wall at x = 2 stands in a cell of its own.
    Scene room() {
        Scene s = empty_scene("room");
        region(&s, "room", {-2.1, -0.1, -2.1}, {2, 2.1, 2.1});
        region(&s, "end", {2, -0.1, -2.1}, {2.2, 2.1, 2.1});
        for (const auto& [x, wide] : {std::pair<Real, Real>{-2, 4}, {2, 0.1}}) {
            quad(&s, {x, 0, -2}, {0, 0, 4}, {wide, 0, 0});
            quad(&s, {x, 2, -2}, {wide, 0, 0}, {0, 0, 4});
            quad(&s, {x, 0, -2}, {wide, 0, 0}, {0, 2, 0});
            quad(&s, {x, 0, 2}, {0, 2, 0}, {wide, 0, 0});
        }
        quad(&s, {-2, 0, -2}, {0, 2, 0}, {0, 0, 4});
        quad(&s, {2.1, 0, -2}, {0, 0, 4}, {0, 2, 0});
        s.camera = look_at({-1.5, 1, 1.5}, {1.5, 0.7, -0.5}, 70, PIXELS, PIXELS);
        return s;
    }

    struct Rectangle {
        Real x0, x1, z0, z1;
    };
    constexpr Rectangle PANEL{-1, 1, -1, 1}, BOARD{-0.4, 0.3, -0.5, 0.5};

    // A floor at 0, a board at 1 and a panel at 2, all lengths times `scale`.
    Scene under_board(Real scale, bool polished = false) {
        Scene s = empty_scene("board");
        const auto slab = [&](const char* name, const Rectangle& r, Real y, bool up) {
            constexpr Real EDGE = 0.05;
            region(&s, name, scale * Vec3{r.x0 - EDGE, y - EDGE, r.z0 - EDGE}, scale * Vec3{r.x1 + EDGE, y + EDGE, r.z1 + EDGE});
            const Vec3 at = scale * Vec3{r.x0, y, r.z0}, along = scale * Vec3{r.x1 - r.x0, 0, 0}, across = scale * Vec3{0, 0, r.z1 - r.z0};
            up ? quad(&s, at, across, along) : quad(&s, at, along, across);
        };
        slab("floor", {-2, 2, -2, 2}, 0, true);
        slab("board", BOARD, 1, false);
        slab("panel", PANEL, 2, false);
        if (polished) {
            Material& m = s.materials.front();
            m.gltf = true;
            m.metallic = 0;
            m.roughness = 0.1;
        }
        s.camera = look_at(scale * Vec3{0, 0.9, 1.4}, scale * Vec3{0, 0, 0.1}, 45, PIXELS, PIXELS);
        return s;
    }

    // A floor before a mirror, under a sky.
    Scene before_mirror() {
        Scene s = empty_scene("mirror");
        Material mirror;
        mirror.gltf = true;
        mirror.metallic = 1;
        mirror.roughness = 0;
        mirror.rho = {0.9, 0.9, 0.9};
        s.materials.push_back(mirror);
        region(&s, "floor", {-2, -0.1, -2}, {2, 0.1, 2});
        region(&s, "mirror", {-2, 0.2, -2.3}, {2, 2.2, -2.1});
        quad(&s, {-2, 0, -2}, {0, 0, 4}, {4, 0, 0});
        const std::size_t floor = s.triangles.size();
        quad(&s, {-2, 0.2, -2.2}, {4, 0, 0}, {0, 2, 0});
        for (std::size_t k = floor; k < s.triangles.size(); ++k) {
            s.triangles[k].material = 1;
        }
        s.camera = look_at({0, 1.2, 3}, {0, 0, 0}, 20, PIXELS, PIXELS);
        return s;
    }

    // The share of the cosine-weighted hemisphere that a rectangle parallel to the surface takes, `h` above a point at 0.
    Real share_of(const Rectangle& r, Real h) {
        if (!(r.x1 > r.x0 && r.z1 > r.z0)) {
            return 0;
        }
        const auto corner = [h](Real x, Real z) {
            const Real a = std::sqrt(h * h + x * x), b = std::sqrt(h * h + z * z);
            return (x / a * std::atan(z / a) + z / b * std::atan(x / b)) / (2 * PI);
        };
        return corner(r.x1, r.z1) - corner(r.x0, r.z1) - corner(r.x1, r.z0) + corner(r.x0, r.z0);
    }
    // What a floor point sees of the panel beside the board: the board's shadow on the panel's plane is it twice as large.
    Real seen_of_panel(Real x, Real z) {
        const auto from = [&](const Rectangle& r, Real by) { return Rectangle{by * (r.x0 - x), by * (r.x1 - x), by * (r.z0 - z), by * (r.z1 - z)}; };
        const Rectangle panel = from(PANEL, 1), dark = from(BOARD, 2);
        return share_of(panel, 2) - share_of({std::max(panel.x0, dark.x0), std::min(panel.x1, dark.x1), std::max(panel.z0, dark.z0), std::min(panel.z1, dark.z1)}, 2);
    }

    // A scene whose light is given, and its events as they land.
    class Given {
    public:
        // `radiance`: by region. `dark`: pieces that shine with nothing may be named too.
        Given(const Scene& scene, std::vector<Real> radiance, bool dark = false) : radiance_(std::move(radiance)), frame_(solved(scene, &camera_)) {
            solution_ = frame_.solution();
            for (std::size_t c = 0; c < radiance_.size(); ++c) {
                const Real arriving = PI * radiance_[c] / ALBEDO;
                for (Colour& v : solution_.products[c].at("arrival_field")) {
                    v = {arriving, arriving, arriving};
                }
                for (Colour& v : solution_.products[c].at("slopes")) {
                    v = {};
                }
                const auto& pieces = entries(c).pieces;
                for (std::size_t p = 0; (radiance_[c] > 0 || dark) && p < pieces.size(); ++p) {
                    bright_.pieces.push_back({static_cast<int>(c), static_cast<int>(p), radiance_[c]});
                }
            }
            bright_.toward = [this](std::size_t k, Vec3 x) {
                std::vector<Vec3> none;
                return bright_.join(k, x, 0, {}, &none) > 0 ? bright_.pieces[k].brightest : Real(-1);
            };
            bright_.join = [this](std::size_t k, Vec3 x, int n, Vec3 turn, std::vector<Vec3>* directions) {
                const auto& piece = bright_.pieces[k];
                return gaze::directions_to(frame_.carrier().cell(piece.cell), entries(static_cast<std::size_t>(piece.cell)).pieces[static_cast<std::size_t>(piece.piece)], x, n, turn, directions);
            };
        }
        Given(const Given&) = delete;

        struct Event {
            int pixel;
            Vec3 point;
            Real value;
        };
        // Q + N at every first event.
        std::vector<Event> read(const front::PlaceCounts& counts, front::PlaceReport* report = nullptr,
                                std::vector<Real>* places = nullptr) const {
            return read(counts, report, places, STREAM, false, 1, nullptr);
        }
        // `turned`: the places bring the turned light, else `lines` x `lines` lines of every event do. `mean`: the picture's.
        std::vector<Event> read(const front::PlaceCounts& counts, front::PlaceReport* report, std::vector<Real>* places, int stream, bool turned, int lines, Real* mean) const {
            ReadOptions options;
            options.turned_by_places = turned;
            options.strategy = ReadStrategy::QUILL;
            options.push = 1;
            options.gather = GatherMode::SPLIT;
            options.g = lines;
            options.max_events = EVENTS;
            options.max_steps = STEPS;
            options.stream = static_cast<std::uint64_t>(stream);
            const Carrier& cells = frame_.carrier();
            LookupPicture picture = blank_picture(camera_.width, camera_.height, 1, 1);
            const CameraLines view(cells, camera_, 1, PencilMode::RASTER, picture.map, picture.map_counts);
            const LightMaps maps(cells, {}, true, 0, options.direct);
            front::WorldInputs in;
            in.scene = &frame_.scene();
            in.maps = &maps;
            const front::World world(cells, in, options);
            front::Landing landed;
            std::vector<front::Record> records(1);
            std::vector<front::OpenPlaces> open(1);
            RayCounts counted;
            land_pixels(world, view, 0, PIXELS * PIXELS, picture, landed, counted);
            serve_pixels(world, view, 0, PIXELS * PIXELS, picture, landed, records[0], counted, nullptr, nullptr, nullptr, &open[0]);
            const front::Light light(cells, {&frame_.scene(), &solution_, nullptr, nullptr, nullptr}, options);
            const front::Complement none;
            const front::Scattered scattered(cells, none);
            ReadStats stats;
            const front::PlaceReport said = front::light_by_places(world, light, cells, camera_, counts, bright_, scattered, open, &records, &stats, places);
            if (report != nullptr) {
                *report = said;
            }
            if (mean != nullptr) {
                std::vector<LineAnswer> answers;
                read_record(light, nullptr, records[0], answers, counted);
                weigh_pixels(answers, 0, PIXELS * PIXELS, picture);
                *mean = 0;
                for (const Real v : picture.mean) {
                    *mean += v / static_cast<Real>(picture.mean.size());
                }
            }
            std::vector<Event> out;
            for (const front::OpenPlaces::At& e : open[0].events) {
                out.push_back({e.pixel, e.point, records[0].light[e.light].x});
            }
            return out;
        }

    private:
        static FrameResult solved(const Scene& scene, CarryCamera* camera) {
            UnifiedScene u = unified_scene(std::make_shared<const Scene>(scene), 8, 4);
            LampCounts counts;
            counts.direction_side = 16;
            counts.max_events = EVENTS;
            counts.max_steps = STEPS;
            counts.stream = STREAM;
            counts.want_flight = true;
            counts.share = ShareSetting::NEEDED;
            FrameCounts fc;
            fc.want_flight = true;
            fc.handover_m = fc.table_s = 8;
            fc.builder.l_p = fc.builder.l_d = 1;
            fc.builder.max_events = EVENTS;
            fc.builder.stream = STREAM;
            fc.builder.share = ShareSetting::NEEDED;
            fc.solve.max_rounds = 400;
            fc.order = 2;
            *camera = u.camera;
            return run_frame(std::move(u.cells), fc, standard_stages(counts));
        }
        const CellEntries& entries(std::size_t c) const { return frame_.scene().cell_entries[c]; }

        std::vector<Real> radiance_;
        CarryCamera camera_;
        FrameResult frame_;
        FieldSolution solution_;
        front::NamedPieces bright_;
    };

    front::PlaceCounts counts_of(int side, int cosets, Real reach, Real named, int shift = 0) {
        front::PlaceCounts c;
        c.side = side;
        c.cosets = cosets;
        c.reach = reach;
        c.facing = 0.9;
        c.least_pixels = 4;
        c.named = named;
        c.named_lines = 64;
        c.shift = shift;
        return c;
    }
    Real mean_of(const std::vector<Given::Event>& events) {
        Real sum = 0;
        for (const Given::Event& e : events) {
            sum += e.value / static_cast<Real>(events.size());
        }
        return sum;
    }
    Real worst_off(const std::vector<Given::Event>& events, Real value) {
        Real worst = 0;
        for (const Given::Event& e : events) {
            worst = std::max(worst, std::abs(e.value - value));
        }
        return worst;
    }

    // The mean with every piece named less that with none, over the shifts. It is held where the light of a piece and what
    // hides it are alike for all places near, which sharing goes by; elsewhere it is a number to read.
    void parting(const char* what, const Given& scene, int cosets, bool held) {
        Real sum = 0, squares = 0, whole = 0;
        long lines = 0;
        for (int k = 0; k < SHIFTS; ++k) {
            front::PlaceReport report;
            const Real none = mean_of(scene.read(counts_of(16, cosets, 0.4, NONE_NAMED, k)));
            const Real off = mean_of(scene.read(counts_of(16, cosets, 0.4, ALL_NAMED, k), &report)) - none;
            whole += none / SHIFTS;
            sum += off / SHIFTS;
            squares += off * off / SHIFTS;
            lines += report.named_lines;
        }
        const Real error = std::sqrt(std::max(Real(0), squares - sum * sum) / (SHIFTS - 1));
        std::printf("  %s, %d part(s): the mean without names %.5f, with names less that %.2e, standard error %.2e, %ld lines to pieces\n", what, cosets, double(whole), double(sum), double(error), lines / SHIFTS);
        if (held) {
            hold("  the difference", std::abs(sum), STANDARD_ERRORS * error);
        }
    }

    void furnace(const Given& scene) {
        std::printf("a closed room, all radiances 1: Q + N is the albedo\n");
        const Real rounding = 256 * std::numeric_limits<Real>::epsilon();
        hold("the most that an event is off, none named", worst_off(scene.read(counts_of(16, 4, 0.4, NONE_NAMED)), ALBEDO), rounding);
        front::PlaceReport report;
        const std::vector<Given::Event> named = scene.read(counts_of(16, 4, 0.4, ALL_NAMED), &report);
        std::printf("  every piece named: %ld joined by %ld lines; the most that an event is off %.3e, the mean %.3e\n", report.named, report.named_lines, double(worst_off(named, ALBEDO)), double(mean_of(named) - ALBEDO));
        parting("the room", scene, 1, true);
        parting("the room", scene, 4, true);
    }

    void board(const Given& scene) {
        std::printf("a floor under a bright panel with a dark board between, at %d points\n", POINTS * POINTS);
        struct Way {
            const char* name;
            front::PlaceCounts counts;
        };
        for (const Way& w : {Way{"4096 directions, reach .05", counts_of(64, 1, 0.05, NONE_NAMED)}, Way{"256 directions, reach .05", counts_of(16, 1, 0.05, NONE_NAMED)}, Way{"256 directions, reach .4", counts_of(16, 1, 0.4, NONE_NAMED)}, Way{"256 directions in 4 parts, reach .4, named as by default", counts_of(16, 4, 0.4, 2)}}) {
            std::vector<Real> places;  // six numbers each: the pixel, the point, the radius, whether it is fine
            Real outside = 0, squares = 0, most = 0;
            int taken = 0;
            for (const Given::Event& e : scene.read(w.counts, nullptr, &places)) {
                const int i = e.pixel % PIXELS, j = e.pixel / PIXELS, step = PIXELS / POINTS;
                if (i % step != step / 2 || j % step != step / 2 || std::abs(e.point.y) > Real(0.01)) {
                    continue;
                }
                const Real truth = ALBEDO * seen_of_panel(e.point.x, e.point.z);
                // The read is a mean of the places that reach the point: it lies among what they should have.
                Real low = std::numeric_limits<Real>::infinity(), high = 0;
                for (std::size_t k = 0; k + 5 < places.size(); k += 6) {
                    const Vec3 at{places[k + 1], places[k + 2], places[k + 3]};
                    if (length(at - e.point) < places[k + 4]) {
                        const Real there = ALBEDO * seen_of_panel(at.x, at.z);
                        low = std::min(low, there);
                        high = std::max(high, there);
                    }
                }
                outside = std::max({outside, low - e.value, e.value - high});
                most = std::max(most, truth);
                squares += (e.value - truth) * (e.value - truth);
                ++taken;
            }
            std::printf("  %s: %zu places, %d points, rms off the closed form %.2e, its largest value %.4f\n", w.name, places.size() / 6, taken, double(std::sqrt(squares / static_cast<Real>(taken))), double(most));
            failures += taken == POINTS * POINTS ? 0 : 1;
            // (The error of an edge under M points of a lattice falls like M^(-3/4).)
            const int looks = w.counts.side * w.counts.side / w.counts.cosets;
            hold("  the most that a point is outside the closed form at the places it reads", outside, ALBEDO * std::pow(static_cast<Real>(looks), Real(-0.75)));
        }
        parting("the floor", scene, 1, false);
        parting("the floor", scene, 4, false);
    }

    void scaling(const Given& one) {
        std::printf("the same a thousand times larger and smaller\n");
        const front::PlaceCounts counts = counts_of(16, 4, 0.4, 2);
        front::PlaceReport first;
        const std::vector<Given::Event> plain = one.read(counts, &first);
        for (const Real scale : {Real(1000), Real(0.001)}) {
            const Given other(under_board(scale), {0, 0, 1});
            front::PlaceReport report;
            const std::vector<Given::Event> events = other.read(counts, &report);
            Real worst = 0;
            for (std::size_t k = 0; k < std::min(plain.size(), events.size()); ++k) {
                worst = std::max(worst, std::abs(plain[k].value - events[k].value));
            }
            std::printf("  scale %g: %ld places for %ld, %ld lines for %ld, %ld links for %ld\n", double(scale), report.places, first.places, report.lines, first.lines, report.links, first.links);
            hold("  the places, the lines and the links that differ", static_cast<Real>(std::abs(report.places - first.places) + std::abs(report.lines - first.lines) + std::abs(report.links - first.links) + std::abs(report.events - first.events)), 0);
            hold("  the largest difference of an event", worst, 256 * std::numeric_limits<Real>::epsilon());
        }
    }


    void by_cosine(const Given& scene) {
        std::printf("a polished floor, its base by functions of the cosine\n");
        front::PlaceCounts counts = counts_of(16, 4, 0.4, 2);
        front::PlaceReport with, without;
        const std::vector<Given::Event> few = scene.read(counts, &with);
        counts.by_cosine = false;
        const std::vector<Given::Event> all = scene.read(counts, &without);
        Real worst = 0, most = 0;
        for (std::size_t k = 0; k < few.size(); ++k) {
            worst = std::max(worst, std::abs(few[k].value - all[k].value));
            most = std::max(most, all[k].value);
        }
        std::printf("  %ld of %ld events by %ld functions, %ld answers for %ld; the largest value %.4f\n", with.by_cosine, with.events, with.functions, with.responses, without.responses, double(most));
        failures += with.by_cosine > 0 && without.by_cosine == 0 && most > 0 ? 0 : 1;
        hold("the largest difference of an event", worst, 256 * std::numeric_limits<Real>::epsilon());
    }

    // The derivative by the cosine that the turn of a normal is taken with, against the quotient of differences midway
    // between two nodes of the tables (there the function is smooth).
    void slopes() {
        constexpr int NODES = 48, TABLES = 2 * NODES;
        const Real step = std::cbrt(std::numeric_limits<Real>::epsilon());
        Real worst = 0;
        for (int n = 0; n <= TABLES; ++n) {
            for (int i = 0; i + 1 < NODES; ++i) {
                const Real x = (static_cast<Real>(i) + Real(0.5)) / (NODES - 1), c = x * x, h = step * c;
                const Real by_steps = (cosine_table(c + h, n) - cosine_table(c - h, n)) / (2 * h);
                worst = std::max(worst, std::abs(by_steps - cosine_table_slope(c, n)));
            }
        }
        std::printf("the functions of the cosine and their derivatives\n");
        hold("the largest difference", worst, 100 * step * step);
    }

    // The whole picture, for the light by lines stands in the record beside the places'.
    void turned(const Given& scene) {
        std::printf("a floor before a mirror, under a sky: the turned light\n");
        constexpr int LINES = 4;
        for (const Real named : {NONE_NAMED, Real(2)}) {
            Real sum = 0, squares = 0, whole = 0;
            for (int k = 0; k < SHIFTS; ++k) {
                const front::PlaceCounts counts = counts_of(16, 4, 0.1, named, k);
                Real by_lines = 0, by_places = 0;
                scene.read(counts, nullptr, nullptr, k + 1, false, LINES, &by_lines);
                scene.read(counts, nullptr, nullptr, k + 1, true, LINES, &by_places);
                whole += by_lines / SHIFTS;
                sum += (by_places - by_lines) / SHIFTS;
                squares += (by_places - by_lines) * (by_places - by_lines) / SHIFTS;
            }
            const Real error = std::sqrt(std::max(Real(0), squares - sum * sum) / (SHIFTS - 1));
            std::printf("  %s: the picture's mean by the events' lines %.5f, by the places more by %.2e, standard error %.2e\n", named > 100 ? "none named" : "named as by default", double(whole), double(sum), double(error));
            failures += error > 0 ? 0 : 1;
            hold("  the difference", std::abs(sum), STANDARD_ERRORS * error);
        }
    }

}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    furnace(Given(room(), {1, 1}));
    const Given one(under_board(1), {0, 0, 1});
    board(one);
    scaling(one);
    slopes();
    by_cosine(Given(under_board(1, true), {0, 0, 1}));
    turned(Given(before_mirror(), {0, 0}, true));
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
