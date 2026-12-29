// Quill's places (docs/read_halves.md 4d) on light that is given: the solution of a small scene is replaced by one in which
// every cell's surfaces shine with one radiance, so that Q + N at an event is known. A closed room in which all shines alike
// (a furnace); a floor under a bright panel with a dark board between, against the closed form; the mean over the shifts of
// the lattice with lines to the patches and without; the density of its directions, what it weighs patches by and how it draws them; the same scene a thousand times larger and smaller; and a polished
// floor whose diffuse base under the layer is read by the sums over functions of the cosine and by the answers toward all
// directions, the derivatives of these functions; and the light of a sky in a mirror,
// brought by the places and by the events' lines.
#include "../../../src/backend/read/front/places/event_ways.hpp"
#include "../../../src/backend/read/front/places/place_lattice.hpp"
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
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "bolt/backend/read/front/light.hpp"
#include "bolt/backend/read/front/places/lit_patches.hpp"
#include "bolt/backend/read/front/places/places.hpp"
#include "bolt/backend/read/camera/picture.hpp"
#include "bolt/backend/read/ray_read.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/scenes.hpp"
#include "bolt/scene/types.hpp"

using namespace bolt;

namespace {

    constexpr Real ALBEDO = 0.5;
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

    // A floor at 0 and a panel at 2, ten times as wide.
    constexpr Rectangle WIDE{-20, 20, -20, 20};
    Scene under_wide_panel() {
        Scene s = empty_scene("wide");
        region(&s, "floor", {-2.05, -0.05, -2.05}, {2.05, 0.05, 2.05});
        region(&s, "panel", {WIDE.x0 - Real(0.05), 1.95, WIDE.z0 - Real(0.05)}, {WIDE.x1 + Real(0.05), 2.05, WIDE.z1 + Real(0.05)});
        quad(&s, {-2, 0, -2}, {0, 0, 4}, {4, 0, 0});
        quad(&s, {WIDE.x0, 2, WIDE.z0}, {WIDE.x1 - WIDE.x0, 0, 0}, {0, 0, WIDE.z1 - WIDE.z0});
        s.camera = look_at({0, 0.9, 1.4}, {0, 0, 0.1}, 45, PIXELS, PIXELS);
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
        // `radiance`: by region.
        Given(const Scene& scene, std::vector<Real> radiance) : radiance_(std::move(radiance)), frame_(solved(scene, &camera_)) {
            solution_ = frame_.solution();
            for (std::size_t c = 0; c < radiance_.size(); ++c) {
                const Real arriving = PI * radiance_[c] / ALBEDO;
                for (Colour& v : solution_.products[c].at("arrival_field")) {
                    v = {arriving, arriving, arriving};
                }
                for (Colour& v : solution_.products[c].at("slopes")) {
                    v = {};
                }
                const UnifiedCell& cell = frame_.carrier().cell(static_cast<int>(c));
                for (const PrivatePlace& at : cell.field.sets.front().places) {
                    std::vector<std::array<Vec3, 3>> shape;
                    for (const std::array<Vec3, 3>& t : at.triangles) {
                        shape.push_back({cell.placement.to_world(t[0]), cell.placement.to_world(t[1]), cell.placement.to_world(t[2])});
                    }
                    const bool lit = radiance_[c] > 0 && patches_.add(cell.placement.to_world(at.at), cell.placement.to_world_direction(at.normal), radiance_[c], shape);
                    patches_.of_place.push_back(lit ? static_cast<int>(patches_.size()) - 1 : -1);
                }
                patches_.first_place.push_back(patches_.of_place.size());
            }
        }
        Given(const Given&) = delete;

        const CarryCamera& camera() const { return camera_; }

        struct Event {
            int pixel;
            Vec3 point;
            Real value;
        };
        // Q + N at every first event. `aimed`: half of the places' lines go to the patches, else there are none to go to.
        std::vector<Event> read(const front::PlaceCounts& counts, bool aimed, front::PlaceReport* report = nullptr,
                                std::vector<Real>* places = nullptr) const {
            return read(counts, aimed, report, places, STREAM, false, 1, nullptr);
        }
        // `turned`: the places bring the turned light, else `lines` x `lines` lines of every event do. `mean`: the picture's.
        std::vector<Event> read(const front::PlaceCounts& counts, bool aimed, front::PlaceReport* report, std::vector<Real>* places, int stream, bool turned, int lines, Real* mean) const {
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
            const front::PlaceReport said = front::light_by_places(world, light, cells, camera_, counts, aimed ? patches_ : front::LitPatches{}, scattered, open, &records, &stats, places);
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
        fc.cut_side = 1;
            fc.builder.l_p = fc.builder.l_d = 1;
            fc.builder.max_events = EVENTS;
            fc.builder.stream = STREAM;
            fc.builder.share = ShareSetting::NEEDED;
            fc.solve.max_rounds = 400;
            fc.order = 2;
            *camera = u.camera;
            return run_frame(std::move(u.cells), fc, standard_stages(counts));
        }

        std::vector<Real> radiance_;
        CarryCamera camera_;
        FrameResult frame_;
        FieldSolution solution_;
        front::LitPatches patches_;
    };

    front::PlaceCounts counts_of(int side, int cosets, Real reach, int shift = 0) {
        front::PlaceCounts c;
        c.side = side;
        c.cosets = cosets;
        c.reach = reach;
        c.facing = 0.9;
        c.least_pixels = 4;
        c.direction_share = 2;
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

    // The mean with lines to the patches less that without, over the shifts. It is held where the light and what hides it
    // are alike for all places near; elsewhere it is a number to read.
    void parting(const char* what, const Given& scene, int cosets, bool held) {
        Real sum = 0, squares = 0, whole = 0;
        long lines = 0;
        for (int k = 0; k < SHIFTS; ++k) {
            front::PlaceReport report;
            const front::PlaceCounts counts = counts_of(16, cosets, 0.4, k);
            const Real none = mean_of(scene.read(counts, false));
            const Real off = mean_of(scene.read(counts, true, &report)) - none;
            whole += none / SHIFTS;
            sum += off / SHIFTS;
            squares += off * off / SHIFTS;
            lines += report.reached;
        }
        const Real error = std::sqrt(std::max(Real(0), squares - sum * sum) / (SHIFTS - 1));
        std::printf("  %s, %d part(s): the mean without lines to patches %.5f, with them more by %.2e, standard error %.2e, %ld of them\n", what, cosets, double(whole), double(sum), double(error), lines / SHIFTS);
        failures += lines > 0 ? 0 : 1;
        if (held) {
            hold("  the difference", std::abs(sum), STANDARD_ERRORS * error);
        }
    }

    void furnace(const Given& scene) {
        std::printf("a closed room, all radiances 1: Q + N is the albedo\n");
        // (The even directions do not lie by the cosine: the lattice weighs it, to its error on M points as below.)
        hold("the most that an event is off, no lines to patches", worst_off(scene.read(counts_of(16, 4, 0.4), false), ALBEDO), ALBEDO * std::pow(Real(32), Real(-0.75)));
        front::PlaceReport report;
        const std::vector<Given::Event> aimed = scene.read(counts_of(16, 4, 0.4), true, &report);
        std::printf("  %ld of %ld lines came to their patch; the most that an event is off %.3e, the mean %.3e\n", report.reached, report.sent, double(worst_off(aimed, ALBEDO)), double(mean_of(aimed) - ALBEDO));
        parting("the room", scene, 1, true);
        parting("the room", scene, 4, true);
    }

    // The mean over numbers spread evenly within `half` about x of the part above 0 and of the number there, by many of them.
    constexpr int STEPS_OF = 20000;
    std::array<Real, 2> above(Real x, Real half) {
        Real share = 0, mean = 0;
        for (int k = 0; k < STEPS_OF; ++k) {
            const Real at = x + half * (2 * (static_cast<Real>(k) + Real(0.5)) / STEPS_OF - 1);
            share += at > 0 ? Real(1) / STEPS_OF : Real(0);
            mean += at > 0 ? at / STEPS_OF : Real(0);
        }
        return {share, mean};
    }

    // What a place weighs patches by, against the means that it stands for, taken by many numbers, one patch at a time; that
    // a patch has a weight where any corner of it sees the place; and what it draws at even steps: of n each patch gets n
    // times its chance to less than one.
    void drawing() {
        constexpr int PATCHES = 1000, DRAWS = 4096;
        std::printf("%d patches weighed for a place, and %d draws at even steps\n", PATCHES, DRAWS);
        std::uint64_t drawn = 0;
        const auto number = [&] { return 2 * keyed_uniform(STREAM, 0, 0, ++drawn) - 1; };
        const auto vector = [&] { return Vec3{number(), number(), number()}; };
        front::LitPatches patches;
        const Vec3 x = Real(0.1) * vector(), normal = normalize(vector());
        std::vector<Real> plain;
        std::vector<char> seen;
        Real whole = 0;
        for (int k = 0; k < PATCHES; ++k) {
            // Two triangles on one edge, some flat and small, some bent and wide.
            const Real size = k % 2 == 0 ? Real(0.01) : Real(0.3);
            const Vec3 at = vector(), u = size * vector(), v = size * vector(), w = k % 4 < 2 ? Real(-1) * v : Real(-1) * v + Real(0.3) * size * vector();
            const std::vector<std::array<Vec3, 3>> shape{{at, at + u, at + v}, {at, at + w, at + u}};
            const Vec3 one = cross(u, v), two = cross(w, u), facing = normalize(one + two);
            const Real radiance = 1 + number(), area = (length(one) + length(two)) / 2;
            const Vec3 middle = at + (Real(1) / 3) * u;
            patches.add(middle, facing, radiance, shape);
            Real extent = 0, height = 0, bend = 0;
            bool any = false;
            for (const auto& t : shape) {
                const Vec3 own = normalize(cross(t[1] - t[0], t[2] - t[0]));
                bend = std::max(bend, length(own - facing));
                for (const Vec3 corner : t) {
                    extent = std::max(extent, length(corner - middle));
                    height = std::max(height, std::abs(dot(corner - middle, facing)));
                    any = any || (dot(corner - x, normal) > Real(0.001) && dot(corner - x, own) < Real(-0.001));
                }
            }
            seen.push_back(any);
            const Vec3 way = middle - x;
            const Real r = length(way), turn = dot(normal, facing);
            const std::array<Real, 2> here = above(dot(way, normal), extent * std::sqrt(1 - turn * turn) + height * std::abs(turn));
            const Real there = above(-dot(way, facing), height + bend * r)[1];
            plain.push_back(radiance * area * (here[1] / r + here[0] / 2) * there / r / (r * r + area / PI));
            whole += plain.back();
        }
        front::PatchWeights weights;
        weights.weigh(patches, x, normal);
        std::vector<int> got(PATCHES, 0);
        for (int k = 0; k < DRAWS; ++k) {
            ++got[weights.draw((static_cast<Real>(k) + Real(0.5)) / DRAWS)];
        }
        Real off = 0, share = 0, largest = 0;
        int behind = 0, without = 0;
        for (std::size_t k = 0; k < plain.size(); ++k) {
            off = std::max(off, std::abs(weights.chance(k) - plain[k] / whole));
            largest = std::max(largest, plain[k] / whole);
            share = std::max(share, std::abs(static_cast<Real>(got[k]) - DRAWS * weights.chance(k)));
            const Vec3 way = Vec3{patches.x[k], patches.y[k], patches.z[k]} - x;
            behind += seen[k] && !(dot(way, normal) > 0 && dot(way, Vec3{patches.nx[k], patches.ny[k], patches.nz[k]}) < 0) ? 1 : 0;
            without += seen[k] && !(weights.chance(k) > 0) ? 1 : 0;
        }
        std::printf("  %d patches of which a corner is seen lie or look away by their middle\n", behind);
        failures += behind > 0 ? 0 : 1;
        hold("those without a chance", static_cast<Real>(without), 0);
        // (Of the many numbers one more or less is above 0.)
        hold("the most that a chance is off", off, 2 * largest / STEPS_OF);
        hold("the most that a patch's draws are off", share, 1 + DRAWS * PATCHES * std::numeric_limits<Real>::epsilon());
    }

    // The density of a place's directions: the square's points under each of some cosines are the density's integral, and a
    // reader whose normal is turned from the place's finds even light as even, by no more than a bounded answer.
    void density() {
        constexpr int SIDE = 256, TURNS = 4;
        std::printf("the density of a place's directions, by %d points of the square\n", SIDE * SIDE);
        const Frame upright{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        std::array<Real, 8> below{};
        std::array<Real, TURNS> mean{}, most{};
        for (int k = 0; k < SIDE * SIDE; ++k) {
            const Vec3 d = front::place_direction(upright, {(static_cast<Real>(k % SIDE) + Real(0.5)) / SIDE, (static_cast<Real>(k / SIDE) + Real(0.5)) / SIDE});
            for (std::size_t c = 0; c < below.size(); ++c) {
                below[c] += d.z < static_cast<Real>(c + 1) / 8 ? Real(1) / (SIDE * SIDE) : Real(0);
            }
            for (int t = 0; t < TURNS; ++t) {
                const Real turn = static_cast<Real>(t) * PI / 9;
                const Real answer = std::max(Real(0), std::cos(turn) * d.z + std::sin(turn) * d.x) / PI / front::place_density(d.z);
                mean[static_cast<std::size_t>(t)] += answer / (SIDE * SIDE);
                most[static_cast<std::size_t>(t)] = std::max(most[static_cast<std::size_t>(t)], answer);
            }
        }
        Real off = 0;
        for (std::size_t c = 0; c < below.size(); ++c) {
            const Real m = static_cast<Real>(c + 1) / 8;
            off = std::max(off, std::abs(below[c] - (m * m + m) / 2));
        }
        hold("the most that the share under a cosine is off", off, Real(2) / SIDE);
        for (int t = 0; t < TURNS; ++t) {
            const Real turn = static_cast<Real>(t) * PI / 9, over = (1 + std::cos(turn)) / 2;  // (what of its hemisphere the place's holds)
            std::printf("  a reader turned by %.0f degrees: ", double(turn * 180 / PI));
            hold("its even light is off", std::abs(mean[static_cast<std::size_t>(t)] - over), Real(2) / SIDE);
            hold("its largest answer", most[static_cast<std::size_t>(t)], 4);
        }
    }

    // 1 over the mean distance, over the hemisphere by the cosine, from a point of the floor to a rectangle `h` above it:
    // the integral of h^2 / (pi r^5).
    Real nearness_of(const Rectangle& r, Real h, Real x, Real z) {
        constexpr int SIDE = 256;
        const Real a = (r.x1 - r.x0) / SIDE, b = (r.z1 - r.z0) / SIDE;
        Real sum = 0;
        for (int k = 0; k < SIDE * SIDE; ++k) {
            const Real u = r.x0 + (static_cast<Real>(k % SIDE) + Real(0.5)) * a - x, v = r.z0 + (static_cast<Real>(k / SIDE) + Real(0.5)) * b - z;
            sum += h * h / PI * std::pow(u * u + v * v + h * h, Real(-2.5)) * a * b;
        }
        return sum;
    }
    // A floor under a panel so wide that each point is as far from what it sees as the others: how far its places may be
    // read, the reach times the mean distance, over how far they are. The events tell 1 over the distance right in the mean,
    // and a bound by others only makes it nearer, so the mean of this is 1 or more; held to its standard error. (Where the
    // distance varies the bound leaves so much room that a place read too far would not show.)
    void read_as_far_as_may_be() {
        constexpr Real REACH = 0.1;
        const Given scene(under_wide_panel(), {0, 1});
        std::vector<Real> places;
        scene.read(counts_of(16, 1, REACH), false, nullptr, &places);
        const CarryCamera& camera = scene.camera();
        const Real pixel = 2 * std::tan(camera.fov_x_degrees * PI / 360) / static_cast<Real>(camera.width);
        Real sum = 0, squares = 0;
        int taken = 0, least = 0;
        for (std::size_t k = 0; k + 5 < places.size(); k += 6) {
            const Vec3 at{places[k + 1], places[k + 2], places[k + 3]};
            const Real may = REACH / nearness_of(WIDE, 2, at.x, at.z);
            const Real over = may / places[k + 4];
            least += may <= counts_of(16, 1, REACH).least_pixels * pixel * length(at - camera.position) ? 1 : 0;
            sum += over;
            squares += over * over;
            ++taken;
        }
        const Real n = static_cast<Real>(taken), mean = sum / n;
        std::printf("a floor under a wide panel: how far a place may be read over how far it is, the mean of %d: %.3f\n", taken, double(mean));
        hold("places that the least number of pixels lets be read farther", static_cast<Real>(least), 0);
        hold("what the mean lacks of 1", std::max(Real(0), 1 - mean), STANDARD_ERRORS * std::sqrt(std::max(Real(0), squares / n - mean * mean) / (n - 1)));
    }

    // How far the read is off the closed form where every event of the floor is a place and reads itself alone: the root
    // mean square and the largest.
    std::array<Real, 2> error_of_places(const Given& scene, front::PlaceCounts counts, bool aimed) {
        // (A place is read half as far as the next pixel lies at the most.)
        counts.reach = Real(1e-6);
        counts.least_pixels = 0.5;
        front::PlaceReport report;
        Real squares = 0, most = 0;
        int taken = 0;
        for (const Given::Event& e : scene.read(counts, aimed, &report)) {
            if (std::abs(e.point.y) > Real(0.01)) {
                continue;
            }
            const Real off = e.value - ALBEDO * seen_of_panel(e.point.x, e.point.z);
            squares += off * off;
            most = std::max(most, std::abs(off));
            ++taken;
        }
        hold("  events that are no place of their own", static_cast<Real>(report.events - report.places), 0);
        failures += taken > 0 ? 0 : 1;
        return {std::sqrt(squares / static_cast<Real>(taken)), most};
    }

    // The mean distance of events in a row, one step apart: that of one whose neighbour, near or just too far to count,
    // touches another surface (the way of its line is 0).
    void touching() {
        constexpr int COUNT = 16, ROW = 41, MIDDLE = ROW / 2;
        std::printf("the mean distance of an event among %d in a row, all at the distance 2, one that touches another surface\n", COUNT);
        int wrong = 0;
        for (int which = 0; which < ROW; ++which) {
            std::vector<front::EventWay> row(ROW);
            for (int k = 0; k < ROW; ++k) {
                row[static_cast<std::size_t>(k)] = {{static_cast<Real>(k), 0, 0}, {0, 1, 0}, k == which ? std::numeric_limits<Real>::infinity() : Real(0.5), 1};
            }
            const Real h = front::mean_ways(row, COUNT, Real(0.9))[MIDDLE];
            // (Of 16 the farthest lies 8 off and does not count.)
            const Real right = std::abs(which - MIDDLE) < COUNT / 2 ? Real(0) : Real(2);
            wrong += std::abs(h - right) <= 8 * std::numeric_limits<Real>::epsilon() ? 0 : 1;
        }
        hold("rows with another mean than 0 where it counts, 2 where it does not", static_cast<Real>(wrong), 0);
    }

    void board(const Given& scene) {
        std::printf("a floor under a bright panel with a dark board between, at %d points\n", POINTS * POINTS);
        struct Way {
            const char* name;
            front::PlaceCounts counts;
            bool aimed;
        };
        for (const Way& w : {Way{"2048 directions, reach .05", counts_of(64, 1, 0.05), false}, Way{"128 directions, reach .05", counts_of(16, 1, 0.05), false}, Way{"128 directions, reach .4", counts_of(16, 1, 0.4), false}, Way{"128 directions in 4 parts, reach .4, and as many lines to patches", counts_of(16, 4, 0.4), true}}) {
            std::vector<Real> places;  // six numbers each: the pixel, the point, the radius, whether it is fine
            Real outside = 0, squares = 0, most = 0;
            int taken = 0;
            for (const Given::Event& e : scene.read(w.counts, w.aimed, nullptr, &places)) {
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
            // (The root mean square of an edge's error under M points of a lattice falls like M^(-3/4). A read is a mean
            // of places with weights that sum to one, so it adds nothing of its own to the largest that one of them has.)
            const int looks = w.counts.side * w.counts.side / 2 / w.counts.cosets;
            const std::array<Real, 2> own = error_of_places(scene, w.counts, w.aimed);
            hold("  every event its own place: the root mean square off the closed form", own[0], ALBEDO * std::pow(static_cast<Real>(looks), Real(-0.75)));
            hold("  the most that a point is outside the closed form at the places it reads", outside, own[1]);
        }
        parting("the floor", scene, 1, false);
        parting("the floor", scene, 4, false);
    }

    void scaling(const Given& one) {
        std::printf("the same a thousand times larger and smaller\n");
        const front::PlaceCounts counts = counts_of(16, 4, 0.4);
        front::PlaceReport first;
        const std::vector<Given::Event> plain = one.read(counts, true, &first);
        for (const Real scale : {Real(1000), Real(0.001)}) {
            const Given other(under_board(scale), {0, 0, 1});
            front::PlaceReport report;
            const std::vector<Given::Event> events = other.read(counts, true, &report);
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
        front::PlaceCounts counts = counts_of(16, 4, 0.4);
        front::PlaceReport with, without;
        const std::vector<Given::Event> few = scene.read(counts, true, &with);
        counts.by_cosine = false;
        const std::vector<Given::Event> all = scene.read(counts, true, &without);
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
        Real sum = 0, squares = 0, whole = 0;
        for (int k = 0; k < SHIFTS; ++k) {
            const front::PlaceCounts counts = counts_of(16, 4, 0.1, k);
            Real by_lines = 0, by_places = 0;
            scene.read(counts, true, nullptr, nullptr, k + 1, false, LINES, &by_lines);
            scene.read(counts, true, nullptr, nullptr, k + 1, true, LINES, &by_places);
            whole += by_lines / SHIFTS;
            sum += (by_places - by_lines) / SHIFTS;
            squares += (by_places - by_lines) * (by_places - by_lines) / SHIFTS;
        }
        const Real error = std::sqrt(std::max(Real(0), squares - sum * sum) / (SHIFTS - 1));
        std::printf("  the picture's mean by the events' lines %.5f, by the places more by %.2e, standard error %.2e\n", double(whole), double(sum), double(error));
        failures += error > 0 ? 0 : 1;
        hold("the difference", std::abs(sum), STANDARD_ERRORS * error);
    }

}  // namespace

int main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    furnace(Given(room(), {1, 1}));
    const Given one(under_board(1), {0, 0, 1});
    board(one);
    scaling(one);
    density();
    drawing();
    touching();
    read_as_far_as_may_be();
    slopes();
    by_cosine(Given(under_board(1, true), {0, 0, 1}));
    turned(Given(before_mirror(), {0, 0}));
    std::printf("%s\n", failures == 0 ? "all checks passed" : "CHECKS FAILED");
    return failures == 0 ? 0 : 1;
}
