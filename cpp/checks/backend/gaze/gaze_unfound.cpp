// The light no line of a read finds, as a frame of the gaze gives it (docs/gaze.md 11): a slanting sun without a width, an
// upright mirror and a floor. What the mirror sends to the floor, by patch and by the place it comes from, against the
// closed form; the same of a mirror smaller than what one line of the sun stands for, in the mean over streams; and what
// the frame's own lines brought of it. A cell where no camera line has an event is given none. And the places that an
// event draws of a patch that has many.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, K = 4, FLOOR = 0, MIRROR = 1, STREAMS = 2048;
    constexpr Real SUN = 3, SHINE = 0.9, SIDE = 6, STANDARD_ERRORS = 4;
    const Vec3 DOWN{0.6, -0.8, 0};

    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-76s %.6g  expected %.6g  allowed %.1e%s\n", what.c_str(), double(got), double(expected), double(allowed),
                    good ? "" : "  FAILED");
        std::fflush(stdout);
    }

    void sheet(Scene* s, Vec3 at, Vec3 a, Vec3 b, int material) {
        const Vec3 p[4] = {at, at + a, at + a + b, at + b};
        for (const auto& k : {std::array<int, 3>{0, 1, 2}, {0, 2, 3}}) {
            Triangle t;
            t.material = material;
            t.two_sided = true;
            t.p = {p[k[0]], p[k[1]], p[k[2]]};
            s->triangles.push_back(t);
        }
    }

    // The floor [0, 6] x [-3, 3]; the mirror in the plane x = 6 from `low` up, `high` high and `wide` wide.
    struct World1 {
        UnifiedScene unified;
        std::unique_ptr<Carrier> carrier;
        std::unique_ptr<World> world;

        World1(AssetStore& store, bool metal, Real low, Real high, Real wide) {
            auto scene = std::make_shared<Scene>();
            scene->name = "a floor and a mirror";
            scene->camera.width = scene->camera.height = 1;
            scene->materials.resize(2);
            scene->materials[0].rho = {0.5, 0.5, 0.5};
            if (metal) {
                scene->materials[0].gltf = true;
                scene->materials[0].metallic = 1;
                scene->materials[0].roughness = 0.3;
            }
            scene->materials[1].mirror = true;
            scene->materials[1].rho = {SHINE, SHINE, SHINE};
            const Real half = SIDE / 2;
            const auto region = [&](const char* name, Vec3 lo, Vec3 hi) {
                scene->regions.push_back({name, Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)});
            };
            region("floor", {0, -0.5, -half}, {SIDE, 0.1, half});
            region("mirror", {5.9, 0.2, -half}, {6.5, 2.7, half});
            sheet(scene.get(), {0, 0, -half}, {0, 0, SIDE}, {SIDE, 0, 0}, 0);
            sheet(scene.get(), {SIDE, low, -wide / 2}, {0, 0, wide}, {0, high, 0}, 1);
            scene->directionals.push_back({DOWN, {SUN, SUN, SUN}, 0});
            unified = unified_scene(scene, N, K, {}, {});
            std::vector<const UnifiedCell*> cells;
            for (const UnifiedCell& c : unified.cells) {
                cells.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(cells);
            world = std::make_unique<World>(*carrier, FieldBuildCounts{4, 4, 16, 1}, 1, store);
        }
    };

    struct Found {
        std::unique_ptr<Unfound> light;
        // Of the floor: what arrives by the record, and what the frame's lines brought of this class.
        Real by_record = 0, by_lines = 0;
        long lines = 0, beams = 0;
    };

    // A frame in which everything of `cells` is wanted, no face is asked, and a camera line has its event on `seen`.
    gaze::Frame solved(World& world, const std::vector<int>& cells, int stream, Real line_price, int seen) {
        GazeCounts g;
        g.line_price = line_price;
        g.source_price = 0.01;
        g.look_side = 8;
        g.look_points = 2;
        g.lamp_share = 0.25;
        g.line_steps = 64;
        g.max_tries = 64;
        g.branch_target = 1e-3;
        g.max_waves = 1000;
        g.stream = static_cast<std::uint64_t>(stream);
        g.history = true;
        g.unfound_directions = 256;
        gaze::Frame frame;
        frame.history = true;
        frame.unfound_directions = g.unfound_directions;
        frame.region.seen.insert(seen);
        for (const int c : cells) {
            const Asset& a = world.asset(c);
            frame.region.cells.push_back(c);
            frame.region.joined[c] = 0;
            CellDemand& d = frame.region.demand[c];
            d.in.assign(a.entries.in_ref.size(), {1, 1, 1});
            d.out.assign(a.entries.out_ref.size(), {1, 1, 1});
            d.through = d.out;
            d.sets = a.emitted_private;
            for (std::vector<Colour>& set : d.sets) {
                std::fill(set.begin(), set.end(), Colour{1, 1, 1});
            }
        }
        frame.sources = find_sources(world, frame.region, g);
        frame.light = drive(world, frame.region, frame.sources, g);
        return frame;
    }

    Found frame_of(World1& w, int stream, Real line_price, int seen) {
        World& world = *w.world;
        const gaze::Frame frame = solved(world, {FLOOR, MIRROR}, stream, line_price, seen);
        const Handed handed = hand_to_read(world, frame);
        const Carrier read({&handed.bound[FLOOR], &handed.bound[MIRROR], &w.unified.cells.back()});
        Found out;
        out.light = gaze::unfound_light(read, handed, frame);
        out.lines = frame.sources.lines;
        out.beams = std::count_if(frame.sources.unfound.begin(), frame.sources.unfound.end(), [](const UnfoundLanding& l) { return l.lines == 4; });
        if (out.light) {
            const auto& products = out.light->field.products.at(FLOOR);
            const auto arrival = products.find("arrival_field");
            const Real patch = arrival == products.end() ? 0 : SIDE * SIDE / static_cast<Real>(arrival->second.size() / 2);
            for (std::size_t a = 0; arrival != products.end() && a < arrival->second.size(); ++a) {
                out.by_record += patch * arrival->second[a].x;
            }
        }
        const auto brought = arrived(world, frame);
        for (const std::vector<Colour>& set : brought.at(FLOOR).incident[UNFOUND]) {
            for (const Colour& c : set) {
                out.by_lines += c.x;
            }
        }
        return out;
    }

    // What the mirror sends down: the light across it, all of which meets the floor.
    Real sent(Real high, Real wide) {
        return SHINE * SUN * std::abs(DOWN.x) * high * wide;
    }

    void a_wall() {
        AssetStore store;
        World1 w(store, false, 0.2, 2, SIDE);
        const Found f = frame_of(w, 1, 0.1, FLOOR);
        // A tile of the sun that lies on the mirror whole is laid as a beam, one at its edge where its line landed.
        hold("an upright mirror: what it sends to the floor, by the record", f.by_record, sent(2, SIDE), 0.01 * sent(2, SIDE));
        hold("  the same by the frame's own lines", f.by_lines, sent(2, SIDE), 0.01 * sent(2, SIDE));
        const Found none = frame_of(w, 1, 0.1, MIRROR);
        hold("  on a floor no camera line meets", none.by_record, 0, 0);
    }

    void a_small_mirror() {
        constexpr Real SMALL = 0.4;
        AssetStore store;
        World1 w(store, false, 1, SMALL, SMALL);
        Real sum = 0, squares = 0, lines = 0, most = 0;
        for (int k = 1; k <= STREAMS; ++k) {
            const Found f = frame_of(w, k, 3, FLOOR);
            sum += f.by_record / STREAMS;
            squares += f.by_record * f.by_record / STREAMS;
            lines += f.by_lines / STREAMS;
            most = std::max(most, static_cast<Real>(f.lines));
        }
        const Real error = std::sqrt(std::max<Real>(0, squares - sum * sum) / (STREAMS - 1));
        std::printf("a mirror of .4 x .4 and at most %.0f lines of the sun:\n", double(most));
        hold("  what it sends to the floor, by the record, in the mean", sum, sent(SMALL, SMALL), STANDARD_ERRORS * error);
        hold("  it is found now and then alone: the error of the mean is not 0", error > 0 ? 1 : 0, 1, 0);
        std::printf("  the same by the frame's own lines: %.6g\n", double(lines));
    }

    // On rough metal, whose sides are held by direction squares: the sun in the mirror is one place of a patch, and with it
    // the light across its beam. (What the floor's lobe sends by the mirror to the floor again comes from places near by.)
    void by_place() {
        AssetStore store;
        World1 w(store, true, 0.2, 2, SIDE);
        const Found f = frame_of(w, 1, 0.1, FLOOR);
        // The same scene loaded again beside the assets that were kept: its own cells have made nothing yet.
        World1 again(store, true, 0.2, 2, SIDE);
        const Found g = frame_of(again, 1, 0.1, FLOOR);
        hold("a floor of rough metal: there is light laid as beams", f.beams > 0 ? 1 : 0, 1, 0);
        hold("  beams of the scene loaded again with the assets kept", g.beams, f.beams, 0);
        // The floor not in the solve, its asset asked for: a line of the read has its event on a patch of it all the same.
        World1 beside(store, true, 0.2, 2, SIDE);
        beside.world->asset(FLOOR);
        const Handed handed = hand_to_read(*beside.world, solved(*beside.world, {MIRROR}, 1, 0.1, MIRROR));
        Line down;
        down.start = Line::Start::INSIDE;
        down.carries = Line::Carries::RADIANCE;
        down.direction = {0, -1, 0};
        down.origin = {0.1, 0.25, 0.1};  // from the middle of its region
        struct Nothing : Receiver {
            void add(const Unknown&, Colour) override {}
        } row;
        Real area = 0;
        for (const auto& [c, cell] : handed.passed) {
            area += c == FLOOR ? cell.rays.answer(down, row).patch_area : Real(0);
        }
        hold("  a floor out of the solve whose asset was kept: the patch a line of the read meets", area, SIDE * SIDE / (N * N), 0.01);
        const Vec3 toward{DOWN.x, -DOWN.y, 0};
        Real off = 0, most = 0, all = 0;
        const std::vector<int> first = f.light ? f.light->arrivals.first.at(FLOOR) : std::vector<int>{};
        for (std::size_t p = 0; p + 1 < first.size(); ++p) {
            std::vector<Vec3> suns;
            for (auto k = static_cast<std::size_t>(first[p]); k < static_cast<std::size_t>(first[p + 1]); ++k) {
                const ArrivalPlace& place = f.light->arrivals.places[k];
                if (place.far) {
                    if (std::none_of(suns.begin(), suns.end(), [&](Vec3 d) { return dot(d, place.from) >= 1 - numerics().check_two_level; })) {
                        suns.push_back(place.from);
                    }
                    off = std::max(off, 1 - dot(place.from, toward));
                    // The mean over a patch, a square of a bin's side.
                    all += f.light->strength[k].x * std::abs(DOWN.y) * SIDE * SIDE / (N * N);
                }
            }
            most = std::max(most, static_cast<Real>(suns.size()));
        }
        hold("  the most suns a patch has in the mirror", most, 1, 0);
        hold("  1 - cos of the angle to where the mirror shows the sun, at the most", off, 0, numerics().check_two_level);
        hold("  the light of these places on the floor", all, sent(2, SIDE), 0.01 * sent(2, SIDE));
    }

    // A patch of 60 places, of which an event takes 16 at most: the light toward it by a response that differs from place
    // to place, in the mean over the event's number; and of a patch that has no more than that, every one, once.
    void drawn_places() {
        constexpr int PLACES = 60, MOST = 16, NUMBERS = 4000;
        ArrivalPlaces patch;
        std::vector<Real> strength;
        Real all = 0;
        for (int k = 0; k < PLACES; ++k) {
            strength.push_back(k % 7 == 0 ? Real(0) : static_cast<Real>((k * 37) % 11 + 1));
            all += strength.back();
        }
        Real sum = 0, expected = 0;
        const auto response = [](int k) { return 1 + std::sin(static_cast<Real>(k)); };
        for (int k = 0; k < PLACES; ++k) {
            sum += strength[static_cast<std::size_t>(k)];
            patch.up_to.push_back(k + 1 < PLACES ? sum / all : 1);
            expected += strength[static_cast<std::size_t>(k)] * response(k);
        }
        Real mean = 0;
        long most = 0;
        for (int n = 0; n < NUMBERS; ++n) {
            long taken = 0;
            patch.take(0, PLACES, MOST, (static_cast<Real>(n) + Real(0.5)) / NUMBERS, [&](int k, Real factor) {
                mean += factor * strength[static_cast<std::size_t>(k)] * response(k) / NUMBERS;
                ++taken;
            });
            most = std::max(most, taken);
        }
        // (The number runs over a lattice: a border between two places falls inside one of its steps.)
        hold("60 places, 16 drawn: the light toward the event, over all of it", mean / expected, 1, Real(4) / NUMBERS);
        hold("  the most places taken are no more than 16", most <= MOST ? 1 : 0, 1, 0);
        Real once = 0;
        const bool drawn = patch.take(0, MOST, MOST, Real(0.3), [&](int, Real factor) { once += factor; });
        hold("16 places: each once, none drawn", drawn ? 0 : once, MOST, 0);
    }
}  // namespace

int main() {
    drawn_places();
    a_wall();
    a_small_mirror();
    by_place();
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
