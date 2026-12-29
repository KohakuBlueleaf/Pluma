// A pane of glass that takes next to nothing (docs/gaze.md 2): whatever the numbers of its lines, no more passes and
// turns than arrives, and none of what is turned is lost: what comes through is what passes and what the first events
// turn, less what the asset books as missed, which is next to nothing with one line a side. Of a pane that takes a
// tenth at every crossing less comes through, and never less than none. The same bounds for two rough metal sheets that
// see each other, where one line goes on for a whole lattice.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <utility>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/world.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/types.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, STREAMS = 16, MAX_EVENTS = 512;
    // The most of the light that may go round in the pane, near total reflection, until the count of events ends it.
    constexpr Real GOES_ROUND = 1e-3;
    // The most of what a pane turns that no line of it may find: 1 / (e 256) of an entry (docs/gaze.md 2).
    constexpr Real UNKNOWN = 1.5e-3;
    int failures = 0;

    // A box of glass, 1 x .02 x 1, in a region of its own.
    std::shared_ptr<const Scene> pane(Real colour) {
        auto s = std::make_shared<Scene>();
        s->name = "a pane";
        s->camera.width = s->camera.height = 1;
        Material glass;
        glass.rho = {colour, colour, colour};
        glass.gltf = true;
        glass.transmission = 1;
        glass.roughness = 0;
        glass.ior = Real(1.5);
        s->materials = {glass};
        const std::array<Vec3, 3> axis{Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}};
        const Vec3 half{Real(0.5), Real(0.01), Real(0.5)};
        for (int a = 0; a < 3; ++a) {
            for (const Real side : {Real(-1), Real(1)}) {
                Vec3 u = 2 * half[(a + 1) % 3] * axis[(a + 1) % 3], v = 2 * half[(a + 2) % 3] * axis[(a + 2) % 3];
                const Vec3 o = side * half[a] * axis[a] - Real(0.5) * (u + v);
                if (side < 0) {
                    std::swap(u, v);
                }
                for (const auto& p : {std::array<Vec3, 3>{o, o + u, o + u + v}, {o, o + u + v, o + v}}) {
                    Triangle t;
                    t.p = p;
                    t.material = 0;
                    t.two_sided = false;
                    t.mesh = 0;
                    s->triangles.push_back(t);
                }
            }
        }
        s->regions.push_back({"pane", {0, 0, 0}, axis, {Real(0.6), Real(0.05), Real(0.6)}});
        return s;
    }

    // Two level sheets of bright rough metal that see each other.
    std::shared_ptr<const Scene> sheets(Real colour) {
        auto s = std::make_shared<Scene>();
        s->name = "two sheets";
        s->camera.width = s->camera.height = 1;
        Material metal;
        metal.rho = {colour, colour, colour};
        metal.gltf = true;
        metal.metallic = 1;
        metal.roughness = Real(0.2);
        s->materials = {metal};
        for (const Real up : {Real(1), Real(-1)}) {
            Vec3 u{0, 0, 1}, v{1, 0, 0};
            const Vec3 o{Real(-0.5), Real(-0.15) * up, Real(-0.5)};
            if (up < 0) {
                std::swap(u, v);
            }
            for (const auto& p : {std::array<Vec3, 3>{o, o + u, o + u + v}, {o, o + u + v, o + v}}) {
                Triangle t;
                t.p = p;
                t.material = 0;
                t.two_sided = false;
                s->triangles.push_back(t);
            }
        }
        s->regions.push_back({"sheets", {0, 0, 0}, {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}},
                              {Real(0.6), Real(0.25), Real(0.6)}});
        return s;
    }

    Real sum(Colour c) { return c.x + c.y + c.z; }

    void hold(const std::shared_ptr<const Scene>& scene, int K, bool clear) {
        const UnifiedScene u = unified_scene(scene, N, K);
        const Carrier carrier({&u.cells[0]});
        Real largest = 0, least = 1, gap = 0, missed = 0;
        for (int stream = 0; stream < STREAMS; ++stream) {
            AssetStore store;
            FieldBuildCounts lines;
            lines.l_p = lines.l_d = 1;
            lines.max_events = MAX_EVENTS;
            lines.stream = static_cast<std::uint64_t>(stream);
            World world(carrier, lines, 1, store);
            const Asset& a = world.asset(0);  // (throws where an entry gives more than arrives)
            Real through = 0, passes = 0, turned = 0, all = 0;
            for (std::size_t j = 0; j < a.through_share.size(); ++j) {
                largest = std::max(largest, a.through_share[j]);
                least = std::min(least, a.through_share[j]);
                through += a.entries.out_measure[j] * a.through_share[j];
                all += a.entries.out_measure[j];
            }
            for (std::size_t i = 0; i < a.entries.in_measure.size(); ++i) {
                turned += a.entries.in_measure[i] * sum((*a.broad.first_rays)[i]) / 3;
            }
            for (std::size_t k = 0; k < a.through.vals.size(); ++k) {
                passes += a.entries.in_measure[static_cast<std::size_t>(a.through.cols[k])] * sum(a.through.vals[k]) / 3;
            }
            missed = std::max(missed, a.turned_missed);
            gap = std::max(gap, std::fabs(through - passes - (1 - a.turned_missed) * turned) / all);
        }
        const bool good = largest <= 1 + numerics().gaze_row_excess && least >= 0 &&
                          (!clear || (gap <= GOES_ROUND && missed <= UNKNOWN));
        failures += good ? 0 : 1;
        std::printf("%s of colour %.6f, K %d, %d streams: what comes through from %.6f to %.7f", scene->name.c_str(),
                    static_cast<double>(scene->materials[0].rho.x), K, STREAMS, static_cast<double>(least), static_cast<double>(largest));
        if (clear) {
            std::printf("; lost of what is turned %.2e of all, allowed %.2e; not found %.2e, allowed %.2e",
                        static_cast<double>(gap), static_cast<double>(GOES_ROUND), static_cast<double>(missed),
                        static_cast<double>(UNKNOWN));
        }
        std::printf("%s\n", good ? "" : "  FAILED");
    }
}  // namespace

int main() {
    // The largest colour a material may have.
    const Real clearest = std::nextafter(Real(1), Real(0));
    for (const int K : {2, 4}) {
        hold(pane(clearest), K, true);
        hold(pane(Real(0.9)), K, false);
        hold(sheets(Real(0.999)), K, false);
    }
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
