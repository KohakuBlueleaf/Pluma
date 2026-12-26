// Property: what groups of neighbouring camera events know of the lamps (docs/implementation/readers.md 7.1, "What
// neighbours know of a lamp") held against lines of sight. The camera's lines of a scene land, their events are put
// into groups, and each claim of a group and a lamp is asked by `lines` lines from events of the group to points the
// lamp proposes. A lamp that is claimed whole and has a line that is stopped, or claimed hidden and has one that is
// not, is a false claim; both counts are to be 0. Of the pairs nothing is claimed of it is printed how many had every
// line stopped, or none. The parts of the sky and a sun are held in the same way. With `tell=1` each line that
// contradicts a claim is printed. (SCENE*F is the scene F times as large.) Usage: known_lamps SCENE WIDTH HEIGHT
// [tile=8] [lines=64] [spent=16] [skyside=16] [tell=0]
#include <algorithm>
#include <array>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "../../../common/arguments.hpp"
#include "../../../common/entry.hpp"
#include "../../../common/read_keys.hpp"
#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/backend/read/ray_read.hpp"
#include "bolt/backend/read/camera/picture.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/named_scenes.hpp"

using namespace bolt;

namespace {

    struct Tally {
        long whole = 0, hidden = 0, part = 0, false_whole = 0, false_hidden = 0, part_open = 0, part_stopped = 0;
        void add(const Tally& o) {
            whole += o.whole;
            hidden += o.hidden;
            part += o.part;
            false_whole += o.false_whole;
            false_hidden += o.false_hidden;
            part_open += o.part_open;
            part_stopped += o.part_stopped;
        }
    };

    using Groups = std::vector<std::pair<const front::LampGroup*, std::vector<const front::Landed*>>>;

    void print(const char* what, const Tally& sum, int lines) {
        std::printf("%s: claims held against %d lines: whole %ld, false %ld; hidden %ld, false %ld; nothing claimed of "
                    "%ld: every "
                    "line open in %ld, stopped in %ld\n",
                    what, lines, sum.whole, sum.false_whole, sum.hidden, sum.false_hidden, sum.part, sum.part_open,
                    sum.part_stopped);
    }

    // `claim`: 1 whole, 0 hidden, -1 none. `point` gives the target in the world for two numbers.
    template <class Point>
    void hold(const Carrier& carrier, const front::LampGroup& group, const std::vector<const front::Landed*>& events,
              int claim, int source, int lines, std::uint64_t name, bool tell, const Point& point, Tally* own) {
        long open = 0, stopped = 0;
        for (int l = 0; l < lines; ++l) {
            const front::Landed& from = *events[static_cast<std::size_t>(l) % events.size()];
            const std::uint64_t key = mix64(from.key ^ mix64(name));
            const Vec3 to = point(from.point, Vec2{keyed_uniform(1, static_cast<std::uint64_t>(l), key, 0),
                                                   keyed_uniform(1, static_cast<std::uint64_t>(l), key, 1)});
            const Vec3 d = normalize(to - from.point);
            // (A direction no higher above the plane than the rounding sends nothing.)
            if (!(dot(group.normal, d) > numerics().shaft_touch)) {
                continue;
            }
            const bool passes = general_transmittance(carrier, from.cell, from.point, to, source, key).x > 0;
            (passes ? open : stopped) += 1;
            if (tell && ((claim == 1 && !passes) || (claim == 0 && passes))) {
#pragma omp critical
                std::printf(
                    "%s falsely: %llu, event of cell %d triangle %llu at %.9g %.9g %.9g, normal %.9g %.9g %.9g, to "
                    "%.9g %.9g %.9g\n",
                    claim == 1 ? "whole" : "hidden", static_cast<unsigned long long>(name), from.cell,
                    static_cast<unsigned long long>(from.answer.visibility.key), static_cast<double>(from.point.x),
                    static_cast<double>(from.point.y), static_cast<double>(from.point.z),
                    static_cast<double>(group.normal.x), static_cast<double>(group.normal.y),
                    static_cast<double>(group.normal.z), static_cast<double>(d.x), static_cast<double>(d.y),
                    static_cast<double>(d.z));
            }
        }
        if (open + stopped == 0) {
            return;
        }
        if (claim == 1) {
            ++own->whole;
            own->false_whole += stopped > 0 ? 1 : 0;
        } else if (claim == 0) {
            ++own->hidden;
            own->false_hidden += open > 0 ? 1 : 0;
        } else {
            ++own->part;
            own->part_open += stopped == 0 ? 1 : 0;
            own->part_stopped += open == 0 ? 1 : 0;
        }
    }

    Tally hold_sky(const Carrier& carrier, const front::KnownSky& sky, const Groups& groups, int lines, bool tell) {
        const UnifiedCell& cell = carrier.cell(sky.source());
        Tally sum;
#pragma omp parallel
        {
            Tally own;
            std::vector<int> claims;
#pragma omp for schedule(dynamic, 16)
            for (std::size_t g = 0; g < groups.size(); ++g) {
                // (Of a group that was not asked nothing is claimed.)
                claims.assign(sky.parts().share.size(), groups[g].first->sky.asked ? 0 : -1);
                const auto name_parts = [&](int square, int claim) {
                    const front::KnownSky::Square& s = sky.square(square);
                    for (int r = s.rows[0]; r < s.rows[1]; ++r) {
                        for (int c = s.columns[0]; c < s.columns[1]; ++c) {
                            claims[static_cast<std::size_t>(r * sky.parts().columns + c)] = claim;
                        }
                    }
                };
                for (const int k : groups[g].first->sky.whole) {
                    name_parts(k, 1);
                }
                for (const int k : groups[g].first->sky.open) {
                    name_parts(k, -1);
                }
                for (std::size_t k = 0; k < claims.size(); ++k) {
                    if (sky.parts().share[k] > 0) {
                        hold(
                            carrier, *groups[g].first, groups[g].second, claims[k], sky.source(), lines, k, tell,
                            [&](Vec3 x, Vec2 u) {
                                return cell.placement.to_world(
                                    sky.parts().toward(cell.placement.to_local(x), static_cast<int>(k), u).point);
                            },
                            &own);
                    }
                }
            }
#pragma omp critical
            sum.add(own);
        }
        return sum;
    }

    Tally hold_sun(const Carrier& carrier, const front::KnownSky& sky, const Groups& groups, int lines, bool tell) {
        using Sun = front::SkyOfGroup::Sun;
        const UnifiedCell& cell = carrier.cell(sky.sun());
        const auto& toward = cell.source.toward_rays ? cell.source.toward_rays : cell.source.toward;
        Tally sum;
#pragma omp parallel
        {
            Tally own;
#pragma omp for schedule(dynamic, 16)
            for (std::size_t g = 0; g < groups.size(); ++g) {
                const Sun s = groups[g].first->sky.sun;
                hold(
                    carrier, *groups[g].first, groups[g].second,
                    s == Sun::WHOLE    ? 1
                    : s == Sun::HIDDEN ? 0
                                       : -1,
                    sky.sun(), lines, std::uint64_t{1} << 40, tell,
                    [&](Vec3 x, Vec2 u) {
                        return cell.placement.to_world(toward(cell.placement.to_local(x), u).point);
                    },
                    &own);
            }
#pragma omp critical
            sum.add(own);
        }
        return sum;
    }

    int program_main(int argc, char** argv) {
        numerics_from_args(argc, argv);
        setup::Arguments taken;
        if (!setup::take_arguments(argc, argv,
                                   {"SCENE WIDTH HEIGHT [tile=8] [lines=64] [spent=16] [skyside=16] [tell=0]",
                                    3,
                                    {"tile", "lines", "spent", "skyside", "tell"}},
                                   &taken) ||
            taken.positional.size() != 3) {
            return 2;
        }
        const auto number = [&](const char* name, long otherwise) {
            long n = otherwise;
            if (taken.keys.count(name) > 0 && !setup::parse_integer(taken.keys.at(name), &n)) {
                throw std::invalid_argument(std::string(name) + " is a whole number");
            }
            return n;
        };
        const int width = std::stoi(taken.positional[1]), height = std::stoi(taken.positional[2]);
        const bool tell = number("tell", 0) != 0;
        const int tile = static_cast<int>(number("tile", 8)), lines = static_cast<int>(number("lines", 64));
        const auto scene = std::make_shared<const Scene>(load_scene(taken.positional[0], width, height));
        const UnifiedScene unified = unified_scene(scene, 2, 2);
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : unified.cells) {
            cells.push_back(&c);
        }
        const Carrier carrier(cells);
        // The lines land.
        LookupPicture picture = blank_picture(width, height, 1, 1);
        const CameraLines camera(carrier, unified.camera, 1, PencilMode::RASTER, picture.map, picture.map_counts);
        ReadOptions options;
        options.gather = GatherMode::SPLIT;
        options.max_events = 16;
        options.max_steps = 4096;
        const LightMaps no_maps(carrier, {}, true, 0, options.direct);
        front::WorldInputs inputs;
        inputs.maps = &no_maps;
        const front::World world(carrier, inputs, options);
        constexpr int BLOCK = 64;
        const int pixels = width * height, blocks = (pixels + BLOCK - 1) / BLOCK;
        std::vector<front::Landing> landings(static_cast<std::size_t>(blocks));
#pragma omp parallel for schedule(dynamic, 1)
        for (int b = 0; b < blocks; ++b) {
            RayCounts counts;
            land_pixels(world, camera, b * BLOCK, std::min(pixels, (b + 1) * BLOCK), picture,
                        landings[static_cast<std::size_t>(b)], counts);
        }
        front::KnownLamps known(carrier, nullptr, tile, static_cast<int>(number("spent", 16)),
                                static_cast<int>(number("skyside", 16)), 16);
        known.learn(landings, width, 1, BLOCK, nullptr);
        std::printf("%s", known.report().c_str());
        // Each group's events.
        std::map<const front::LampGroup*, std::vector<const front::Landed*>> of;
        for (const front::Landing& landing : landings) {
            for (const front::Landed& at : landing.events) {
                if (at.group != nullptr) {
                    of[at.group].push_back(&at);
                }
            }
        }
        const std::vector<std::pair<const front::LampGroup*, std::vector<const front::Landed*>>> groups(of.begin(),
                                                                                                        of.end());
        std::vector<int> lamps;
        for (int c = 0; c < carrier.count(); ++c) {
            if (known.governs(c)) {
                lamps.push_back(c);
            }
        }
        Tally sum;
#pragma omp parallel
        {
            Tally own;
#pragma omp for schedule(dynamic, 16)
            for (std::size_t g = 0; g < groups.size(); ++g) {
                const front::LampGroup& group = *groups[g].first;
                // (Of a branch that was left closed nothing is claimed.)
                std::vector<std::pair<Vec3, Vec3>> closed;
                for (const front::LampGroup::Rest& r : group.rest) {
                    if (r.cell < 0) {
                        const SourceIndex::Branch b = known.index().branch(r.node);
                        closed.push_back({b.lo, b.hi});
                    }
                }
                for (const int lamp : lamps) {
                    const UnifiedCell& cell = carrier.cell(lamp);
                    const bool whole = std::any_of(group.whole.begin(), group.whole.end(),
                                                   [&](const auto& w) { return w.cell == lamp; });
                    const Vec3 at = cell.placement.to_world(
                        cell.geometry.faces.front().point(cell.geometry.faces.front().polygon.front()));
                    const bool part = std::any_of(group.rest.begin(), group.rest.end(),
                                                  [&](const auto& r) { return r.cell == lamp; }) ||
                                      std::any_of(closed.begin(), closed.end(), [&](const auto& b) {
                                          return at.x >= b.first.x && at.y >= b.first.y && at.z >= b.first.z &&
                                                 at.x <= b.second.x && at.y <= b.second.y && at.z <= b.second.z;
                                      });
                    long open = 0, stopped = 0;
                    for (int l = 0; l < lines; ++l) {
                        const front::Landed& from =
                            *groups[g].second[static_cast<std::size_t>(l) % groups[g].second.size()];
                        const std::uint64_t key = mix64(from.key ^ mix64(static_cast<std::uint64_t>(lamp)));
                        const auto u = [&](std::uint64_t k) {
                            return keyed_uniform(1, static_cast<std::uint64_t>(l), key, k);
                        };
                        const SourceToward t = cell.source.toward(cell.placement.to_local(from.point), {u(0), u(1)});
                        const Vec3 to = cell.placement.to_world(t.point);
                        // (A point no farther in front of the plane than the rounding sends nothing.)
                        const Real touch = front::Blockers::touch(std::array{from.point, to});
                        if (!(t.density > 0) || !(dot(group.normal, to - from.point) > touch) ||
                            !(dot(cell.placement.to_world_direction(t.normal), from.point - to) > touch)) {
                            continue;
                        }
                        const Colour T = general_transmittance(carrier, from.cell, from.point, to, lamp, key);
                        (T.x > 0 ? open : stopped) += 1;
                        if (tell && ((whole && !(T.x > 0)) || (!whole && !part && T.x > 0))) {
#pragma omp critical
                            std::printf("%s falsely: lamp %d, event of cell %d triangle %llu at %.9g %.9g %.9g, normal "
                                        "%.9g %.9g %.9g, to "
                                        "%.9g %.9g %.9g\n",
                                        whole ? "whole" : "hidden", lamp, from.cell,
                                        static_cast<unsigned long long>(from.answer.visibility.key),
                                        static_cast<double>(from.point.x), static_cast<double>(from.point.y),
                                        static_cast<double>(from.point.z), static_cast<double>(group.normal.x),
                                        static_cast<double>(group.normal.y), static_cast<double>(group.normal.z),
                                        static_cast<double>(to.x), static_cast<double>(to.y),
                                        static_cast<double>(to.z));
                        }
                    }
                    if (open + stopped == 0) {
                        continue;  // the lamp is turned away
                    }
                    if (whole) {
                        ++own.whole;
                        own.false_whole += stopped > 0 ? 1 : 0;
                    } else if (part) {
                        ++own.part;
                        own.part_open += stopped == 0 ? 1 : 0;
                        own.part_stopped += open == 0 ? 1 : 0;
                    } else {
                        ++own.hidden;
                        own.false_hidden += open > 0 ? 1 : 0;
                    }
                }
            }
#pragma omp critical
            sum.add(own);
        }
        print("lamps", sum, lines);
        if (known.sky() != nullptr && known.sky()->source() >= 0) {
            print("the sky's parts", hold_sky(carrier, *known.sky(), groups, lines, tell), lines);
        }
        if (known.sky() != nullptr && known.sky()->sun() >= 0) {
            print("the sun", hold_sun(carrier, *known.sky(), groups, lines, tell), lines);
        }
        return 0;
    }

}  // namespace

int main(int argc, char** argv) {
    return setup::run_program(program_main, argc, argv);
}
