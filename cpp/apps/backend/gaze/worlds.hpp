// The worlds the gaze is asked about, and what is done to them (docs/gaze.md 9, items 4 and 5): the cells of a
// hand-made case or of a scene by name, the same with unrelated closed rooms added, the same with a cell or the camera
// moved; and the light of a solve as plain numbers, so that two runs can be compared to the bit. Header only.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "both_solves.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/named_scenes.hpp"
#include "truth_cases.hpp"

namespace bolt::truth {

    struct WorldCells {
        std::vector<UnifiedCell> cells;
        std::vector<std::string> names;
        CarryCamera camera;
    };

    // The cells by name: a case of truth_cases.hpp, or a scene cut by the front end.
    inline WorldCells world_by_name(const std::string& name, const CaseCounts& k, int rooms, int width, int height) {
        const std::vector<std::string> cases = case_names();
        WorldCells w;
        if (std::find(cases.begin(), cases.end(), name) != cases.end()) {
            TruthCase c = make_case(name, k, rooms);
            w = {std::move(c.cells), std::move(c.names), c.camera};
            w.camera.width = width;
            w.camera.height = height;
            return w;
        }
        const auto scene = std::make_shared<const Scene>(load_scene(name, width, height));
        UnifiedScene unified = unified_scene(scene, k.n, k.K);
        w.cells = std::move(unified.cells);
        w.camera = unified.camera;
        for (const auto& r : scene->regions) {
            w.names.push_back(r.name);
        }
        w.names.resize(w.cells.size(), "empty space");
        return w;
    }

    inline void bounds_of(const std::vector<UnifiedCell>& cells, Vec3* lo, Vec3* hi) {
        *lo = {EVERYWHERE, EVERYWHERE, EVERYWHERE};
        *hi = {-EVERYWHERE, -EVERYWHERE, -EVERYWHERE};
        for (const UnifiedCell& cell : cells) {
            for (const FaceGeometry& f : cell.geometry.faces) {
                for (const Vec2 v : f.polygon) {
                    const Vec3 p = cell.placement.to_world(f.point(v));
                    *lo = {std::min(lo->x, p.x), std::min(lo->y, p.y), std::min(lo->z, p.z)};
                    *hi = {std::max(hi->x, p.x), std::max(hi->y, p.y), std::max(hi->z, p.z)};
                }
            }
        }
    }

    // Closed rooms, their walls of radiance `bright` inside and black outside (six cells each), until the world has
    // `times` its cells: `place` "behind" sets the first against the outer side x+ and the rest behind it, "beside" the
    // same a room's width away, "far" a hundred times the world's size away. No light leaves them. The world must be
    // closed itself, or the rooms stand in what was open.
    inline WorldCells grown(WorldCells w, const CaseCounts& k, const std::string& place, int times, Real bright) {
        Vec3 lo, hi;
        bounds_of(w.cells, &lo, &hi);
        const Vec3 size = hi - lo;
        const Real side = std::max({size.x, size.y, size.z}) / 4.0, wall = case_parts::T;
        const Real away = place == "behind"   ? Real(0.0)
                          : place == "beside" ? side
                          : place == "far"    ? 400.0 * side
                                              : Real(-1.0);
        if (away < 0.0) {
            throw std::invalid_argument("the added rooms stand behind, beside or far");
        }
        const int added = ((times - 1) * static_cast<int>(w.cells.size()) + 5) / 6;
        TruthCase holder;
        // In rows of four by four across x, layer behind layer.
        for (int i = 0; i < added; ++i) {
            const Real pitch = side + 2.0 * wall;
            const Vec3 at{hi.x + away + wall + pitch * static_cast<Real>(i / 16),
                          lo.y + wall + pitch * static_cast<Real>(i % 4),
                          lo.z + wall + pitch * static_cast<Real>(i / 4 % 4)};
            case_parts::room(holder, "added " + std::to_string(i), k, at, at + Vec3{side, side, side},
                             case_parts::grey(0.5), case_parts::grey(bright));
        }
        for (std::size_t c = 0; c < holder.cells.size(); ++c) {
            w.cells.push_back(std::move(holder.cells[c]));
            w.names.push_back(holder.names[c]);
        }
        return w;
    }

    // `what` is "camera" or a cell's name (the first of that name), set over by `shift`.
    inline WorldCells moved(WorldCells w, const std::string& what, Vec3 shift) {
        if (what == "camera") {
            w.camera.position = w.camera.position + shift;
            return w;
        }
        const auto found = std::find(w.names.begin(), w.names.end(), what);
        if (found == w.names.end()) {
            throw std::invalid_argument("no cell of the name " + what);
        }
        Placement& p = w.cells[static_cast<std::size_t>(found - w.names.begin())].placement;
        p.origin = p.origin + shift;
        return w;
    }

    // The light that leaves every cell with an answer, by cell and out-entry.
    struct LightDump {
        std::vector<int> cell, count;
        std::vector<Colour> leaving;
    };

    inline LightDump dump_of(Solved& s) {
        LightDump d;
        for (int c = 0; c < s.carrier().count(); ++c) {
            if (!s.carrier().cell(c).geometry.has_region() || !s.known(c)) {
                continue;
            }
            const int outs = s.entries(c).out_count();
            d.cell.push_back(c);
            d.count.push_back(outs);
            for (int o = 0; o < outs; ++o) {
                d.leaving.push_back(s.leaving(c, o));
            }
        }
        return d;
    }

    inline bool same_bits(const Colour& a, const Colour& b) {
        return std::memcmp(&a, &b, sizeof(Colour)) == 0;
    }

}  // namespace bolt::truth
