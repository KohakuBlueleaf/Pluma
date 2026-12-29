// What the gaze's programs start from: the unified cells of a hand-written arrangement or of a scene.
#pragma once

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "bolt/backend/carry/camera.hpp"
#include "bolt/frontend/handmade/arrangements.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/named_scenes.hpp"

namespace bolt::setup {

    // The hand-written arrangements' names (arrangements.hpp).
    inline const std::vector<std::string>& arrangement_names() {
        static const std::vector<std::string> names{
            "room",       "mirror_wall",  "room_rays_only", "room_field_only",  "room_point", "room_env",
            "room_glass", "room_glossy",  "room_fog",       "room_product",     "room_moved", "room_zero_field",
            "room_twice", "room_gallery", "slab_point",     "room_mixed_gives", "slab_env"};
        return names;
    }

    struct GazeScene {
        std::vector<UnifiedCell> cells;
        std::vector<std::string> names;
        CarryCamera camera;
        std::vector<const UnifiedCell*> pointers() const {
            std::vector<const UnifiedCell*> p;
            for (const UnifiedCell& c : cells) {
                p.push_back(&c);
            }
            return p;
        }
    };

    // The squares a side of the raster of the faces' cuts, in the programs that take no key for it.
    constexpr int CUT_SIDE = 24;

    // `width` and `height`: the picture the camera is made for (the gaze reads the ratio of the two only).
    inline GazeScene gaze_scene(const std::string& name, int n, int K, const FieldBuildCounts& builder, int width = 16,
                                int height = 16) {
        GazeScene out;
        const std::vector<std::string>& hand = arrangement_names();
        if (std::find(hand.begin(), hand.end(), name) != hand.end()) {
            ArrangementCounts counts;
            counts.n = n;
            counts.K = K;
            counts.passage = builder;
            Arrangement a = make_arrangement(name, width, height, counts);
            out.camera = a.camera;
            for (HandmadeCell& h : a.cells) {
                out.cells.push_back(std::move(h.cell));
                out.names.push_back("cell");
            }
            return out;
        }
        const auto scene = std::make_shared<const Scene>(load_scene(name, width, height));
        UnifiedScene u = unified_scene(scene, n, K);
        out.cells = std::move(u.cells);
        out.camera = u.camera;
        for (const Region& r : scene->regions) {
            out.names.push_back(r.name);
        }
        out.names.push_back("empty space");
        return out;
    }

}  // namespace bolt::setup
