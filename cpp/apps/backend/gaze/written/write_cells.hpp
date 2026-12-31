// A folder with the cells of a scene and what a frame asked them (docs/implementation/cell_files.md): what another
// program needs to answer the same questions by itself.
#pragma once

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "asked.hpp"
#include "asked_files.hpp"
#include "asset_files.hpp"
#include "cell_files.hpp"
#include "formula_files.hpp"
#include "frame_files.hpp"
#include "read_files.hpp"
#include "sky_files.hpp"

namespace bolt::written {

    struct Given {
        const Scene& scene;
        // The cells as the frame had them, the regions' first.
        const std::vector<UnifiedCell>& cells;
        std::size_t regions = 0;
        CarryCamera camera;
        // Every so-many-th pixel's line is followed through the world; so many cells are taken as tables.
        int pixel_step = 1, tables = 0;
        FieldBuildCounts builder;
        // Where the formula cells leave what their tables are made of.
        std::shared_ptr<FormulaTables> formula;
        // The frame, and the counts it was made with.
        const gaze::Frame& frame;
        const gaze::GazeCounts& counts;
        // What the Flight read did, or null.
        const fused::KeptRead* read = nullptr;
    };

    // The region whose cell an asset was made from: where cells share one, its patches are those of that cell.
    inline std::size_t maker_of(const gaze::Asset& asset, const std::vector<UnifiedCell>& regions, std::size_t cell) {
        const Vec3 at = asset.bound.placement.origin;
        const auto here = [&](const UnifiedCell& c) {
            const Vec3 o = c.placement.origin;
            return o.x == at.x && o.y == at.y && o.z == at.z;
        };
        if (here(regions[cell])) {
            return cell;
        }
        const auto found = std::find_if(regions.begin(), regions.end(), here);
        return found == regions.end() ? cell : static_cast<std::size_t>(found - regions.begin());
    }

    inline void write_cells(const std::string& folder, const Given& given, gaze::World& world, Asked& asked) {
        asked.open(false);
        std::filesystem::create_directories(folder);
        const Ownership own = own_scene(given.scene);
        const std::vector<UnifiedCell> of_regions(given.cells.begin(),
                                                  given.cells.begin() + static_cast<std::ptrdiff_t>(given.regions));
        write_world(folder, given.cells, given.regions);
        write_pieces(folder, own, given.cells);
        write_surfaces(folder, given.scene);
        write_law(folder);
        write_sky(folder, given.scene);
        std::vector<std::unique_ptr<FormulaContent>> contents(given.regions);
        for (const int c : world.held()) {
            const auto at = static_cast<std::size_t>(c);
            if (at < given.regions) {
                const gaze::Asset& asset = world.asset(c);
                const std::size_t maker = maker_of(asset, of_regions, at);
                contents[at] = std::make_unique<FormulaContent>(
                    formula_content(given.scene, static_cast<int>(maker), own.cells[maker],
                                    of_regions[maker].placement.origin, asset.bound.geometry, asset.entries));
            }
        }
        write_contents(folder, contents);
        const std::vector<AskedLine> lines = asked.lines();
        write_lines(folder + "/ask.meet", lines);
        write_draws(folder, asked.draws());
        write_responses(folder, asked.responses());
        write_many(folder, asked.many());
        Real size = 0;
        for (const Triangle& t : given.scene.triangles) {
            for (const Vec3 p : t.p) {
                size = std::max({size, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
            }
        }
        write_segments(folder, asked.segments(), RegionCells(own, of_regions, size));
        write_reached(folder, of_regions, given.camera, given.pixel_step, lines);
        const std::map<const gaze::Asset*, int> number = write_assets(folder, world, given.regions);
        write_chart_patches(folder, number);
        write_emitters(folder, world, given.regions);
        write_frame(folder, world, given.frame, given.counts, given.camera, number, given.builder.max_events);
        if (given.read != nullptr) {
            write_read(folder, *given.read);
        }
        write_tables(folder, world, given.cells, given.regions, given.builder, given.tables, lines);
        write_formula(folder, world, given.cells, given.regions, given.formula);
        std::printf("cells: %zu cells written to %s\n", given.cells.size(), folder.c_str());
    }

}  // namespace bolt::written
