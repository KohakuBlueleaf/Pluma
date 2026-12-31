// A folder with the cells of a scene and what a frame asked them (docs/implementation/cell_files.md): what another
// program needs to answer the same questions by itself.
#pragma once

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
    };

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
        std::vector<std::unique_ptr<FormulaContent>> contents(given.regions);
        for (const int c : world.held()) {
            const auto at = static_cast<std::size_t>(c);
            if (at < given.regions) {
                const gaze::Asset& asset = world.asset(c);
                contents[at] = std::make_unique<FormulaContent>(formula_content(given.scene, c, own.cells[at],
                                                                                given.cells[at].placement.origin,
                                                                                asset.bound.geometry, asset.entries));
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
        write_assets(folder, world, given.regions);
        write_tables(folder, world, given.cells, given.regions, given.builder, given.tables, lines);
        write_formula(folder, world, given.cells, given.regions, given.formula);
        std::printf("cells: %zu cells written to %s\n", given.cells.size(), folder.c_str());
    }

}  // namespace bolt::written
