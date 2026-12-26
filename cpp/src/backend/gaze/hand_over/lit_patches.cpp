// The patches that a place of the Quill read may send lines to (docs/read_halves.md 4d), by the light the solve found
// on them.
#include <algorithm>
#include <vector>

#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/squares.hpp"
#include "../in_parallel.hpp"

namespace bolt::gaze {

    namespace {

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // The patches of one cell, and by place of its first private set which of them it is.
        struct OfCell {
            front::LitPatches patches;
            std::vector<int> of_place;
        };

        OfCell patches_of(const Asset& asset, const Placement& placement, const CellLight& light) {
            OfCell out;
            if (asset.broad.sets.empty()) {
                return out;
            }
            const std::vector<PrivatePlace>& places = asset.broad.sets.front().places;
            // What an unknown sends that had an event before: of the light of the solve all, of the cell's own lamps
            // what its surfaces scattered.
            const auto flux = [&](int unknown) {
                const auto k = static_cast<std::size_t>(unknown);
                Colour sum = light.sets.empty() || light.sets.front().empty() ? Colour{} : light.sets.front()[k];
                if (!asset.emitted_again.empty() && !asset.emitted_again.front().empty()) {
                    sum = sum + asset.emitted_again.front()[k];
                }
                return largest(sum);
            };
            std::vector<std::array<Vec3, 3>> shape;
            for (const PrivatePlace& at : places) {
                out.of_place.push_back(-1);
                Real sent = 0;
                for (int k = at.first; k < at.first + at.count; ++k) {
                    sent += flux(k);
                }
                if (!(sent > 0) || !(at.area > 0) || at.triangles.empty()) {
                    continue;
                }
                shape.clear();
                for (const std::array<Vec3, 3>& t : at.triangles) {
                    shape.push_back({placement.to_world(t[0]), placement.to_world(t[1]), placement.to_world(t[2])});
                }
                if (out.patches.add(placement.to_world(at.at), placement.to_world_direction(at.normal),
                                    sent / (PI * at.area), shape)) {
                    out.of_place.back() = static_cast<int>(out.patches.size()) - 1;
                }
            }
            return out;
        }

        template <class T> void append(std::vector<T>* to, const std::vector<T>& from) {
            to->insert(to->end(), from.begin(), from.end());
        }

    }  // namespace

    front::LitPatches lit_patches(World& world, const Frame& frame) {
        const std::vector<int>& cells = frame.region.cells;
        std::vector<OfCell> found(static_cast<std::size_t>(world.carrier().count()));
        in_parallel(cells.size(), [&](std::size_t n) {
            const int c = cells[n];
            const Asset& asset = world.asset(c);
            found[static_cast<std::size_t>(c)] =
                patches_of(asset, world.cell(c).placement, light_on(asset, frame.light, c));
        });
        front::LitPatches out;
        for (const OfCell& cell : found) {
            const front::LitPatches& from = cell.patches;
            const int before = static_cast<int>(out.size());
            const std::size_t triangles = out.triangles.size();
            append(&out.x, from.x);
            append(&out.y, from.y);
            append(&out.z, from.z);
            append(&out.nx, from.nx);
            append(&out.ny, from.ny);
            append(&out.nz, from.nz);
            append(&out.power, from.power);
            append(&out.area, from.area);
            append(&out.extent, from.extent);
            append(&out.height, from.height);
            append(&out.bend, from.bend);
            append(&out.triangles, from.triangles);
            for (std::size_t k = 1; k < from.first_triangle.size(); ++k) {
                out.first_triangle.push_back(triangles + from.first_triangle[k]);
            }
            for (const int k : cell.of_place) {
                out.of_place.push_back(k < 0 ? -1 : before + k);
            }
            out.first_place.push_back(out.of_place.size());
        }
        return out;
    }

}  // namespace bolt::gaze
