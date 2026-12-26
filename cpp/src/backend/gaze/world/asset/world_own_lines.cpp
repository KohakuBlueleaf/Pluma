#include "world_own_lines.hpp"

#include <algorithm>
#include <cmath>
#include <memory>

#include "bolt/backend/carry/walk.hpp"
#include "bolt/core/for_all.hpp"
#include "bolt/core/keyed.hpp"
#include "../../drive/cell_sums.hpp"
#include "../../sources/lines/light_line.hpp"

namespace bolt::gaze {

    namespace {

        constexpr std::uint64_t OWN_STREAM = 0x4f574e4c494e4553ULL;  // apart from the other numbers of the cell
        constexpr std::size_t HELD = 1 << 16, BLOCK = 256;           // lines held at once, and of one task

        // The strata a side of the four numbers of a line: together as many lines as the counts give an entry, for
        // every private unknown.
        int strata_of(const Asset& asset, const FieldBuildCounts& counts) {
            long unknowns = 0;
            for (const PrivateSet& set : asset.broad.sets) {
                unknowns += set.count;
            }
            const long each = 2L * counts.l_p * counts.l_p * counts.l_d * counts.l_d;
            return static_cast<int>(std::ceil(std::sqrt(std::sqrt(static_cast<Real>(each * std::max(1L, unknowns))))));
        }

        // A line that starts in the cell stays in it to its first broad event, or is gone.
        LightLine own_line(const Carrier& alone, const MetCellOf& met, std::uint64_t stream, std::size_t k, int side,
                           int events) {
            const auto n = static_cast<std::size_t>(side);
            const std::size_t at[4] = {k % n, k / n % n, k / (n * n) % n, k / (n * n * n)};
            Real u[4];
            for (std::uint64_t d = 0; d < 4; ++d) {
                u[d] = (static_cast<Real>(at[d]) + keyed_uniform(stream, k, 0, d)) / static_cast<Real>(side);
            }
            const UnifiedCell& cell = alone.cell(0);
            LightStart start = emitted_line(cell, 0, cell.source.emit(0, 1, {u[0], u[1]}, {u[2], u[3]}));
            start.weight = (1 / static_cast<Real>(n * n * n * n)) * start.weight;
            start.key = mix64(stream ^ mix64(k));
            return follow_light(alone, met, start, events, WalkOptions{}.branch_target);
        }

    }  // namespace

    void follow_own_lines(const UnifiedCell& cell, const FieldBuildCounts& counts, Asset* asset,
                          std::vector<std::vector<Colour>>* first) {
        if (!cell.source.emit || !cell.geometry.has_region() || !asset->rays.present()) {
            return;
        }
        // In the cell's own frame, so that the asset does not depend on its place.
        UnifiedCell here = cell;
        here.placement = Placement{};
        const Carrier alone({&here});
        const EntryLocator locator(here.geometry, asset->entries);
        const MetCell itself{&asset->rays, &locator};
        const MetCellOf met = [&itself](int) { return &itself; };
        const std::uint64_t stream = mix64(OWN_STREAM ^ counts.stream);
        const int side = strata_of(*asset, counts);
        const auto lines = static_cast<std::size_t>(side) * static_cast<std::size_t>(side) *
                           static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
        CellSource all;
        std::array<CellSource, SOLVED> apart;
        CellSums sums(*asset, &all);
        std::vector<CellSums> of_history;
        for (CellSource& at : apart) {
            of_history.emplace_back(*asset, &at);
        }
        std::vector<LightLine> held;
        for (std::size_t from = 0; from < lines; from += HELD) {
            held.assign(std::min(HELD, lines - from), {});
            for_all((held.size() + BLOCK - 1) / BLOCK, 1, [&](std::size_t block) {
                for (std::size_t k = block * BLOCK; k < std::min(held.size(), (block + 1) * BLOCK); ++k) {
                    held[k] = own_line(alone, met, stream, from + k, side, counts.max_events);
                }
            });
            for (const LightLine& line : held) {
                asset->made.segments += line.segments;
                for (const Laid& laid : line.laid) {
                    sums.open(laid);
                    sums.add(laid);
                    if (laid.unknown.set.kind == SetKind::PRIVATE) {
                        of_history[laid.history].open(laid);
                        of_history[laid.history].add(laid);
                    }
                }
            }
        }
        asset->made.lines += static_cast<long>(lines);
        sums.finish();
        for (std::size_t h = 0; h < SOLVED; ++h) {
            of_history[h].finish();
            asset->own_incident[h] = std::move(apart[h].incident);
            asset->own_landed[h] = std::move(apart[h].sets);
        }
        for (std::size_t j = 0; j < all.out.size(); ++j) {
            asset->emitted_out[j] = asset->emitted_out[j] + all.out[j];
        }
        for (std::size_t s = 0; s < all.sets.size(); ++s) {
            for (std::size_t k = 0; k < all.sets[s].size(); ++k) {
                (*first)[s][k] = (*first)[s][k] + all.sets[s][k];
            }
        }
    }

}  // namespace bolt::gaze
