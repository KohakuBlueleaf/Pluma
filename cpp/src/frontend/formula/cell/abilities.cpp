#include "abilities.hpp"

#include <optional>
#include <span>
#include <stdexcept>
#include <utility>

#include "../directional_projection.hpp"
#include "../geometry/surface_cubature.hpp"
#include "bolt/core/keyed.hpp"
#include "events/collision.hpp"

namespace bolt::detail {

    namespace {

        // A statement about every side, independent of any point probes.
        // The optional response data follow the public visibility ordering.
        void add_diffuse_support(const FormulaState& state, UnifiedCell* cell) {
            if (cell->abilities.has(Ability::LENDS_TRIANGLES) && cell->abilities.has(Ability::PASSES_UNCHANGED)) {
                std::vector<Colour> law;
                for (const auto& t : cell->abilities.triangles) {
                    if (t.key >= state.pieces.size()) {
                        break;
                    }
                    const auto& pc = state.pieces[t.key];
                    if (pc.triangle < 0 || pc.material < 0) {
                        break;
                    }
                    const auto& m = state.scene->materials[pc.material];
                    const auto& tri = state.scene->triangles[pc.triangle];
                    if (!PatchSet::uniform_surface(*state.scene, m, tri) || m.base_texture >= 0) {
                        break;
                    }
                    law.push_back(m.rho);
                }
                if (law.size() == cell->abilities.triangles.size()) {
                    cell->abilities.diffuse_albedo = std::move(law);
                    cell->abilities.set(Ability::DIFFUSE_SUPPORT);
                }
            }
        }

    }  // namespace

    void declare(const FormulaState& state, UnifiedCell* cell) {
        const Medium* const medium = state.medium;
        // What this kind adds to the cell under it: its counts, and the medium, which that cell was made without.
        const auto& [l_p, l_d, l_u, emitter_points, order, direction_tent, deposit, report, loss_share, loss_rounds,
                     fine_reference, certify, tables] = state.counts;
        static_cast<void>(tables);  // who asks for the tables changes nothing of them
        for (std::uint64_t* id : {&cell->declaration.content, &cell->declaration.form}) {
            const auto add = [id](std::uint64_t w) { *id = mix64(*id ^ w); };
            add(0x666f726d756c61ULL);
            for (const int i :
                 {l_p, l_d, l_u, emitter_points, order, direction_tent ? 1 : 0, static_cast<int>(deposit),
                  report ? 1 : 0, loss_rounds, fine_reference, certify ? 1 : 0, medium != nullptr ? 1 : 0}) {
                add(static_cast<std::uint64_t>(i));
            }
            add(bits_of(loss_share));
            if (medium != nullptr) {
                const auto& [region, extinction, albedo, g, emitted] = *medium;
                static_cast<void>(region);  // which region it fills, not what it is
                for (const Real r : {extinction, g, albedo.x, albedo.y, albedo.z, emitted.x, emitted.y, emitted.z}) {
                    add(bits_of(r));
                }
            }
            *id += *id == 0 ? 1 : 0;
        }
        cell->declaration.gives = Gives::BOTH;
        cell->declaration.costs.lines_a_entry =
            state.counts.l_p * state.counts.l_p * state.counts.l_d * state.counts.l_d;
        cell->declaration.costs.pieces = static_cast<int>(state.pieces.size());
        cell->declaration.premise =
            "the field part is a quadrature of (TAU) with the material's matrix made by the law at "
            "the lines' crossings, over the patches' private unknowns, its measure declared "
            "(nu_hat); the ray part is the line-built kind's with an event's density part written "
            "as a row and its branches kept as lines; a line the cell does not meet passes "
            "unchanged (PASSES_UNCHANGED, as the line-built kind's, unless a medium fills the "
            "region); `arrival_field` is the whole arrival at a patch (the field's and the incident light "
            "recorded where the light was laid, over the patch's measure), so the read of a radiance row "
            "takes nothing beside it; a side of squares' laid light (the right-hand side and the "
            "relation's landing) is `leaving_landed`";
    }

    void add_surface_abilities(const std::shared_ptr<const FormulaState>& state, UnifiedCell* cell) {
        add_diffuse_support(*state, cell);
        cell->abilities.set(Ability::DIFFUSE_SURFACE_POINT);
        cell->abilities.set(Ability::SURFACE_CUBATURE);
        cell->abilities.separate_tail = [state](std::span<const Colour> tail, std::vector<Colour>& field,
                                                std::vector<Colour>& slopes) {
            const auto& t = *state->made->arrival;
            if (tail.size() != size_t(state->patches->leaving_count()) || field.size() != size_t(t.arriving))
                throw std::logic_error("flight tail: inconsistent local measure");
            for (int j = 0; j < t.arriving; ++j) {
                if (t.uniform[j] && t.area[j] > 0) {
                    field[j] = field[j] - (Real(1) / t.area[j]) * tail[t.leaving_of[j]];
                }
            }
            if (state->correction)
                state->patches->arrival_slopes(field, &slopes);
            else
                slopes.assign(2 * field.size(), Colour{});
        };
        cell->abilities.project_directions = [state](std::span<const Colour> arriving, std::span<const Colour> leaving,
                                                     std::span<const char> open) {
            return project_directions(*state->patches, arriving, leaving, open);
        };
        cell->abilities.directional_landed = [state](std::span<const Colour> flux) {
            const auto& t = *state->made->arrival;
            const Real unit = Real(state->patches->square_count()) / PI;
            std::vector<Colour> result(flux.size());
            bool any = false;
            for (int i = 0; i < t.arriving; ++i) {
                if (t.uniform[i] || !(t.area[i] > 0))
                    continue;
                const auto l = size_t(t.leaving_of[i]);
                if (l >= flux.size())
                    throw std::logic_error("directional landing: wrong state count");
                result[l] = (unit / t.area[i]) * flux[l];
                any = true;
            }
            if (!any)
                return std::vector<Colour>{};
            return result;
        };
        cell->abilities.chart_patches = [state] {
            const PatchSet& set = *state->patches;
            ChartPatches out;
            out.dark = set.dark_patches();
            out.dark.resize(static_cast<std::size_t>(set.count()));
            for (int p = 0; p < set.count(); ++p) {
                out.chart.push_back(set.patch(p).chart);
                out.surface.push_back(set.patch(p).surface);
                out.beside.insert(out.beside.end(), set.edges(p).begin(), set.edges(p).end());
                out.first.push_back(static_cast<int>(out.beside.size()));
            }
            return out;
        };
        cell->abilities.receiver_barriers = [state](Real pitch) { return receiver_barriers(*state->patches, pitch); };
        cell->abilities.surface_cubature = [state](const std::vector<Colour>& arrival,
                                                   const std::vector<Colour>& slopes, const std::vector<Colour>& mean,
                                                   const std::vector<char>& open) {
            return surface_cubature(*state->patches, arrival, slopes, mean, open);
        };
        cell->abilities.diffuse_point = [state](const Handle& handle) -> std::optional<DiffuseSurfacePoint> {
            if (!state->patches || !state->entries || !state->locator) {
                return std::nullopt;
            }
            DiffuseSurfacePoint out;
            if (certify_event(state->certificate_context(), handle, &out) != Reason::CERTIFIED) {
                return std::nullopt;
            }
            return out;
        };
    }

}  // namespace bolt::detail
