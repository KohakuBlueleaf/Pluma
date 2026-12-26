#include "bolt/frontend/formula/formula_cell.hpp"

#include <cstdio>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>

#include "cell/abilities.hpp"
#include "cell/emitters.hpp"
#include "cell/events/event_answers.hpp"
#include "cell/events/event_lines.hpp"
#include "cell/formula_state.hpp"
#include "cell/ledger.hpp"
#include "cell/products.hpp"

namespace bolt {

    std::string formula_refusal(const Scene&, const std::vector<Piece>&, const Medium* medium) {
        if (medium != nullptr && (medium->emitted.x > 0.0 || medium->emitted.y > 0.0 || medium->emitted.z > 0.0)) {
            return "the medium emits (9.5 gives its scattering and its passage, no emission)";
        }
        return "";
    }

    using namespace detail;

    namespace {

        // The closed meshes that transmit: a mesh is opaque unless a piece of it transmits (as the
        // tables' rule); a piece of a transmitting mesh is a piece of a solid that displaces the
        // medium.
        void find_solids(FormulaState* state) {
            std::map<int, char> opaque;
            for (const Piece& pc : state->pieces) {
                if (pc.mesh >= 0) {
                    char& o = opaque.emplace(pc.mesh, char(1)).first->second;
                    if (state->scene->materials[static_cast<std::size_t>(pc.material)].transmission > 0.0) {
                        o = 0;
                    }
                }
            }
            state->solid_piece.assign(state->pieces.size(), 0);
            for (std::size_t i = 0; i < state->pieces.size(); ++i) {
                const int mesh = state->pieces[i].mesh;
                state->solid_piece[i] = mesh >= 0 && opaque.at(mesh) == 0 ? 1 : 0;
            }
            std::vector<std::array<Vec3, 3>> triangles;
            std::vector<int> plane, members;
            for (std::size_t i = 0; i < state->pieces.size(); ++i) {
                triangles.push_back(state->pieces[i].p);
                plane.push_back(state->pieces[i].plane);
                if (state->solid_piece[i] != 0 && state->pieces[i].face < 0) {
                    members.push_back(static_cast<int>(i));
                }
            }
            if (!members.empty()) {
                state->solid_index = std::make_shared<const FormulaState::SolidIndex>(
                    std::move(triangles), std::move(plane), std::move(members));
            }
        }

        // The base kind's certificate of its source (`Source::toward_complete`) is proved for the base's own answer.
        // This cell changes that answer on the path of an emission in ONE way: the medium's passage (below, a walk
        // that uses the rows scales an event's value and an EMIT's radiance by e^(-sigma L); a walk by lines alone
        // cuts the line at a collision), while the base's `toward` carries no passage. Where the region has no medium
        // (extinction 0) the passage is 1, and nothing else of the answer's value, of `toward` or of the emitters is
        // changed (the pencils and the emitter groups below concern `emit`): the base's proof stands and the
        // certificate stays as the base gave it. With a medium it is withdrawn: this cell's `transmit` does carry the
        // medium's attenuation (below), but that a connection's transmittance and a met emission's passage agree on
        // every path of such a cell is not proved here.
        // The base kind's lower bound of `toward`'s density (`Source::toward_density_lower`) is given with its
        // certificate only: this cell's `toward` is the base's, so the bound stays exactly where the certificate
        // stays.
        void withdraw_certificate(const Medium* medium, UnifiedCell* cell) {
            if (medium != nullptr && medium->extinction > 0.0) {
                cell->source.toward_complete = false;
            }
            if (!cell->source.toward_complete) {
                cell->source.toward_density_lower = nullptr;
            }
        }

        void set_rays(const std::shared_ptr<const FormulaState>& state, LobeKernelFn lobe_kernel,
                      LobeKernelsFn lobe_kernels, WholeLineFn whole_line, UnifiedCell* cell) {
            const RayPart base = cell->rays;
            const auto lines = std::make_shared<const EventLines>(state, base, lobe_kernel, std::move(lobe_kernels),
                                                                  std::move(whole_line));
            RayPart& rays = cell->rays;
            rays.answer = EventAnswers(state, base);
            rays.line = [lines](const Handle& h, int i, Vec2 u) { return lines->line(h, i, u); };
            rays.leaving = [lines](const Unknown& unknown, int i, int n, Vec2 u) {
                return lines->leaving(unknown, i, n, u);
            };
            if (state->medium != nullptr) {
                // The medium takes weight off a segment between its ends, and a line the cell
                // does not meet no longer leaves as it entered.
                rays.transmit = [lines](const LineSegment& segment) { return lines->transmit(segment); };
                cell->abilities.flags &= ~(1u << static_cast<unsigned>(Ability::PASSES_UNCHANGED));
            }
            rays.kernel = [lines](const Handle& h, const Toward& to) { return lines->kernel(h, to); };
            rays.by_cosine = [lines](const Handle& h, CosineResponse* out) { return lines->by_cosine(h, out); };
            rays.kernels = [lines](const Handle& h, std::span<const Vec3> directions, std::span<Colour> values) {
                lines->kernels(h, directions, values);
            };
            rays.density = [lines](const Handle& h, Vec3 w) { return lines->density(h, w); };
            rays.patches = [state](const Line& line, const Answer& a) {
                const PatchSet& patches = *state->patches;
                std::vector<std::pair<int, Real>> where;
                state->footprint_shares(line, a, a.patch, &where);
                if (where.empty()) {
                    where.push_back({a.patch, Real(1.0)});
                }
                std::vector<PatchShare> out;
                for (const auto& [r, share] : where) {
                    out.push_back({r, patches.patch(r).area, share});
                }
                return out;
            };
            rays.line_kernel = nullptr;
            if (lobe_kernel) {
                rays.line_kernel = [lines](const Handle& h, int i, const Toward& to) {
                    return lines->line_kernel(h, i, to);
                };
            }
            // (The patches are made when the cell is expressed.)
            rays.holds_medium = [state]() {
                if (!state->patches || !(state->patches->sigma() > 0.0)) {
                    return false;
                }
                for (int b = 0; b < state->patches->count(); ++b) {
                    if (state->patches->patch(b).box) {
                        return true;
                    }
                }
                return false;
            };
        }

    }  // namespace

    UnifiedCell formula_cell(UnifiedCell lines, std::shared_ptr<const Scene> scene, const std::vector<Piece>& pieces,
                             const FormulaCounts& counts, const Medium* medium, const std::string& name,
                             LobeBudgetFn lobe, EventPlaceFn place, EventStartFn start, EventAtFn at,
                             LobeKernelFn lobe_kernel, LobeKernelsFn lobe_kernels, WholeLineFn whole_line) {
        if (counts.l_p < 1 || counts.l_d < 1 || counts.l_u < 1) {
            throw std::invalid_argument("formula cell: l_p, l_d and l_u are counts of 1 or more");
        }
        // Content the kind does not take is refused here too, whoever asked (9.5 gives a medium's
        // scattering and passage, no emission: an emitting medium would be accepted with its emission
        // dropped).
        const std::string refusal = formula_refusal(*scene, pieces, medium);
        if (!refusal.empty()) {
            throw std::invalid_argument("formula cell: " + refusal);
        }
        auto state = std::make_shared<FormulaState>();
        state->scene = scene;
        state->name = name;
        state->lobe = lobe;
        state->place = std::move(place);
        state->start = std::move(start);
        state->at = std::move(at);
        state->world_origin = lines.placement.origin;
        state->counts = counts;
        state->medium = medium;
        if (medium != nullptr && medium->g != 0.0) {
            state->sphere = std::make_shared<const SphereSquares>(lines.geometry.K, counts.l_u);
        }
        bool emits = false, branches = false;
        for (Piece pc : pieces) {
            for (Vec3& p : pc.p) {
                p = p - state->world_origin;
            }
            const Material& m = scene->materials[static_cast<std::size_t>(pc.material)];
            // A surface a line can pass through or be refracted through is met from both sides
            // (the triangle kind's rule for a transmitting or a partly covered surface).
            pc.two_sided = pc.two_sided || (m.gltf && m.transmission > 0.0) || m.opacity.partial();
            emits = emits || m.emitted.x > 0.0 || m.emitted.y > 0.0 || m.emitted.z > 0.0;
            branches = branches || PatchSet::has_branch(m);
            state->pieces.push_back(std::move(pc));
        }
        find_solids(state.get());
        state->lines = lines;

        UnifiedCell cell = std::move(lines);
        cell.abilities.set(Ability::PRIVATE_UNKNOWNS);
        cell.abilities.set(Ability::FLIGHT_PARTITION);
        if (!medium && cell.abilities.has(Ability::PASSES_UNCHANGED)) {
            cell.abilities.set(Ability::FIXED_TRANSMISSION);
        }
        withdraw_certificate(medium, &cell);
        // The cell's finished ray part (set at the end): the account of the certificates asks its answers and
        // densities.
        const auto final_rays = std::make_shared<RayPart>();
        cell.callbacks.express = [state, final_rays](const CellEntries& entries) {
            state->make(entries);
            if (state->counts.report && state->counts.certify && state->place && final_rays->present() &&
                state->patches) {
                std::fputs(
                    certificate_account(state->certificate_context(), *final_rays, state->name, state->counts.l_u)
                        .c_str(),
                    stderr);
            }
            FieldPart part = std::move(state->made->part);
            return part;
        };
        if (emits && !branches) {
            branches = sends_narrow_lines(*state);
        }
        // A lamp in a cell that sends any light on by lines (a mirror, glass, a coat, a straight pass, a narrow
        // lobe) has no form on the private unknowns and no pencils: its light meets what the cell's answers carry
        // exactly as lines and the matrix B holds as a bin average, and the cell asks for its rays (5.5).
        const bool lamp_by_lines = emits && branches;
        if (lamp_by_lines) {
            cell.declaration.source = SourceAsks::RAYS;
        }
        if (emits && !lamp_by_lines) {
            cell.abilities.set(Ability::SOURCE_FIELD);
            cell.callbacks.express_source = [state](const CellEntries& entries) {
                if (!state->made || !state->entries || state->entries->in_count() != entries.in_count() ||
                    state->entries->out_count() != entries.out_count()) {
                    state->make(entries);
                }
                return state->made->source;
            };
        }

        add_callbacks(state, &cell);
        set_rays(state, std::move(lobe_kernel), std::move(lobe_kernels), std::move(whole_line), &cell);
        declare(*state, &cell);
        if (emits && !lamp_by_lines) {
            declare_pencils(*state, &cell);
        }
        if (counts.certify && state->place) {
            add_surface_abilities(state, &cell);
        }
        *final_rays = cell.rays;
        return cell;
    }

    FormulaLedger formula_ledger() {
        SharedLedger& shared = shared_ledger();
        std::lock_guard<std::mutex> lock(shared.mutex);
        return shared.ledger;
    }

}  // namespace bolt
