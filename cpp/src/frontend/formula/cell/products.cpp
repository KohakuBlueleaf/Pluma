#include "products.hpp"

#include <algorithm>
#include <chrono>
#include <span>
#include <stdexcept>

#include "bolt/core/squares.hpp"
#include "ledger.hpp"

namespace bolt::detail {

    namespace {

        // The light after the first events alone, as it arrives by the field, and what it changes of the corrected
        // exits.
        struct Scattered {
            std::vector<Colour> arrival, exit_delta;
        };

        Scattered scattered_field(const FormulaState& state, const CellVectors& v, const std::vector<Colour>& in,
                                  const std::vector<Colour>& z, const Correction::Result& corrected) {
            const ArrivalTables& t = *state.made->arrival;
            Scattered out;
            if (v.after_first.empty()) {
                return out;
            }
            auto xi = in, zi = z;
            for (size_t i = 0; i < xi.size(); i++)
                xi[i] = xi[i] - v.first_in[i];
            for (size_t j = 0; j < zi.size(); j++)
                zi[j] = zi[j] - v.first_z.at(0)[j];
            out.arrival = t.field_flux(xi, zi);
            if (state.correction) {
                Correction::Result rem;
                state.correction->run(xi, zi, &rem);
                for (size_t a = 0; a < out.arrival.size(); a++) {
                    const Colour d = rem.arrival_x[a] + rem.arrival_z[a];
                    out.arrival[a] = out.arrival[a] + d;
                }
                out.exit_delta = corrected.out_private;
                for (size_t i = 0; i < out.exit_delta.size(); i++)
                    out.exit_delta[i] = out.exit_delta[i] - rem.out_private[i];
            }
            return out;
        }

        // The flux laid on the leaving states of a side of squares (the whole right-hand side and
        // what the relation landed) is LEAVING light (after the law): no arrival is recoverable
        // from it. As radiance (the flux of the state over the patch's area and the square's
        // projected solid angle, held at one value a square) it is the product `leaving_landed`,
        // by leaving unknown, 0 on a uniform side (whose laid light is in `arrival_field`); a row
        // event on a side of squares reads it.
        std::vector<Colour> leaving_landed(const FormulaState& state, const CellVectors& v) {
            const ArrivalTables& t = *state.made->arrival;
            const std::span<const Colour>& rhs = v.right_hand_sides.at(0);
            const std::span<const Colour>& landed = v.relation_landed.at(0);
            std::vector<Colour> out(landed.size());
            const Real unit = static_cast<Real>(state.patches->square_count()) / PI;
            for (int a = 0; a < t.arriving; ++a) {
                if (t.uniform[static_cast<std::size_t>(a)] == 0) {
                    const std::size_t l = static_cast<std::size_t>(t.leaving_of[static_cast<std::size_t>(a)]);
                    out[l] = t.area[static_cast<std::size_t>(a)] > 0.0
                                 ? (unit / t.area[static_cast<std::size_t>(a)]) * (rhs[l] + landed[l])
                                 : Colour{};
                }
            }
            return out;
        }

        // The projected solid angle of a hemisphere is pi. A smooth-normal
        // diffuse side holds exiting flux per direction, not irradiance.
        std::vector<Colour> diffuse_exit_mean(const FormulaState& state, const std::vector<Colour>& z) {
            std::vector<Colour> exit_mean;
            for (int i = 0; i < state.patches->count(); i++) {
                const auto& patch = state.patches->patch(i);
                if (!patch.diffuse_average || !(patch.area > 0))
                    continue;
                if (exit_mean.empty())
                    exit_mean.resize(state.patches->count());
                const int j = state.patches->leaving_first(i);
                Colour flux{};
                for (int d = 0; d < state.patches->square_count(); d++)
                    flux = flux + z.at(j + d);
                exit_mean[i] = (Real(1) / (PI * patch.area)) * flux;
            }
            return exit_mean;
        }

        // The products after the solve: the light arriving at the patches' arriving states, as
        // irradiance (flux over the measure of the patch's unknown, which is the patch's AREA except
        // under deposit=weights, a state's own share of it).
        void run_arrival(const FormulaState& state, CellVectors& v) {
            const auto arrival_start = std::chrono::steady_clock::now();
            if (!state.made || !state.patches) {
                throw std::logic_error("formula cell: the arrival before its operator");
            }
            const ArrivalTables& t = *state.made->arrival;
            const std::vector<Colour> in(v.in_field.begin(), v.in_field.end());
            const std::vector<Colour> z(v.private_solutions.at(0).begin(), v.private_solutions.at(0).end());
            std::vector<Colour> field = t.field_flux(in, z);
            // The first-moment correction of the solved light (5.5): the arrivals' correction is
            // part of the arrival the read looks up; the sources it makes (on the private unknowns
            // and the out-entries) are for the frame to solve again.
            Correction::Result corrected;
            if (state.correction) {
                state.correction->run(in, z, &corrected);
                for (int a = 0; a < t.arriving; ++a) {
                    field[static_cast<std::size_t>(a)] = field[static_cast<std::size_t>(a)] +
                                                         corrected.arrival_x[static_cast<std::size_t>(a)] +
                                                         corrected.arrival_z[static_cast<std::size_t>(a)];
                }
            }
            Scattered scattered = scattered_field(state, v, in, z, corrected);
            std::vector<Colour>& indirect = scattered.arrival;
            // The arrival the read looks up at a patch is the WHOLE arrival, each light once: the field's
            // (S_x in + S_z z, with the correction, once) and the light that ARRIVED by lines, which is
            // RECORDED where it is laid, not recovered from a deposit by a division: `incident`,
            // what the lamp side's receiver accumulated from `Receiver::add_incident` (the lamp end's
            // lines at their first events and at the later events of continued lines; the lamp is the
            // solve's initial value), and `relation_incident`, its twin for the relation's landing
            // (the light that arrives by lines, in no right-hand side); both by the cell's private
            // unknowns, both before the response, neither holding the correction's source (the field's
            // arrival has it) nor any emission (an emission leaves a side, it is never incident). Over
            // the patch's measure. The solved field holds all the light, so the read takes nothing
            // beside this at an event it reads from the field. A channel with albedo 0 has a known
            // arrival like any other: nothing is divided.
            (*v.products)["flight_exit_delta"] = std::move(scattered.exit_delta);
            const std::span<const Colour>& incident = v.incident.at(0);
            const std::span<const Colour>& landed_incident = v.relation_incident.at(0);
            for (int a = 0; a < t.arriving; ++a) {
                // (a patch with no measure has no irradiance: 0, not infinity)
                const Real inv_area = t.area[static_cast<std::size_t>(a)] > 0.0
                                          ? Real(1.0 / t.area[static_cast<std::size_t>(a)])
                                          : Real(0.0);
                Colour& f = field[static_cast<std::size_t>(a)];
                f = inv_area * f;
                // A uniform side's arrival is one state: the incident light recorded on its unknown. A
                // side of squares has its laid light as LEAVING light (after the law), the product
                // `leaving_landed` below.
                if (!v.after_first.empty() && !t.uniform[a]) {
                    // Only the field arrives in these directional states. The relation
                    // deposits leaving flux, handled separately by directional_landed.
                    indirect[a] = inv_area * indirect[a];
                }
                if (t.uniform[static_cast<std::size_t>(a)] != 0) {
                    const std::size_t l = static_cast<std::size_t>(t.leaving_of[static_cast<std::size_t>(a)]);
                    if (!v.after_first.empty()) {
                        const Colour val = v.after_first[0][l], r0 = v.first_rel[0][l];
                        indirect[a] = inv_area * (indirect[a] + val + (landed_incident[l] - r0));
                    }
                    f = f + inv_area * (incident[l] + landed_incident[l]);
                }
            }
            (*v.products)["leaving_landed"] = leaving_landed(state, v);
            (*v.products)["neighbours"] = state.neighbours;
            (*v.products)["correction_private"] = std::move(corrected.priv);
            (*v.products)["omitted_first_rays"] = std::move(corrected.first_rays);
            // Formula exits consist solely of KEPT E_x and private E_z.
            (*v.products)["correction_out_other"] = std::vector<Colour>(corrected.out.size());
            (*v.products)["correction_out"] = std::move(corrected.out);
            (*v.products)["correction_out_private"] = std::move(corrected.out_private);
            std::vector<Colour> slopes(static_cast<std::size_t>(2 * t.arriving));
            if (state.correction) {
                state.patches->arrival_slopes(field, &slopes);
            }
            (*v.products)["diffuse_exit_mean"] = diffuse_exit_mean(state, z);
            (*v.products)["slopes"] = std::move(slopes);
            std::vector<Colour> grad(v.after_first.empty() ? 0 : 2 * t.arriving);
            if (v.after_first.empty()) {
                indirect.clear();
                grad.clear();
            } else if (state.correction)
                state.patches->arrival_slopes(indirect, &grad);
            (*v.products)["scattered_arrival"] = std::move(indirect);
            (*v.products)["scattered_slopes"] = std::move(grad);
            (*v.products)["arrival_field"] = std::move(field);
            const Real arrival_seconds =
                std::chrono::duration<Real>(std::chrono::steady_clock::now() - arrival_start).count();
            SharedLedger& shared = shared_ledger();
            std::lock_guard<std::mutex> lock(shared.mutex);
            shared.ledger.arrival_seconds += arrival_seconds;
            shared.ledger.arrival_worst_seconds = std::max(shared.ledger.arrival_worst_seconds, arrival_seconds);
            shared.ledger.arrival_callbacks += 1;
        }

        // The places of the products that `arrival_row` gives among the callback's.
        struct RowProducts {
            int field, landed, slopes;
        };

        // What `run` computes of a product, of one element. With the first-moment correction the products
        // hold its signed sources too, and the cell says none of them.
        bool arrival_row(const FormulaState& state, const RowProducts& products, int product, int element,
                         Colour weight, Receiver& row) {
            if (!state.made || !state.patches) {
                throw std::logic_error("formula cell: a row of a product before its operator");
            }
            const ArrivalTables& t = *state.made->arrival;
            const auto laid = [&](int leaving, Real factor) {
                row.add_incident({{SetKind::PRIVATE, 0}, leaving}, factor * weight);
            };
            if (product == products.field) {
                const auto a = static_cast<std::size_t>(element);
                const Real area = t.area.at(a);
                if (!(area > 0.0)) {
                    return true;
                }
                const Real inv_area = 1.0 / area;
                t.field_row(
                    element, [&](int i, Real s) { row.add({{SetKind::IN, 0}, i}, (inv_area * s) * weight); },
                    [&](int l, Real s) { row.add({{SetKind::PRIVATE, 0}, l}, (inv_area * s) * weight); });
                if (t.uniform[a] != 0) {
                    laid(t.leaving_of[a], inv_area);
                }
                return true;
            }
            if (product == products.landed) {
                const auto a = static_cast<std::size_t>(state.patches->arriving_of(element));
                if (t.uniform.at(a) == 0 && t.area[a] > 0.0) {
                    laid(element, static_cast<Real>(state.patches->square_count()) / PI / t.area[a]);
                }
                return true;
            }
            // Without the correction the slopes are zero.
            return product == products.slopes;
        }

        Callback arrival_callback(const std::shared_ptr<FormulaState>& state) {
            Callback arrival;
            arrival.when = CallbackWhen::AFTER_SOLVE;
            arrival.takes = {CallbackTakes::IN_FIELD,         CallbackTakes::PRIVATE_SOLUTIONS,
                             CallbackTakes::RIGHT_HAND_SIDES, CallbackTakes::RELATION_LANDED,
                             CallbackTakes::INCIDENT,         CallbackTakes::RELATION_INCIDENT};
            arrival.products = {"arrival_field",        "neighbours",         "leaving_landed",
                                "correction_private",   "correction_out",     "correction_out_private",
                                "correction_out_other", "omitted_first_rays", "slopes",
                                "scattered_arrival",    "scattered_slopes",   "flight_exit_delta",
                                "diffuse_exit_mean"};
            arrival.run = [state](CellVectors& v) { run_arrival(*state, v); };
            if (state->counts.order == 0) {
                const auto place = [&](const char* name) {
                    return static_cast<int>(std::find(arrival.products.begin(), arrival.products.end(), name) -
                                            arrival.products.begin());
                };
                const RowProducts products{place("arrival_field"), place("leaving_landed"), place("slopes")};
                arrival.row = [state, products](int product, int element, Colour weight, Receiver& row) {
                    return arrival_row(*state, products, product, element, weight, row);
                };
            }
            return arrival;
        }

        // Before the solve: the frame says which private unknowns nothing can ever put light on (the
        // structurally dark ones), and the patches' supports are fixed by it (PatchSet::fix_support):
        // a reconstruction never reaches across the border of what can be lit and what cannot.
        Callback support_callback(const std::shared_ptr<FormulaState>& state) {
            Callback support;
            support.when = CallbackWhen::BEFORE_SOLVE;
            support.takes = {CallbackTakes::DARK};
            support.run = [state](CellVectors& v) {
                if (!state->fixable) {
                    throw std::logic_error("formula cell: the support before its operator");
                }
                state->fixable->fix_support(
                    std::vector<char>(v.dark_private.at(0).begin(), v.dark_private.at(0).end()));
                state->fixable->form_charts();
                state->fixable->neighbour_table(&state->neighbours);
            };
            return support;
        }

    }  // namespace

    void add_callbacks(const std::shared_ptr<FormulaState>& state, UnifiedCell* cell) {
        cell->callbacks.add("arrival", arrival_callback(state));
        cell->callbacks.add("support", support_callback(state));
        const std::vector<std::string> names = cell->callbacks.product_names();
        state->product_field = static_cast<int>(std::find(names.begin(), names.end(), "arrival_field") - names.begin());
        state->product_landed =
            static_cast<int>(std::find(names.begin(), names.end(), "leaving_landed") - names.begin());
        state->product_slopes = static_cast<int>(std::find(names.begin(), names.end(), "slopes") - names.begin());
    }

}  // namespace bolt::detail
