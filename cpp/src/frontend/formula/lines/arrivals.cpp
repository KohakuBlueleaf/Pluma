#include "arrivals.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/numerics.hpp"
#include "bolt/frontend/formula/formula_constants.hpp"

namespace bolt::detail::tables {

    namespace {

        using formula_constants::TEST_ULPS_PER_TERM;
        // Every this-many-th arrival of a collector is drawn again with another lattice shift for the
        // kind's own invariance test of the material's response.
        constexpr long MATERIAL_SHIFT_TEST_EVERY = 8;

    }  // namespace

    bool Arrivals::event_at(Collector& c, int piece, Vec3 point, Vec3 from, Vec3 travel, const Line* entering,
                            int start_piece, Answer* out) const {
        if (cell_.at != nullptr && *cell_.at) {
            return (*cell_.at)(piece, point, travel, entering ? -1 : start_piece, length(point - from), out);
        }
        Discard discard;
        Line line;
        Vec3 begin = from;
        if (entering) {
            line = *entering;
        } else {
            begin = 0.5 * (from + point);
            line.start = Line::Start::INSIDE;
            line.origin = begin;
            line.direction = travel;
        }
        line.carries = Line::Carries::LIGHT;
        line.weight = {1.0, 1.0, 1.0};
        ++c.probes;
        *out = cell_.lines.rays.answer(line, discard);
        if (out->kind != Answer::Kind::EVENT || static_cast<int>(out->visibility.key) != piece) {
            return false;
        }
        const Real expected = length(point - begin);
        return std::abs(out->distance - expected) <= numerics().pencil_distance_round * expected;
    }

    void Arrivals::add(Collector& c, const Arrival& arrival) const {
        c.arrivals += 1;
        // The arrival weights count only the arrivals the law answers (an arrival it gives no answer for is not
        // one of those the matrix is the mean over: its weight would stay in the denominator and the column
        // would lose that light with no entry in the ledger): it is added when the answer is known, never added
        // and taken out again (the net of the two is rounding, relative to the magnitudes that were added).
        const auto book = [&]() {
            c.booked.push_back({arrival.state, arrival.w, arrival.from_entry, c.gap});
            if (cell_.noting) {
                c.noted.push_back({arrival.piece, arrival.side, arrival.patch,
                                   arrival.entering ? -1 : arrival.start_piece, arrival.point, arrival.travel,
                                   length(arrival.point - arrival.other)});
            }
        };
        const Patch& P = cell_.patches.patch(arrival.patch);
        if (P.uniform) {
            book();
            return;
        }
        Answer ans;
        if (arrival.known) {
            ans = *arrival.known;
        } else if (!event_at(c, arrival.piece, arrival.point, arrival.other, arrival.travel, arrival.entering,
                             arrival.start_piece, &ans)) {
            c.law_lost += 1;
            return;
        }
        book();
        // The response's split BY SCALE (5.5): the narrow density lines go by lines where the
        // light comes from an in-entry (the relation carries them), so B_x holds the wide
        // density only; light from inside the cell has no lines that start there, so B_z
        // holds the whole response.
        // (the response's narrow lines are in `r.narrow`; the bit set the call also gives is
        // not read: formula_law.cpp writes it through the pointer whatever it is)
        std::uint32_t narrow_bits = 0;
        set_fine_reference(cell_.counts.report ? cell_.counts.fine_reference : 0);
        const Response r = respond_by_scale(cell_.lines.rays, ans.handle, ans.lines, cell_.counts.l_u, cell_.K,
                                            P.frame.m, &c.law_draws, &narrow_bits, nullptr, cell_.lobe);
        set_fine_reference(0);
        const Placed placed = place(c, arrival, r);
        // Where every lobe has a budget.
        if (r.all_known) {
            account(c, arrival, ans, r, placed);
        }
    }

    Arrivals::Placed Arrivals::place(Collector& c, const Arrival& arrival, const Response& r) const {
        const Piece& pc = cell_.pieces[static_cast<std::size_t>(arrival.piece)];
        Placed placed;
        for (const std::vector<LawLine>* set : {&r.branches, &r.density, &r.narrow}) {
            const bool density = set == &r.density;
            Real& mass = set == &r.branches ? c.mass_branches : density ? c.mass_wide : c.mass_narrow;
            for (const LawLine& line : *set) {
                mass += arrival.w * (line.weight.x + line.weight.y + line.weight.z) / 3.0;
                // R leaves by ray, not a patch state. A transmitting branch can
                // cross a boundary with no opposite-side leaving state at all.
                if (arrival.from_entry && !density) {
                    c.weighed.push_back({Weighed::Into::RAYS, arrival.state, 0, arrival.w * line.weight, c.gap});
                    placed.represented = placed.represented + line.weight;
                    // (the account only: where the line goes after the first event needs no state of this cell)
                    const int far_side = dot(line.direction, pc.frame.m) >= 0.0 ? 1 : -1;
                    const int far_patch = far_side == arrival.side
                                              ? arrival.patch
                                              : cell_.patches.find(arrival.piece, far_side, arrival.point, -1);
                    if (far_patch < 0 || cell_.patches.leaving_state(far_patch, line.direction) < 0) {
                        (far_patch < 0 ? c.first_rays_no_patch : c.first_rays_no_square) +=
                            arrival.w * (line.weight.x + line.weight.y + line.weight.z) / 3.0;
                    }
                    continue;
                }
                const int out_side = dot(line.direction, pc.frame.m) >= 0.0 ? 1 : -1;
                const int q = out_side == arrival.side ? arrival.patch
                                                       : cell_.patches.find(arrival.piece, out_side, arrival.point, -1);
                const int l = q >= 0 ? cell_.patches.leaving_state(q, line.direction) : -1;
                const Real line_mean = (line.weight.x + line.weight.y + line.weight.z) / 3.0;
                if (l >= 0) {
                    (arrival.from_entry ? c.x_to_states : c.z_to_states) += arrival.w * line_mean;
                } else {
                    (arrival.from_entry ? c.x_lost : c.z_lost) += arrival.w * line_mean;
                }
                if (l < 0) {
                    c.law_lost += 1;
                    placed.unrepresented = placed.unrepresented + line.weight;
                    // Why: the line leaves to the other side of the piece than the side met, where
                    // no patch holds its point (no state of that side), or it falls in no square of
                    // the patch that holds it.
                    (q < 0 ? c.unrepresented_no_patch : c.unrepresented_no_square) +=
                        arrival.w * (line.weight.x + line.weight.y + line.weight.z) / 3.0;
                    continue;
                }
                placed.represented = placed.represented + line.weight;
                const std::uint64_t key =
                    (static_cast<std::uint64_t>(l) << 32) | static_cast<std::uint32_t>(arrival.state);
                c.weighed.push_back({arrival.from_entry ? Weighed::Into::LAW_X : Weighed::Into::LAW, arrival.state, key,
                                     arrival.w * line.weight, c.gap});
            }
        }
        return placed;
    }

    void Arrivals::account(Collector& c, const Arrival& arrival, const Answer& ans, const Response& r,
                           const Placed& placed) const {
        const Piece& pc = cell_.pieces[static_cast<std::size_t>(arrival.piece)];
        const Real mean_excess = (r.excess.x + r.excess.y + r.excess.z) / 3.0;
        const Real mean_shortfall = (r.shortfall.x + r.shortfall.y + r.shortfall.z) / 3.0;
        const Colour lost = placed.unrepresented + r.loss;
        // The invariance test: an arrival whose response is represented whole (no draw dropped,
        // no budget without a draw, every line on a state: a lossless full-support response,
        // a white lossless material above all) has the same represented total, branches and
        // budgets, whatever the lattice's shift; a second shift is drawn for a share of the
        // arrivals and the totals compared.
        const bool whole = !(r.dropped.x > 0.0 || r.dropped.y > 0.0 || r.dropped.z > 0.0 || lost.x > 0.0 ||
                             lost.y > 0.0 || lost.z > 0.0);
        if (whole && ((arrival.state + c.arrivals) % MATERIAL_SHIFT_TEST_EVERY) == 0 && c.response_fault.empty()) {
            test_shift(c, arrival, ans, r);
        }
        // By material and lobe (printed under breport): the arrival weight and, per unit of it, the
        // budget, the draws' raw mean, what was stored, the dropped flux and the loss.
        for (const LobeReport& lobe_report : r.lobes) {
            LobeAccounts& acc = c.by_lobe[pc.material * 16 + std::min(lobe_report.line, 15)];
            const auto mean3 = [](Colour v) { return (v.x + v.y + v.z) / 3.0; };
            acc.weight += arrival.w;
            acc.budget += arrival.w * mean3(lobe_report.budget);
            acc.raw += arrival.w * mean3(lobe_report.raw_mean);
            acc.stored += arrival.w * mean3(lobe_report.stored);
            acc.dropped += arrival.w * mean3(lobe_report.dropped);
            acc.loss += arrival.w * mean3(lobe_report.loss);
            if (lobe_report.has_reference) {
                acc.reference_weight += arrival.w;
                acc.reference_budget += arrival.w * mean3(lobe_report.budget);
                acc.reference_value += arrival.w * mean3(lobe_report.reference);
            }
        }
        c.material_weight += arrival.w;
        c.material_excess += arrival.w * mean_excess;
        c.material_shortfall += arrival.w * mean_shortfall;
        c.material_loss += arrival.w * (lost.x + lost.y + lost.z) / 3.0;
        const Colour expected = r.branch_sum + r.budget;
        const Real top = std::max({expected.x, expected.y, expected.z});
        c.response_top = std::max(c.response_top, top);
        const Real tol = TEST_ULPS_PER_TERM *
                         static_cast<Real>(r.density.size() + r.narrow.size() + r.branches.size() + 4) *
                         std::numeric_limits<Real>::epsilon();
        const Colour gap = placed.represented + lost + r.dropped - expected;
        c.allowances.push_back({arrival.state, tol});
        if (c.response_fault.empty()) {
            if (!(top <= 1.0 + tol) || !(expected.x >= 0.0 && expected.y >= 0.0 && expected.z >= 0.0)) {
                c.response_fault = "the response of an arrival at state " + std::to_string(arrival.state) +
                                   " has branches and budgets summing to " + std::to_string(top) +
                                   " in a channel, above 1";
            } else if (!(std::abs(gap.x) <= tol && std::abs(gap.y) <= tol && std::abs(gap.z) <= tol)) {
                c.response_fault = "the response of an arrival at state " + std::to_string(arrival.state) +
                                   " represents " + std::to_string(placed.represented.x) + " and loses " +
                                   std::to_string(lost.x) + " of " + std::to_string(expected.x) + " (channel 0)";
            }
        }
    }

    void Arrivals::test_shift(Collector& c, const Arrival& arrival, const Answer& ans, const Response& r) const {
        const Patch& P = cell_.patches.patch(arrival.patch);
        const Vec2 other{Real(1.0) - NUMBER_SHIFT.x, Real(1.0) - NUMBER_SHIFT.y};
        std::uint32_t bits = 0;
        const Response second = respond_by_scale(cell_.lines.rays, ans.handle, ans.lines, cell_.counts.l_u, cell_.K,
                                                 P.frame.m, nullptr, &bits, nullptr, cell_.lobe, &other);
        const Colour total_second = stored_total(second);
        const Colour expected_whole = r.branch_sum + r.budget;
        // (the stored totals add up the weights of ALL the lines of the response: the branches, the
        // wide density lines and the lattice of every narrow lobe, so the terms are those lines)
        const Real tol_shift =
            TEST_ULPS_PER_TERM *
            static_cast<Real>(second.branches.size() + second.density.size() + second.narrow.size() + 4) *
            std::numeric_limits<Real>::epsilon();
        const bool second_whole = !(second.dropped.x > 0.0 || second.dropped.y > 0.0 || second.dropped.z > 0.0 ||
                                    second.loss.x > 0.0 || second.loss.y > 0.0 || second.loss.z > 0.0);
        // (the second lattice's lines may fall on no state: then the totals differ by what the
        // squares do not hold, which is the placement's loss, not the lattice's: compare only
        // the stored totals, which do not depend on where the lines go)
        if (second_whole && !(std::abs(total_second.x - expected_whole.x) <= tol_shift &&
                              std::abs(total_second.y - expected_whole.y) <= tol_shift &&
                              std::abs(total_second.z - expected_whole.z) <= tol_shift)) {
            c.response_fault = "the response of an arrival at state " + std::to_string(arrival.state) +
                               " stores a total of " + std::to_string(total_second.x) +
                               " (channel 0) with another lattice shift, " + std::to_string(expected_whole.x) +
                               " with the table's: a response with full support must not depend on the shift";
        }
    }

}  // namespace bolt::detail::tables
