#include "event_answers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <optional>

#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/material/medium.hpp"
#include "bolt/scene/base_colour.hpp"
#include "collision.hpp"

namespace bolt::detail {

    namespace {

        // A receiver that passes every item on and counts them (the items of the segment's in-scatter,
        // Answer::segment_row_items).
        struct CountingRow : Receiver {
            explicit CountingRow(Receiver& inner) : inner_(inner) {}
            void add(const Unknown& unknown, Colour weight) override {
                ++count;
                inner_.add(unknown, weight);
            }
            // The incident light goes on with the row (not counted: it is no item of the row).
            void add_incident(const Unknown& unknown, Colour incident) override {
                inner_.add_incident(unknown, incident);
            }
            int count = 0;

        private:
            Receiver& inner_;
        };

        // The numbers of the narrow lobes' lattice shift (the keyed uniforms of the answer's line).
        constexpr std::uint64_t PURPOSE_LATTICE_U = 41, PURPOSE_LATTICE_V = 42;

        Real mean_of(const Colour& c) {
            return (c.x + c.y + c.z) / 3.0;
        }

    }  // namespace

    EventAnswers::EventAnswers(std::shared_ptr<const FormulaState> state, RayPart base)
        : state_(std::move(state)), base_(std::move(base)),
          sigma_medium_(state_->medium != nullptr ? state_->medium->extinction : Real(0.0)) {
    }

    Answer EventAnswers::operator()(const Line& given, Receiver& row) const {
        Line line = given;
        if (line.start == Line::Start::LEAVE && line.handle.collision) {
            line.start = Line::Start::INSIDE;
        }
        Answer a = with_rows(line, row);
        // The medium's free flight is the ray form's own (the closed solids' intervals come from the
        // pieces the cell was made over, the flight from the line's key): it needs no patches, so a
        // cell whose field form was never expressed (a bare carrier, path tracing under the cell
        // contract) answers the same.
        if (line.rows || !(sigma_medium_ > 0.0)) {
            return a;
        }
        const Vec3 start = line.start == Line::Start::ENTER
                               ? state_->lines.geometry.faces[static_cast<std::size_t>(line.face)].point(line.st)
                               : line.origin;
        // The free flight is drawn in OPTICAL length (the medium does not exist inside a closed solid
        // that transmits): its geometric distance is the optical one plus the solids' intervals before it.
        Real flight = flight_distance(
            keyed_uniform(flight_key(line, start, state_->lines.geometry.reach()), 0, 0, PURPOSE_FLIGHT),
            sigma_medium_);
        std::vector<std::pair<Real, Real>> solids;
        state_->solid_intervals(start, line.direction, std::max<Real>(a.distance, 0.0), &solids);
        for (const auto& interval : solids) {
            if (flight < interval.first) {
                break;
            }
            flight += interval.second - interval.first;
        }
        a.drawn = true;
        if (!(flight < a.distance)) {
            return a;
        }
        Answer c;
        c.drawn = true;
        c.kind = Answer::Kind::EVENT;
        c.distance = flight;
        c.point = start + flight * line.direction;
        c.handle = collision_handle(c.point, line.direction);
        c.lines = 0;
        c.visibility = {c.point, {}, {}, 1, 0};
        return c;
    }

    Answer EventAnswers::with_rows(const Line& line, Receiver& row) const {
        Answer a = base_.answer(line, row);
        if (!state_->patches) {
            return a;
        }
        const FormulaState& st = *state_;
        const PatchSet& patches = *st.patches;
        const bool light = line.carries == Line::Carries::LIGHT;
        // Inside a closed solid that transmits the region's medium does not exist: no passage
        // weight, no collision row (the solid's own medium is the law's).
        const Real through = patches.sigma() > 0.0 ? cross_medium(line, a, row) : Real(1.0);
        // A walk that uses the rows: the line goes on with the weight e^(-sigma_t L) of the
        // passage, no draw (its collided part is the row); a walk by lines alone is given the
        // collisions by lines (the answer below) and its lines go on with the weight they had.
        const Real passage = line.rows ? through : 1.0;
        if (a.kind == Answer::Kind::PASS) {
            a.weight = passage * a.weight;
        } else if (a.kind == Answer::Kind::EMIT) {
            a.radiance = passage * a.radiance;
        } else if (a.kind == Answer::Kind::ENDED) {
            // A line ended by the work budget books the weight it had at its end: the medium's
            // passage up to there (the other answers' weights are scaled the same way).
            a.unresolved = passage * a.unresolved;
        }
        if (a.kind != Answer::Kind::EVENT) {
            return a;
        }
        if (a.value) {
            a.value = passage * *a.value;
        }
        a.handle.carried = passage;
        const Colour carried = through * line.weight;
        const int piece = static_cast<int>(a.visibility.key);
        const Piece& pc = st.pieces[static_cast<std::size_t>(piece)];
        const int entry_piece = pc.face >= 0 ? entry_piece_of(line, a, pc) : -1;
        const int side = a.visibility.side;
        const int p = patches.find(piece, side, a.point, entry_piece);
        a.place = p;
        a.patch_area = p >= 0 ? patches.patch(p).area : Real(0.0);
        const int n = a.lines;
        if (st.counts.report) {
            count_event(line, a, pc, entry_piece);
        }
        if (p < 0) {
            // No patch holds the point: the answer is the base's own, with the base's lines and
            // their numbering (the handle names no split: `line` gives the base's line i).
            return a;
        }
        a.handle.lines = n;
        const Event event{pc, piece, side, p, light, carried};
        if (!patches.patch(p).uniform) {
            answer_by_scale(line, a, event, row);
            return a;
        }
        const Colour rho = base_colour(
            *st.scene, pc.triangle,
            barycentric(st.scene->triangles[static_cast<std::size_t>(pc.triangle)].p, a.point + st.world_origin));
        a.lines = 0;
        if (light) {
            lay_light(line, a, event, rho, row);
        } else {
            read_arrival(a, event, rho, row);
        }
        return a;
    }

    Real EventAnswers::cross_medium(const Line& line, Answer& a, Receiver& row) const {
        const FormulaState& st = *state_;
        const Real sigma = st.patches->sigma();
        const bool light = line.carries == Line::Carries::LIGHT;
        const Vec3 start = line.start == Line::Start::ENTER
                               ? st.lines.geometry.faces[static_cast<std::size_t>(line.face)].point(line.st)
                               : line.origin;
        const Real length = std::max<Real>(a.distance, 0.0);
        // The passage has the optical length the row has: the segment's length less its
        // intervals inside a closed solid that transmits (write_medium_row's own rule).
        std::vector<std::pair<Real, Real>> solids;
        st.solid_intervals(start, line.direction, length, &solids);
        Real inside = 0.0;
        for (const auto& interval : solids) {
            inside += std::max<Real>(0.0, std::min(length, interval.second) - interval.first);
        }
        CountingRow counting(row);
        st.write_medium_row(start, line.direction, length, line.weight, light, counting);
        a.segment_row_items = counting.count;
        return std::exp(-sigma * std::max<Real>(length - inside, 0.0));
    }

    int EventAnswers::entry_piece_of(const Line& line, const Answer& a, const Piece& pc) const {
        const FormulaState& st = *state_;
        // The entry the line is in at the face: an in-entry when it enters the cell there,
        // an out-entry when it comes from inside (the locator says which numbering).
        bool leaves = false;
        const int in =
            st.locator->find(pc.face, st.lines.geometry.faces[static_cast<std::size_t>(pc.face)].coords(a.point),
                             line.direction, &leaves);
        return in < 0   ? -1
               : leaves ? st.entries->out_ref[static_cast<std::size_t>(in)].piece
                        : st.entries->in_ref[static_cast<std::size_t>(in)].piece;
    }

    void EventAnswers::count_event(const Line& line, const Answer& a, const Piece& pc, int entry_piece) const {
        const FormulaState& st = *state_;
        const int piece = static_cast<int>(a.visibility.key), side = a.visibility.side, p = a.place;
        ++st.events;
        if (p >= 0) {
            return;
        }
        ++st.events_no_patch;
        if (pc.face >= 0 && side < 0) {
            ++st.events_back_in_face;
        } else if (pc.face >= 0 && entry_piece < 0) {
            ++st.events_no_entry;
        } else if (pc.face >= 0) {
            ++st.events_border;
        } else {
            ++st.events_other;
        }
        std::lock_guard<std::mutex> guard(st.no_patch_lock);
        if (st.no_patch_shown < 6) {
            ++st.no_patch_shown;
            char buf[512];
            std::snprintf(buf, sizeof buf,
                          "    event at no patch: piece %d (face %d), side %+d, entry piece %d, line start "
                          "%d, point (%.6f %.6f %.6f), direction (%.4f %.4f %.4f)\n",
                          piece, pc.face, side, entry_piece, static_cast<int>(line.start), double(a.point.x),
                          double(a.point.y), double(a.point.z), double(line.direction.x), double(line.direction.y),
                          double(line.direction.z));
            st.no_patch_text += buf;
        }
    }

    // The light a line carries is put on the patches in the TABLES' BASIS: the
    // tables are made with the patches' indicator functions and balanced to their
    // areas, so the unknown of a patch is its mean (its measure the area) and the line's
    // light belongs to the patch it covers. HIT: the whole to the patch hit.
    // FOOTPRINT (the default): a line with a beam is split among the patches of the
    // same connected surface, side and material by the overlap of its footprint with
    // each (FormulaState::footprint_shares), so that a lattice of lines against the patches'
    // lattice does not beat into a grid, with the measure still the area; a line with
    // no beam is HIT. The read's reconstruction is NOT the transpose of this: it is a
    // post-process of the patch means.
    // WHERE the line's light is put: the patches and the share of it each takes (the shares sum
    // to one). The row (after the response) and the INCIDENT light (the light that arrives,
    // before the response) are written from this one list, so that they follow the same
    // distribution over the patches whatever the setting.
    EventAnswers::States EventAnswers::laid_shares(const Line& line, const Answer& a, int p) const {
        const FormulaState& st = *state_;
        const PatchSet& patches = *st.patches;
        std::vector<std::pair<int, Real>> where;
        if (st.counts.deposit == FormulaCounts::Deposit::FOOTPRINT) {
            st.footprint_shares(line, a, p, &where);
        } else if (st.counts.deposit == FormulaCounts::Deposit::WEIGHTS) {
            // WEIGHTS, a comparison value that mixes in a SECOND basis: the reconstruction's
            // weights over the patch and its neighbours on the same connected surface
            // (non-negative, summing to one over the support: the energy is the same), within
            // the border of one part of a face; the unknown's measure is then the integral of
            // the weight (Patch::measure of a set made by weights), so that a uniform light
            // gives a uniform field in that basis, which the tables are not made in. A
            // neighbour that is a side of squares has no arrival to hold this light: its
            // weight goes to the others by normalising over the uniform ones.
            std::vector<std::pair<int, Real>> support;
            patches.row_reconstruction(p, a.point, &support);
            Real held = 0.0;
            for (const auto& [r, w] : support) {
                held += patches.patch(r).uniform ? w : Real(0.0);
            }
            if (held > 0.0) {
                for (const auto& [r, w] : support) {
                    if (patches.patch(r).uniform) {
                        where.push_back({r, w / held});
                    }
                }
            }
        }
        if (where.empty()) {
            // HIT, a line with no beam, or no patch to share with: the whole to the patch hit.
            where.push_back({p, Real(1.0)});
        }
        return where;
    }

    void EventAnswers::lay_light(const Line& line, const Answer& a, const Event& event, Colour rho,
                                 Receiver& row) const {
        const PatchSet& patches = *state_->patches;
        const int p = event.patch;
        const Colour carried = event.carried;
        for (const auto& [r, share] : laid_shares(line, a, p)) {
            const Unknown laid{{SetKind::PRIVATE, 0}, patches.leaving_first(r)};
            // The albedo the share of the light is laid with: the row's weight on patch r is
            // the albedo AT THE PART OF THE FOOTPRINT ON r. The patch hit has the albedo at
            // the hit point, a one-point sample of its part (exact in expectation for a line
            // that falls inside the patch; at a TEXTURED SEAM, where the footprint reaches
            // across a change of colour, the sample is the colour of the hit side only, so it
            // is NOT used for the part on another patch). A
            // patch the footprint reaches but the line did not hit takes its OWN MEAN albedo
            // (Patch::rho, the mean over its open surface), the albedo B of its own column
            // holds, so no light is laid on r with the colour of another patch; the cost is that
            // on r the texture is the patch's mean, not the part's.
            const Colour albedo_on = r == p ? rho : patches.patch(r).rho;
            row.add(laid, share * (albedo_on * carried));
            row.add_incident(laid, share * carried);
        }
    }

    void EventAnswers::read_arrival(Answer& a, const Event& event, Colour rho, Receiver& row) const {
        const FormulaState& st = *state_;
        const PatchSet& patches = *st.patches;
        const int p = event.patch;
        const Colour carried = event.carried;
        a.flight_diffuse_row = !a.segment_row_items && !a.value && !st.patches->sigma();
        a.flight_chart = patches.patch(p).chart;
        a.repeatable_event = a.flight_diffuse_row && !a.lines && !a.handle.narrow;
        // The LINEAR reconstruction (5.5): the weights phi_r on `arrival_field` and
        // phi_r (x - c_r) on `slopes`, so that a linear field is read exactly. It is the
        // read's own post-process of the patches' means, not the transpose of the deposit.
        std::vector<PatchSet::Node> nodes;
        patches.reconstruction_nodes(p, a.point, &nodes);
        for (const PatchSet::Node& n : nodes) {
            const Colour weight = (n.phi / PI) * (rho * carried);
            row.add({{SetKind::PRODUCT, st.product_field}, patches.arriving_first(n.patch)}, weight);
            if (st.counts.order > 0 && (n.dx != 0.0 || n.dy != 0.0)) {
                row.add({{SetKind::PRODUCT, st.product_slopes}, 2 * patches.arriving_first(n.patch)}, n.dx * weight);
                row.add({{SetKind::PRODUCT, st.product_slopes}, 2 * patches.arriving_first(n.patch) + 1},
                        n.dy * weight);
            }
        }
    }

    void EventAnswers::answer_by_scale(const Line& line, Answer& a, const Event& event, Receiver& row) const {
        const FormulaState& st = *state_;
        const PatchSet& patches = *st.patches;
        const int p = event.patch, side = event.side, n = a.lines;
        const bool light = event.light;
        const Colour carried = event.carried;
        const Piece& pc = event.pc;
        // The response's split BY SCALE (5.5, formulation 9.1): the density lines whose lobe is
        // narrower than a direction square go on as the lines of their regular lattice (shifted
        // by the line's own key, so that neighbouring pixels do not share one set of directions:
        // grain, not copies); the wide ones are the field's, read and written through the
        // bilinear tent over the squares.
        std::uint32_t narrow = 0;
        int narrow_lines = 0;
        const Response response =
            respond_by_scale(base_, a.handle, n, st.counts.l_u, st.lines.geometry.K, patches.patch(p).frame.m, nullptr,
                             &narrow, &narrow_lines, st.lobe ? &st.lobe : nullptr);
        a.handle.narrow = narrow;
        if (narrow != 0 || !response.density.empty()) {
            a.patch = p;  // it answers light toward a direction, not by branches alone
        }
        if (narrow != 0) {
            const std::uint64_t key = flight_key(line, a.point, st.lines.geometry.reach());
            a.handle.shift = {keyed_uniform(key, 0, 0, PURPOSE_LATTICE_U), keyed_uniform(key, 0, 0, PURPOSE_LATTICE_V)};
            a.drawn = true;
        }
        a.lines = static_cast<int>(split_law(base_, a.handle, n).branches.size()) +
                  narrow_lines * st.counts.l_u * st.counts.l_u;
        a.handle.lattice = narrow_lines * st.counts.l_u * st.counts.l_u;
        a.flight_directional_row =
            !light && !a.segment_row_items && !a.value && !patches.sigma() && !response.density.empty();
        a.flight_chart = patches.patch(p).chart;
        a.repeatable_event = a.flight_directional_row && !a.lines && !a.handle.narrow;
        if (a.flight_directional_row && patches.patch(p).chart >= 0 &&
            std::all_of(response.density.begin(), response.density.end(),
                        [&](const auto& d) { return (dot(d.direction, pc.frame.m) >= 0 ? 1 : -1) == side; }) &&
            row.project(patches.patch(p).chart, a.point, -1.0 * line.direction, carried, response.density)) {
            return;
        }
        if (light) {
            if (st.counts.report) {
                count_response(response, carried);
            }
        } else {
            std::vector<std::pair<int, Real>> support;
            // The light the relation landed on this side's leaving states, toward the line's
            // origin: the leaving state of the square the reversed line leaves in, on the
            // patches of PatchSet::reconstruction (for a surface the patch alone).
            patches.reconstruction(p, a.point, &support);
            for (const auto& [r, w] : support) {
                const int s = patches.patch(r).uniform ? -1 : patches.leaving_state(r, -1.0 * line.direction);
                if (s >= 0) {
                    row.add({{SetKind::PRODUCT, st.product_landed}, s}, w * carried);
                }
            }
        }
        add_density(a, event, response, row);
    }

    void EventAnswers::count_response(const Response& response, Colour carried) const {
        const FormulaState& st = *state_;
        Real lines_weight = 0.0;
        for (const LawLine& d : response.branches) {
            lines_weight += mean_of(d.weight);
        }
        for (const LawLine& d : response.narrow) {
            lines_weight += mean_of(d.weight);
        }
        st.ev_total += mean_of(response.branch_sum + response.budget) * mean_of(carried);
        st.ev_lines += lines_weight * mean_of(carried);
    }

    void EventAnswers::add_density(const Answer& a, const Event& event, const Response& response, Receiver& row) const {
        const FormulaState& st = *state_;
        const PatchSet& patches = *st.patches;
        const int p = event.patch, piece = event.piece, side = event.side;
        const bool light = event.light;
        const Colour carried = event.carried;
        const Piece& pc = event.pc;
        const Real unit = static_cast<Real>(patches.square_count()) / PI;
        std::vector<std::pair<int, Real>> support;
        std::vector<std::pair<int, Real>> states;
        for (const LawLine& d : response.density) {
            const int out_side = dot(d.direction, pc.frame.m) >= 0.0 ? 1 : -1;
            const int q = out_side == side ? p : patches.find(piece, out_side, a.point, -1);
            if (q < 0) {
                // No patch on the far side (a one-sided surface's back, a point no patch holds): the line has
                // nowhere to go.
                if (st.counts.report) {
                    (light ? st.ev_rows_dropped : st.ev_radiance_dropped) += mean_of(d.weight * carried);
                }
                continue;
            }
            const Colour weight = d.weight * carried;
            if (light) {
                lay_density(d, q, weight, row);
                continue;
            }
            patches.reconstruction(q, a.point, &support);
            for (const auto& [r, w] : support) {
                if (st.counts.direction_tent) {
                    patches.tent(r, d.direction, false, &states);
                } else {
                    states.clear();
                    const int s0 = patches.arriving_state(r, d.direction);
                    if (s0 >= 0) {
                        states.push_back({s0, 1.0});
                    }
                }
                for (const auto& [s, tw] : states) {
                    row.add({{SetKind::PRODUCT, st.product_field}, s},
                            (w * tw * (patches.patch(r).uniform ? Real(1.0 / PI) : unit)) * weight);
                }
            }
        }
    }

    void EventAnswers::lay_density(const LawLine& d, int q, Colour weight, Receiver& row) const {
        const FormulaState& st = *state_;
        const PatchSet& patches = *st.patches;
        std::vector<std::pair<int, Real>> states;
        if (st.counts.direction_tent) {
            patches.tent(q, d.direction, true, &states);
        } else {
            states.clear();
            const int l = patches.leaving_state(q, d.direction);
            if (l >= 0) {
                states.push_back({l, 1.0});
            }
        }
        Real placed = 0.0;
        for (const auto& [l, tw] : states) {
            row.add({{SetKind::PRIVATE, 0}, l}, tw * weight);
            placed += tw;
        }
        if (st.counts.report) {
            st.ev_rows_states += placed * mean_of(weight);
            st.ev_rows_dropped += (1.0 - placed) * mean_of(weight);
        }
    }

}  // namespace bolt::detail
