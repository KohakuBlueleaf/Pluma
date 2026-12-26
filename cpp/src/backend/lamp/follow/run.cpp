#include "../follow.hpp"
#include "keys.hpp"
#include "rows.hpp"

#include "bolt/core/keyed.hpp"

namespace bolt {
    namespace lamp_detail {

        void Follower::run(Packet first, std::optional<std::uint64_t> entry_hint) {
            Rows rows(*this);
            stack_.clear();
            stack_.push_back(first);
            while (!stack_.empty()) {
                Packet p = stack_.back();
                stack_.pop_back();
                while (step(p, rows, entry_hint)) {
                }
            }
        }

        bool Follower::step(Packet& p, Rows& rows, std::optional<std::uint64_t> entry_hint) {
            if (p.at == Packet::At::EMPTY) {
                enter_from_empty(p);
            }
            if (cut(p)) {
                return false;
            }
            p.steps += 1;
            // The key of this answer is the line's and the cell's: it does not depend
            // on how many cells the line passed on the way (so the first segment may be
            // taken from a map and the line resumed at its first cell).
            const std::uint64_t answer_key = mix64(p.key ^ KEY_STEP ^ mix64(static_cast<std::uint64_t>(p.cell) + 1));
            ledger_.steps += 1;
            if (p.at == Packet::At::LEAVE && p.events > 0) {
                ++ledger_.dispatched;
            }
            const UnifiedCell& c = carrier_.cell(p.cell);
            const Vec3 local_direction = c.placement.to_local_direction(p.direction);
            const int in = label_entry(p, c, local_direction);
            // A cell that gives the field part only has the framework's table as its
            // ray part: a line is not carried through it (the lamp side lays it on
            // the in-entry, as on a cell with no ray part).
            const bool table_only = !tally_ && c.declaration.gives == Gives::FIELD_ONLY;
            if (!c.rays.present() || table_only) {
                lay_in(p, in);
                return false;
            }
            // A ray enters a cell that carries it: the crossing (not the entry a relation's
            // line STARTS in: that light is the field's, not a ray's).
            if (!tally_ && p.at == Packet::At::ENTER && in >= 0 && !p.first_visit) {
                cross(p.in_entry, p.weight);
            }
            const Line line = asked(p, c, local_direction, answer_key, entry_hint);
            const bool home_visit = kept_ && p.first_visit && p.cell == p.home;
            p.turned |= image_source;
            rows.begin(p.cell);
            rows.discard = home_visit;
            const Answer a = c.rays.answer(line, rows);
            record_incidence(p, rows, 1);
            const Visit visit{p, rows, c, line, a, answer_key, home_visit};
            switch (a.kind) {
                case Answer::Kind::ENDED:
                    if (a.unresolved.x > 0.0 || a.unresolved.y > 0.0 || a.unresolved.z > 0.0) {
                        // Ended by the cell's work budget (a line trapped in glass).
                        ledger_.unresolved = ledger_.unresolved + a.unresolved;
                        ledger_.unresolved_lines += 1;
                        ledger_.absorbed = ledger_.absorbed + (p.weight - a.unresolved);
                        break;
                    }
                    ledger_.absorbed = ledger_.absorbed + p.weight;
                    break;
                case Answer::Kind::EMIT:
                    ledger_.absorbed = ledger_.absorbed + p.weight;
                    break;
                case Answer::Kind::PASS:
                    return pass(visit);
                case Answer::Kind::EVENT:
                    event(visit, local_direction);
                    break;
            }
            return false;
        }

        void Follower::enter_from_empty(Packet& p) {
            // A line that starts in the empty space has no bundle: the live search.
            p.cell = -1;
            const Vec3 empty_from = p.point;
            leave(&p, -1, Vec2{});
            advance_beam(&p, empty_from);
            if (p.at == Packet::At::ENTER) {
                ledger_.entered = ledger_.entered + p.weight;
            } else if (p.at == Packet::At::SINK && p.first == Packet::First::WORLD_IN) {
                tally_->miss = tally_->miss + p.weight;
                p.first = Packet::First::NONE;
            }
        }

        bool Follower::cut(const Packet& p) {
            if (p.at == Packet::At::SINK) {
                ledger_.sink = ledger_.sink + p.weight;
                return true;
            }
            if (!(largest(p.weight) > 0.0)) {
                return true;
            }
            if (largest(p.weight) <= p.cut_at) {
                ledger_.cut = ledger_.cut + p.weight;
                ledger_.cut_by_weight += 1;
                return true;
            }
            if (p.events >= counts_.max_events || p.steps >= counts_.max_steps) {
                ledger_.cut = ledger_.cut + p.weight;
                ledger_.cut_by_count += 1;
                return true;
            }
            return false;
        }

        int Follower::label_entry(Packet& p, const UnifiedCell& c, Vec3 local_direction) {
            // The in-entry that holds the point and direction of a line that
            // enters: the tally counts its flux, the sequences name it, a cell with
            // no ray part is landed in.
            int in = -1;
            // A cell with no ray part of its own (or one that gives the field part
            // only: the framework's table is its ray part) holds the light that
            // enters it in its bins (5.1): the tally's particle is mixed and FIELD
            // from the in-entry on, and leaves the cell as FIELD.
            if (tally_ && p.at == Packet::At::ENTER &&
                (!c.rays.present() || c.declaration.gives == Gives::FIELD_ONLY)) {
                p.mixed = true;
                p.field_share = 1.0;
                p.lamp_part = 0.0;
                p.visit_mixed = true;
                // The light laid in such a cell is the field's: all of it is w_F (the model's rays
                // in -> field block of such a cell is its laid-in light, which has no exit to book at).
                p.wf = p.wf + p.wrl + p.wu;
                p.wrl = Colour{};
                p.wu = Colour{};
            }
            if (tally_ && p.at == Packet::At::ENTER) {
                p.emit_field = false;
                p.enter_wf = p.wf;
                p.enter_wrl = p.wrl;
                p.enter_wu = p.wu;
                p.enter_total = p.weight;
            }
            if (p.at == Packet::At::ENTER) {
                in = locators_[static_cast<std::size_t>(p.cell)]->find(p.face, p.st, local_direction);
                p.in_entry =
                    in < 0 ? -1
                           : scene_.numbering.in_global[static_cast<std::size_t>(p.cell)][static_cast<std::size_t>(in)];
                if (p.first == Packet::First::WORLD_IN) {
                    tally_->crossing(p.in_entry, p.weight);
                    p.first = Packet::First::NONE;
                }
                if (tally_ && in >= 0) {
                    std::vector<Colour>& flux = p.mixed ? tally_->after : tally_->before;
                    const std::size_t g = static_cast<std::size_t>(p.in_entry);
                    flux[g] = flux[g] + p.weight;
                    tally_->field[g] = tally_->field[g] + p.field_share * p.weight;
                    tally_->ray[g] = tally_->ray[g] + (1.0 - p.field_share) * p.weight;
                }
            }
            return in;
        }

        void Follower::lay_in(const Packet& p, int in) {
            if (p.at != Packet::At::ENTER) {
                // A cell with no ray part gives no answer to a line that
                // starts inside it or leaves an event: the line ends.
                ledger_.absorbed = ledger_.absorbed + p.weight;
                return;
            }
            // It lands in the in-entry that holds its point and direction.
            if (in < 0) {
                ledger_.lost = ledger_.lost + p.weight;
                return;
            }
            if (!tally_) {
                // Light laid on an in-entry of a cell with no ray part: no cell's answer
                // writes it, and it has no incident light (a side of squares, whose
                // arrival is by direction, Receiver::add_incident).
                const std::size_t g = static_cast<std::size_t>(p.in_entry);
                touch(unknowns_ + g);
                buffer_[unknowns_ + g] = buffer_[unknowns_ + g] + p.weight;
                if (!p.mixed) {
                    land(p, p.weight);
                }
            }
            ledger_.laid_in = ledger_.laid_in + p.weight;
        }

        Line Follower::asked(const Packet& p, const UnifiedCell& c, Vec3 local_direction, std::uint64_t answer_key,
                             std::optional<std::uint64_t> entry_hint) const {
            Line line;
            line.carries = Line::Carries::LIGHT;
            line.weight = p.weight;
            line.key = answer_key;
            line.rows = !tally_;
            line.direction = local_direction;
            // The footprint the line stands for at its start in this cell (zero for a line
            // that has had an event or a turn, or has no lattice cell).
            line.beam_u = c.placement.to_local_direction(p.beam_u);
            line.beam_v = c.placement.to_local_direction(p.beam_v);
            line.beam_growth_u = c.placement.to_local_direction(p.beam_growth_u);
            line.beam_growth_v = c.placement.to_local_direction(p.beam_growth_v);
            switch (p.at) {
                case Packet::At::ENTER:
                    line.start = Line::Start::ENTER;
                    line.face = p.face;
                    line.st = p.st;
                    if (p.steps == 1) {
                        line.visibility_hint = entry_hint;
                    }
                    break;
                case Packet::At::INSIDE:
                    line.start = Line::Start::INSIDE;
                    line.origin = c.placement.to_local(p.point);
                    break;
                case Packet::At::LEAVE:
                    line.start = Line::Start::LEAVE;
                    line.handle = p.handle;
                    line.origin = c.placement.to_local(p.point);
                    break;
                case Packet::At::EMPTY:
                case Packet::At::SINK:
                    break;
            }
            return line;
        }

        void Follower::record_incidence(const Packet& p, const Rows& rows, Real multiplier) {
            if (!counts_.want_flight || event_records_ || kept_ != p.before_response())
                return;
            for (const auto& [j, v] : rows.incident_written) {
                if (kept_)
                    straight.emplace_back(j, multiplier * v);
                else
                    after.emplace_back(j, multiplier * v);
            }
        }

        bool Follower::pass(const Visit& visit) {
            const auto& [p, rows, c, line, a, answer_key, home_visit] = visit;
            const bool turns = !continues_straight(line, a.direction);
            if (turns) {
                p.turned = true;
            }
            const Vec3 d = turns ? c.placement.to_world_direction(a.direction) : p.direction;
            ledger_.passes += 1;
            ledger_.absorbed = ledger_.absorbed + (p.weight - a.weight);
            // A line of the lamp end or the relation that took a field-law line
            // in this cell: its exit is shared (ray_share).
            const bool exits_held = !tally_ && p.held;
            if (home_visit) {
                // The line leaves the cell it entered unmixed.
                kept_exit_ = kept_exit_ + a.weight;
                if (home_exits_) {
                    keep_home_exit(visit, turns);
                    return false;
                }
            }
            if (tally_) {
                label_exit(visit, d);
            } else if (exits_held) {
                hold_exit(visit, d);
                return false;
            } else {
                // A ray leaves the cell: the crossing.
                const int out = locators_[static_cast<std::size_t>(p.cell)]->find(a.face, a.st, a.direction);
                if (out >= 0) {
                    cross(scene_.numbering.out_global[static_cast<std::size_t>(p.cell)][static_cast<std::size_t>(out)],
                          a.weight);
                }
            }
            p.weight = a.weight;
            pass_to_next(p, c.placement.to_world(a.point), d, a.face, a.st, turns);
            return true;
        }

        void Follower::keep_home_exit(const Visit& visit, bool turns) {
            const auto& [p, rows, c, line, a, answer_key, home_visit] = visit;
            const int out = locators_[static_cast<std::size_t>(p.cell)]->find(a.face, a.st, a.direction);
            HomeExit rec;
            rec.p = p;
            rec.p.weight = a.weight;
            rec.p.point = c.placement.to_world(a.point);
            rec.local_direction = a.direction;
            rec.pass_from = p.point;
            rec.turns = turns;
            rec.face = a.face;
            rec.st = a.st;
            rec.out =
                out < 0 ? -1
                        : scene_.numbering.out_global[static_cast<std::size_t>(p.cell)][static_cast<std::size_t>(out)];
            home_exits_->push_back(std::move(rec));
        }

        void Follower::label_exit(const Visit& visit, Vec3 d) {
            const auto& [p, rows, c, line, a, answer_key, home_visit] = visit;
            // The rays-only walk: count the crossing, with its label: the
            // same ray share as the stages that carry the light. After a
            // field-law event in this visit, the part of the particle that is
            // still the lamp end's is shared by the lamp end's share (its
            // field part is the first exit, what S stands for) and the rest by
            // the cell's own (the builder's beam); with none, the particle is
            // RAY where the cell's unmixed light is rays, else as it was.
            const int out = locators_[static_cast<std::size_t>(p.cell)]->find(a.face, a.st, a.direction);
            const int g =
                out < 0 ? -1
                        : scene_.numbering.out_global[static_cast<std::size_t>(p.cell)][static_cast<std::size_t>(out)];
            if (p.first == Packet::First::HOME_OUT && p.source == p.cell) {
                tally_->crossing(g, a.weight);
                p.first = Packet::First::NONE;
            }
            Real f = p.field_share, first = 0.0;
            // The model's share of lines for light that entered this visit as field (r_f)
            // and as the lamp's rays (r_r): after a field-law event the cell's own share and
            // the lamp end's share; with none the cell passes it on whole (a chosen cell:
            // field in -> rays out) or keeps it as it was (field stays field, rays stay rays).
            Real r_f = 0.0, r_r = 1.0;
            if (p.visit_mixed) {
                const int in_face = in_face_of(p);
                const Real rc = out >= 0 && cell_share_ ? cell_share_->at(p.cell, out, in_face)
                                                        : ray_share(setting_, true, nullptr, 0.0);
                Real rl = 0.0;
                if (p.lamp_part > 0.0) {
                    rl = g >= 0 && lamp_share_ ? lamp_share_->at(p.source, p.stage, g, in_face)
                                               : ray_share(setting_, true, nullptr, 0.0);
                    p.stage += 1;
                }
                // The landing rule: the line goes on whole by the fine content of the
                // in-entry it lands on, f_land + (1 - f_land) r.
                const Real land = landing_ && g >= 0 && scene_.table.can_continue(g)
                                      ? landing_fine(p.cell, a.face, a.st, c.placement.to_world(a.point), d, p.key)
                                      : Real(0.0);
                rl = land + (1.0 - land) * rl;
                const Real rc_eff = land + (1.0 - land) * rc;
                first = (1.0 - rl) * p.lamp_part;
                f = first + (1.0 - rc_eff) * (1.0 - p.lamp_part);
                p.lamp_part *= rl;
                r_f = rc_eff;
                r_r = rl;
            } else if (chosen_ && static_cast<std::size_t>(p.cell) < chosen_->size() &&
                       (*chosen_)[static_cast<std::size_t>(p.cell)]) {
                f = 0.0;
                r_f = 1.0;
            }
            if (p.emit_field && !p.visit_mixed) {
                r_r = 0;
            }
            p.emit_field = false;
            book_blocks(p, g, a.weight, r_f, r_r);
            if (g >= 0) {
                const std::size_t gi = static_cast<std::size_t>(g);
                std::vector<Colour>& flux = p.mixed ? tally_->after : tally_->before;
                flux[gi] = flux[gi] + a.weight;
                tally_->first[gi] = tally_->first[gi] + first * a.weight;
                tally_->field[gi] = tally_->field[gi] + f * a.weight;
                tally_->ray[gi] = tally_->ray[gi] + (1.0 - f) * a.weight;
            }
            p.held = false;
            p.field_share = f;
            p.visit_mixed = false;
        }

        void Follower::book_blocks(Packet& p, int g, Colour leaving, Real r_f, Real r_r) {
            // The four blocks of this visit (the weights it entered with, kept until the
            // exit; beta the visit's throughput): FF = beta (1 - r_f) w_F, FR = beta r_f w_F,
            // RF = beta (1 - r_r) w_R, RR = beta r_r w_R; the light that entered as lines
            // that came from field (wu) is booked as a total only.
            const Colour beta = channel_ratio(leaving, p.enter_total);
            const Colour bf = beta * p.enter_wf, br = beta * p.enter_wrl, bu = beta * p.enter_wu;
            const Colour b_ff = (1.0 - r_f) * bf, b_fr = r_f * bf;
            const Colour b_rf = (1.0 - r_r) * br, b_rr = r_r * br;
            if (g >= 0) {
                const std::size_t gk = static_cast<std::size_t>(g);
                tally_->ff[gk] = tally_->ff[gk] + b_ff;
                tally_->fr[gk] = tally_->fr[gk] + b_fr;
                tally_->rf[gk] = tally_->rf[gk] + b_rf;
                tally_->rr[gk] = tally_->rr[gk] + b_rr;
                tally_->unsplit[gk] = tally_->unsplit[gk] + bu;
            }
            p.wf = b_ff + b_rf;
            p.wrl = b_rr;
            p.wu = b_fr + bu;
        }

        void Follower::hold_exit(const Visit& visit, Vec3 d) {
            const auto& [p, rows, c, line, a, answer_key, home_visit] = visit;
            const int out = locators_[static_cast<std::size_t>(p.cell)]->find(a.face, a.st, a.direction);
            if (out < 0) {
                ledger_.lost = ledger_.lost + a.weight;
                return;
            }
            const int g = scene_.numbering.out_global[static_cast<std::size_t>(p.cell)][static_cast<std::size_t>(out)];
            if (records_) {
                // Stopped at the exit: the stage shares it.
                ExitRecord r;
                r.p = p;
                r.p.point = c.placement.to_world(a.point);
                r.p.direction = d;
                r.p.weight = a.weight;
                r.face = a.face;
                r.st = a.st;
                r.out_local = out;
                r.out = g;
                r.local_direction = a.direction;
                r.in_face = in_face_of(p);
                records_->push_back(std::move(r));
                return;
            }
            // With no stage to share it, the whole line is the field's (r = 0).
            touch(static_cast<std::size_t>(g));
            buffer_[static_cast<std::size_t>(g)] = buffer_[static_cast<std::size_t>(g)] + a.weight;
            ledger_.s_exits = ledger_.s_exits + a.weight;
        }

        void Follower::event(const Visit& visit, Vec3 local) {
            const auto& [p, rows, c, line, a, answer_key, home_visit] = visit;
            ledger_.events += 1;
            const bool has_row = rows.calls > 0;
            // The event is field and rays at once: the row keeps (1 - r), the
            // field-law line goes on with r as a never-mixed line.
            Real event_r = 0.0;
            if (!tally_ && !home_visit && !p.mixed && has_row && c.rays.line && p.shared_events < counts_.event_depth) {
                event_r = event_share(p, a, local);
            }
            Colour event_taken{};
            if (event_r > 0.0) {
                event_taken = rows.give_back(event_r);
                record_incidence(p, rows, -event_r);
                ledger_.event_given = ledger_.event_given + event_taken;
            }
            if (!tally_ && !home_visit) {
                ledger_.s_rows = ledger_.s_rows + rows.sum;
                if (!p.mixed && has_row) {
                    land(p, rows.sum);
                }
            }
            Colour carried{};
            if (c.rays.line) {
                // The ray lines (i < n) always; the field-law line (i = n)
                // too when it is not stood for by a row (the tally's rows are
                // not asked: its particle draws among every line).
                const int last =
                    home_visit ? a.lines - 1 : (tally_ || !has_row || event_r > 0.0 ? a.lines : a.lines - 1);
                lines_.clear();
                // The place in `lines_` of the field-law line (-1: not among them).
                int field_law = -1;
                const bool event_line_made = draw_lines(visit, last, event_r, event_taken, &field_law);
                if (event_r > 0.0 && !event_line_made) {
                    // The event's field-law line was not drawn (no weight): what the rows
                    // gave back stays the field's, counted, never lost.
                    rows.restore(event_r);
                    record_incidence(p, rows, event_r);
                    ledger_.event_restored = ledger_.event_restored + event_taken;
                    ledger_.s_rows = ledger_.s_rows + event_taken;
                    // The restored weight is the field's after all: it lands where the
                    // rest of the row did (the landing was booked before the restore).
                    if (!p.mixed) {
                        land(p, event_taken);
                    }
                }
                choose_lines(p, answer_key, &field_law);
                carried = send_lines(p, home_visit, field_law);
            }
            if (home_visit) {
                // What took a field-law line in the cell it entered (or was
                // absorbed there) is the MIXED block's, not carried.
                dropped_ = dropped_ + (p.weight - carried);
            } else {
                ledger_.absorbed = ledger_.absorbed + (p.weight - (tally_ ? Colour{} : rows.sum) - carried);
            }
        }

        Real Follower::event_share(const Packet& p, const Answer& a, Vec3 local) {
            // By need: the arriving bundle's unevenness over the patch's bin and the
            // receivers' spread, by ray_share as an exit's share (the table of the
            // pilot pass, make_event_shares); the counts' constant is a forced
            // value for comparison only.
            Real event_r = counts_.event_share;
            if (event_shares_ != nullptr || event_records_ != nullptr) {
                Vec2 event_st;
                const int piece = event_piece(p.cell, a.point, local, &event_st);
                if (piece >= 0) {
                    if (event_records_ != nullptr) {
                        event_records_->push_back({p.cell, piece,
                                                   event_bundle_ + p.shared_events * EVENT_BUNDLE_PER_DEPTH, event_st,
                                                   p.weight});
                    }
                    if (event_shares_ != nullptr) {
                        event_r = event_shares_->at(p.cell, piece);
                    }
                }
            }
            return event_r;
        }

        bool Follower::draw_lines(const Visit& visit, int last, Real event_r, Colour event_taken, int* field_law) {
            const auto& [p, rows, c, line, a, answer_key, home_visit] = visit;
            bool event_line_made = false;
            for (int i = 0; i <= last; ++i) {
                const std::uint64_t purpose = PURPOSE_LINE + 2 * i;
                const Vec2 u{keyed_uniform(counts_.stream, 0, answer_key, purpose),
                             keyed_uniform(counts_.stream, 0, answer_key, purpose + 1)};
                const LineDraw d = c.rays.line(a.handle, i, u);
                ledger_.line_draws += 1;
                if (!(largest(p.weight * d.weight) > 0.0)) {
                    continue;
                }
                Packet child = p;
                // A line after an event has no footprint.
                child.beam_u = child.beam_v = child.beam_growth_u = child.beam_growth_v = Vec3{};
                child.at = Packet::At::LEAVE;
                child.point = c.placement.to_world(d.origin);
                const bool straight = i < a.lines && continues_straight(line, d.direction);
                child.turned |= !straight;
                child.direction = straight ? p.direction : c.placement.to_world_direction(d.direction);
                if (!straight && !p.mixed && !tally_ && (i < a.lines || event_r > 0)) {
                    note_turn(&child, p.cell);
                }
                child.handle = a.handle;
                child.weight = p.weight * d.weight;
                child.events = p.events + 1;
                child.key = mix64(answer_key ^ (KEY_LINE * (i + 1)));
                if (i == a.lines && event_r > 0.0) {
                    // The ray share of the event's field law: it goes on as a
                    // line like the event's ray lines (not mixed, not held), and
                    // carries EXACTLY the weight the rows gave back.
                    child.weight = event_taken;
                    child.shared_events = p.shared_events + 1;
                    event_line_made = true;
                } else if (i == a.lines) {
                    *field_law = static_cast<int>(lines_.size());
                }
                lines_.push_back(std::move(child));
            }
            return event_line_made;
        }

        void Follower::choose_lines(const Packet& p, std::uint64_t answer_key, int* field_law) {
            // The lines of an event (6.5): a particle of the tally, and a
            // line that was not the heaviest of an event of its chain, takes
            // ONE of them, drawn in proportion to their weights (the largest
            // channel) and carrying their sum; any other line goes on by all
            // of them, the heaviest as itself and the others as lines that
            // take one.
            if (lines_.size() > 1) {
                if (tally_ || p.one_line) {
                    Real total = 0.0;
                    for (const Packet& l : lines_) {
                        total += largest(l.weight);
                    }
                    Real u = total * keyed_uniform(counts_.stream, 0, answer_key, PURPOSE_ONE_LINE);
                    std::size_t k = 0;
                    for (; k + 1 < lines_.size(); ++k) {
                        if (u < largest(lines_[k].weight)) {
                            break;
                        }
                        u -= largest(lines_[k].weight);
                    }
                    Packet one = std::move(lines_[k]);
                    one.weight = (total / largest(one.weight)) * one.weight;
                    *field_law = *field_law == static_cast<int>(k) ? 0 : -1;
                    lines_.clear();
                    lines_.push_back(std::move(one));
                    ledger_.drawn += 1;
                } else {
                    std::size_t heaviest = 0;
                    for (std::size_t k = 1; k < lines_.size(); ++k) {
                        if (largest(lines_[k].weight) > largest(lines_[heaviest].weight)) {
                            heaviest = k;
                        }
                    }
                    for (std::size_t k = 0; k < lines_.size(); ++k) {
                        lines_[k].one_line = k != heaviest;
                    }
                }
            }
        }

        Colour Follower::send_lines(const Packet& p, bool home_visit, int field_law) {
            Colour carried{};
            for (std::size_t k = 0; k < lines_.size(); ++k) {
                Packet& child = lines_[k];
                if (static_cast<int>(k) == field_law) {
                    // The light enters the field here: the line is
                    // mixed and stays in this cell.
                    if (!p.mixed && !tally_) {
                        land(p, child.weight);
                    }
                    child.mixed = true;
                    child.visit_mixed = true;
                    child.held = tally_ ? (!p.mixed || p.held) : true;
                }
                carried = carried + child.weight;
                if (home_visit && home_rays_) {
                    home_rays_->push_back(child);
                } else {
                    stack_.push_back(child);
                }
            }
            return carried;
        }

    }  // namespace lamp_detail
}  // namespace bolt
