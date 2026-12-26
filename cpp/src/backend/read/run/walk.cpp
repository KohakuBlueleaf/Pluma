#include "event.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/channels/channels.hpp"
#include "bolt/backend/read/rule.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "count_by_cell.hpp"

namespace bolt {

    using namespace line_keys;

    namespace {

        class Discard : public Receiver {
        public:
            void add(const Unknown&, Colour) override {}
        };

    }  // namespace

    Reader::Walk::Walk(const Reader& reader, Packet p, Run& r, bool bare)
        : reader_(reader), p_(std::move(p)), r_(r), bare_(bare), pushing_(r.lookup && reader.options_.push > 0),
          e_(bare                   ? std::numeric_limits<Real>::infinity()
             : pushing_ || r.lookup ? Real(0.0)
                                    : reader.options_.e),
          st_(bare ? r.scratch : *r.stats), n_sources_(reader.connector_.sources().size()),
          view_index_(std::exchange(p_.direction_sample, -1)) {
    }

    Colour Reader::Walk::run() {
        Discard discard;
        for (;;) {
            if ((p_.at == Packet::At::EMPTY && !enter_next()) || cut() || ends_at_entry()) {
                return light_;
            }
            // LEAVE is a new directed request. ENTER after a crossing is not.
            // Count here, after weight and depth rejection, also for in-place turns.
            if (p_.at == Packet::At::LEAVE) {
                ++st_.outgoing_walks;
            }
            p_.steps += 1;
            p_.key = mix64(p_.key ^ KEY_STEP);
            st_.steps += 1;
            st_.tail_steps += p_.ray_only ? 1 : 0;
            const int cell = p_.cell;
            const UnifiedCell& c = reader_.carrier_.cell(cell);
            const Real of_hit = hit_share(cell);
            Line line = asked(c);
            // A cell that gives the field part only has declared that its light is its bins
            // (the stand-in ray part the framework binds to it is for e = 0, the rays-only
            // equivalent): at any finite e a line that meets it is read like a cell with no
            // ray part, the e rule not asked.
            const bool bins_only = (e_ > 0.0 || r_.lookup) && c.declaration.gives == Gives::FIELD_ONLY;
            if (!c.rays.present() || bins_only) {
                read_faces(cell, line);
                return light_;
            }
            LookupRow lookup_row;
            // A cell whose light the solution does not hold has nothing a row could name, and may never have made what
            // it writes one from: it is asked for its lines alone (a medium's collisions are then drawn events).
            const bool rows = reader_.known(cell) && r_.lookup;
            Receiver& receiver = rows ? static_cast<Receiver&>(lookup_row) : static_cast<Receiver&>(discard);
            line.rows = rows;
            const Answer a = c.rays.answer(line, receiver);
            if (r_.tally != nullptr) {
                r_.tally->random = r_.tally->random || a.drawn;
            }
            if (r_.probe && p_.reader && !bare_ && a.kind == Answer::Kind::EVENT && a.lines > 0) {
                r_.receiver->branched = true;
            }
            if (a.kind != Answer::Kind::PASS) {
                p_.shell_pending = false;
            }
            if (p_.slots_only && a.kind != Answer::Kind::EVENT && a.kind != Answer::Kind::PASS) {
                return light_;
            }
            if (a.kind != Answer::Kind::PASS) {
                view_index_ = -1;
            }
            switch (a.kind) {
                case Answer::Kind::ENDED:
                    read_segment(lookup_row, cell, a);
                    if (a.unresolved.x > 0.0 || a.unresolved.y > 0.0 || a.unresolved.z > 0.0) {
                        // Ended by the cell's work budget (a line trapped in glass): counted, and its flux booked:
                        // the pixel's share of the line times the weight the answer says it still carried.
                        st_.unresolved_lines += 1;
                        st_.unresolved_weight = st_.unresolved_weight + p_.share * a.unresolved;
                    }
                    return light_;
                case Answer::Kind::EMIT:
                    read_segment(lookup_row, cell, a);
                    if (reader_.counted(p_, cell) && !taken_by_map(p_, cell)) {
                        light_ = light_ + p_.share * (of_hit * a.radiance);
                        note(p_, of_hit * a.radiance);
                    }
                    return light_;
                case Answer::Kind::PASS:
                    read_segment(lookup_row, cell, a);
                    if (!cross(cell, c, line, a)) {
                        return light_;
                    }
                    continue;
                case Answer::Kind::EVENT:
                    break;
            }
            if (!Event(*this, cell, line, a, lookup_row, of_hit).take()) {
                return light_;
            }
        }
    }

    bool Reader::Walk::shell_stop(int cell, int face, Vec2 st_face, Vec3 direction, bool incoming) {
        const auto& sol = *reader_.in_.solution;
        if (face < 0 || !reader_.locators_[cell] || sol.d_pos.empty() || sol.d_dir.empty()) {
            return false;
        }
        const auto& num = reader_.in_.scene->numbering;
        const auto& entries = incoming ? num.in_global[cell] : num.out_global[cell];
        if (entries.empty()) {
            return false;
        }
        auto& count = incoming ? st_.shell_in : st_.shell_out;
        ++count.locate;
        const int local = reader_.locators_[cell]->find(face, st_face, direction);
        if (local < 0 || std::size_t(local) >= entries.size()) {
            return false;
        }
        const auto index = std::size_t(entries[local]);
        if (index >= sol.d_dir.size() || index >= sol.d_pos.size()) {
            return false;
        }
        ++count.valid;
        const Colour b = p_.weight * reader_.radiance(sol, cell, incoming, local);
        const Real light = largest(b);
        const Real variation = largest(p_.weight * (sol.d_pos[index] + sol.d_dir[index]));
        if (!(light > 0 && variation >= 0 && 2 * variation < light)) {
            return false;
        }
        const Real probability = std::max(Real(1) / reader_.options_.shell, 2 * variation / light);
        const Colour base = p_.share * b;
        // Before drawing, test the worst possible continuation (black).
        // If the accrued light cannot cover the control subtraction, trace
        // exactly instead. This leaves the conditional mean unchanged.
        ++count.trials;
        p_.shell_pending = false;
        if (r_.tally) {
            r_.tally->random = true;
        }
        if (uniform(p_, SHELL_DRAW) >= probability) {
            ++count.skipped;
            light_ = light_ + base;
            return true;
        }
        light_ = light_ + (1 - Real(1) / probability) * base;
        p_.share /= probability;
        return false;
    }

    bool Reader::Walk::selected(Packet& child) {
        // The bare result controls a nonlinear read/continue decision.
        // It must not depend on which branches survive in the estimator.
        if (bare_) {
            return true;
        }
        const Real prob = branch_survival(largest(child.weight), child.branch_gain, reader_.options_.branch_target,
                                          numerics().walk_cut_weight);
        if (prob < 1) {
            ++st_.branch_trials;
            if (r_.tally != nullptr) {
                r_.tally->random = true;
            }
            if (uniform(child, BRANCH_DRAW) >= prob) {
                ++st_.branch_skips;
                return false;
            }
            child.branch_gain /= prob;
            child.share /= prob;
        }
        return true;
    }

    bool Reader::Walk::taken_by_map(const Packet& q, int cell_index) const {
        if (!q.mapped_taken) {
            return false;
        }
        const std::vector<int>& mc = reader_.lights_.mapped_cells();
        return std::find(mc.begin(), mc.end(), cell_index) != mc.end();
    }

    void Reader::Walk::note(const Packet& q, Colour found) {
        if (q.ray_only && q.tail_entry >= 0 && !bare_) {
            st_.tail_light.resize(static_cast<std::size_t>(reader_.in_.scene->numbering.entry_count), 0.0);
            st_.tail_light[static_cast<std::size_t>(q.tail_entry)] += q.share * (found.x + found.y + found.z);
        }
    }

    Reader::RowRead Reader::Walk::read_field(const LookupRow& row, int at, const Answer& a) {
        if (!bare_ && r_.tally != nullptr && reader_.held(at) == ReadInputs::PARTLY_KNOWN) {
            ReadStats apart;
            const Colour open = reader_.read_row(row, at, a, *reader_.in_.unanswered, &apart).field;
            st_.unknown_events += largest(open) > 0.0 ? 1 : 0;
            r_.tally->unknown = r_.tally->unknown + p_.share * open;
        }
        return reader_.read_row(row, at, a, *reader_.in_.solution, &st_);
    }

    bool Reader::Walk::enter_next() {
        st_.empty_stretches += 1;
        CarrierHit h;
        const auto* projected = p_.leaves ? nullptr : r_.view.look_up(reader_.carrier_, p_, view_index_);
        view_index_ = -1;
        if (projected) {
            h = *projected;
        }
        // A line that left a cell by a face into the empty space asks the frame's channels for the
        // region it enters next; they answer as the live search would, or ask it (exposed_hit).
        const int left_by = std::exchange(pass_face_, -1);
        const bool listed =
            !projected && !p_.leaves && left_by >= 0 && reader_.in_.channels &&
            reader_.in_.channels->bound_to(reader_.carrier_, reader_.in_.scene) &&
            reader_.in_.channels->exposed_hit({p_.cell, left_by, pass_st_, p_.point, p_.direction, p_.key}, h);
        if (p_.leaves ||
            (projected || listed ? h.cell < 0
                                 : !reader_.carrier_.first_region(p_.point, p_.direction, p_.cell, p_.key, &h))) {
            // A line that has left every region is the empty space's: its ray
            // part is asked (start INSIDE); with no empty space the line ends.
            if (p_.slots_only) {
                return false;
            }
            if (reader_.empty_ >= 0 && reader_.carrier_.cell(reader_.empty_).rays.present()) {
                const UnifiedCell& em = reader_.carrier_.cell(reader_.empty_);
                Line out;
                out.start = Line::Start::INSIDE;
                out.carries = Line::Carries::RADIANCE;
                out.weight = p_.weight;
                out.key = p_.key;
                out.origin = em.placement.to_local(p_.point);
                out.direction = em.placement.to_local_direction(p_.direction);
                Discard row;
                const Answer a = em.rays.answer(out, row);
                if (a.kind == Answer::Kind::EMIT && reader_.counted(p_, reader_.empty_) &&
                    !taken_by_map(p_, reader_.empty_)) {
                    light_ = light_ + p_.share * a.radiance;
                    note(p_, a.radiance);
                }
            }
            return false;
        }
        p_.since += h.distance;
        p_.at = Packet::At::ENTER;
        p_.cell = h.cell;
        p_.face = h.face;
        p_.st = h.st;
        p_.point = h.point;
        return true;
    }

    bool Reader::Walk::cut() {
        if (!(largest(p_.weight) > 0.0)) {
            return true;
        }
        if (largest(p_.weight) <= numerics().walk_cut_weight) {
            st_.cut_by_weight += 1;
            return true;
        }
        if (p_.events >= reader_.event_limit() || p_.steps >= reader_.options_.max_steps) {
            st_.cut_by_count += 1;
            st_.cut_weight = st_.cut_weight + p_.share * p_.weight;
            return true;
        }
        return false;
    }

    bool Reader::Walk::ends_at_entry() {
        if (p_.shell_pending && p_.at == Packet::At::ENTER) {
            p_.shell_pending = false;
            const auto& dst = reader_.carrier_.cell(p_.cell);
            if (!dst.source.present() && dst.declaration.gives != Gives::FIELD_ONLY && dst.rays.present() &&
                shell_stop(p_.cell, p_.face, p_.st, dst.placement.to_local_direction(-p_.direction), false)) {
                return true;
            }
        }
        return false;
    }

    Real Reader::Walk::hit_share(int cell) const {
        const bool split_hit = p_.hit_share != 1 && std::binary_search(reader_.surface_sources_.begin(),
                                                                       reader_.surface_sources_.end(), cell);
        return p_.hit_density >= 0 && reader_.lamps_by_place_->shared(cell)
                   ? reader_.lamps_by_place_->kept(cell, p_.hit_from, p_.hit_density)
               : split_hit ? p_.hit_share
                           : Real(1);
    }

    Line Reader::Walk::asked(const UnifiedCell& c) {
        Line line;
        line.carries = Line::Carries::RADIANCE;
        line.weight = p_.weight;
        line.key = p_.key;
        line.direction = c.placement.to_local_direction(p_.direction);
        switch (p_.at) {
            case Packet::At::ENTER:
                line.start = Line::Start::ENTER;
                line.face = p_.face;
                line.st = p_.st;
                line.visibility_hint = r_.entry_hint;
                r_.entry_hint.reset();
                break;
            case Packet::At::INSIDE:
                line.start = Line::Start::INSIDE;
                line.origin = c.placement.to_local(p_.point);
                break;
            case Packet::At::LEAVE:
                line.start = Line::Start::LEAVE;
                line.handle = p_.handle;
                line.origin = c.placement.to_local(p_.point);
                break;
            case Packet::At::EMPTY:
                break;
        }
        return line;
    }

    void Reader::Walk::read_faces(int cell, const Line& line) {
        if (p_.ray_only || p_.slots_only) {
            // A ray-only line ends at a cell with no ray part, or that gives the
            // field only: it has no never-mixed light, what it would take there
            // is in the field it has read.
            return;
        }
        if (!reader_.known(cell)) {
            st_.unknown_events += 1;
            if (!bare_ && r_.tally != nullptr) {
                r_.tally->unknown = r_.tally->unknown + p_.share * p_.weight;
            }
            return;
        }
        st_.field_only_ends += 1;
        // A cell with no ray part has no edges: a line that entered it reads its
        // out-field, the radiance leaving by the out-entry that holds the point
        // and the direction back along the line, and ends. Its picture is the
        // bins' mean: constant over an out-entry's piece and square.
        if (p_.at == Packet::At::ENTER) {
            const int local =
                reader_.locators_[static_cast<std::size_t>(cell)]->find(p_.face, p_.st, -1.0 * line.direction);
            if (local >= 0) {
                if (r_.lookup) {
                    if (!bare_ && r_.tally != nullptr && reader_.held(cell) == ReadInputs::PARTLY_KNOWN) {
                        r_.tally->unknown = r_.tally->unknown +
                                            reader_.face_value(*reader_.in_.unanswered, cell, p_.face, p_.st,
                                                               -1.0 * line.direction, p_.share * p_.weight, nullptr);
                    }
                    light_ = light_ + reader_.face_read(cell, p_.face, p_.st, -1.0 * line.direction,
                                                        p_.share * p_.weight, bare_ ? nullptr : r_.tally);
                    bump(st_.face_by_cell, cell, static_cast<std::size_t>(reader_.carrier_.count()));
                } else {
                    light_ =
                        light_ + p_.share * (p_.weight * reader_.radiance(*reader_.in_.solution, cell, false, local));
                }
                st_.table_reads += 1;
            } else {
                // No out-entry holds the point and the direction: nothing is read, and it is counted.
                st_.face_unheld += 1;
            }
        } else {
            // The line starts inside a cell that has no ray part (a camera inside it): it reads
            // nothing there (a picture of a cell's own inside is not defined), counted.
            st_.face_unheld += 1;
        }
    }

    void Reader::Walk::read_segment(const LookupRow& lookup_row, int cell, const Answer& a) {
        if (!p_.slots_only && r_.lookup && !bare_ && !lookup_row.items.empty()) {
            light_ = light_ + p_.share * read_field(lookup_row, cell, a).field;
            st_.segment_rows += 1;
        }
    }

    bool Reader::Walk::cross(int cell, const UnifiedCell& c, const Line& line, const Answer& a) {
        const bool straight = continues_straight(line, a.direction);
        const Vec3 d = straight ? p_.direction : c.placement.to_world_direction(a.direction);
        const Vec3 pw = c.placement.to_world(a.point);
        if (!straight) {
            // The line is turned: what the last event took (a connection, a map) no longer
            // stands for what it meets.
            p_.connected = false;
            p_.mapped_taken = false;
            p_.hit_share = 1;
            p_.hit_density = -1;
        }
        p_.since += length(pw - p_.point);
        p_.weight = a.weight;
        if (p_.shell_pending) {
            if (!straight || !p_.connected || p_.steps >= reader_.options_.max_steps ||
                p_.events >= reader_.event_limit() || !(largest(p_.weight) > numerics().walk_cut_weight)) {
                p_.shell_pending = false;
            } else if (shell_stop(cell, a.face, a.st, -a.direction, true)) {
                return false;
            }
        }
        // A line reads the field only while it is connected: its unreflected
        // light was taken by connection and nothing has turned it since.
        if (!p_.slots_only && p_.reader && !p_.ray_only && p_.connected && reader_.connectable_ && e_ > 0.0 &&
            !read_by_rule(cell, a)) {
            return false;
        }
        p_.point = pw;
        p_.direction = d;
        const Across x = reader_.carrier_.across(cell, a.face, p_.point, p_.key);
        if (!straight || x.cell >= 0) {
            view_index_ = -1;
        }
        if (x.cell >= 0) {
            p_.at = Packet::At::ENTER;
            p_.cell = x.cell;
            p_.face = x.face;
            p_.st = x.st;
        } else {
            p_.at = Packet::At::EMPTY;
            pass_face_ = a.face;
            pass_st_ = a.st;
        }
        return true;
    }

    bool Reader::Walk::read_by_rule(int cell, const Answer& a) {
        const int local = reader_.locators_[static_cast<std::size_t>(cell)]->find(a.face, a.st, -1.0 * a.direction);
        if (local < 0) {
            st_.unreadable += 1;
        } else {
            const CellEntries& en = reader_.in_.scene->cell_entries[static_cast<std::size_t>(cell)];
            const std::size_t li = static_cast<std::size_t>(local);
            const int global = reader_.in_.scene->numbering.in(static_cast<std::size_t>(cell), li);
            const Real area = en.pieces[static_cast<std::size_t>(en.in_ref[li].piece)].area;
            const std::size_t g = static_cast<std::size_t>(global);
            const Colour dp = reader_.in_.solution->d_pos.empty() ? Colour{} : reader_.in_.solution->d_pos[g];
            const Colour dd = reader_.in_.solution->d_dir.empty() ? Colour{} : reader_.in_.solution->d_dir[g];
            const Colour w = ratio(p_.weight, p_.origin_weight);
            if (reads_entry(e_, w, p_.since / std::sqrt(area), dp, dd, p_.lref)) {
                light_ = light_ + p_.share * (p_.weight * reader_.radiance(*reader_.in_.solution, cell, true, local));
                st_.reads += 1;
                // The CLASSICAL lines read (the sources as rays): the field holds mixed light
                // only, so the never-mixed light that arrives along this line is carried on
                // by the line as a ray-only line (unless the lamp side's channels say no
                // such light lands on this entry: the short cut).
                if (reader_.options_.skip_ray_only && !reader_.in_.never_mixed_landed.empty() &&
                    !(reader_.in_.never_mixed_landed[g] > 0.0)) {
                    st_.tail_skipped += 1;
                    return false;
                }
                p_.ray_only = true;
                p_.tail_entry = global;
            } else {
                st_.refused += 1;
                std::vector<long>& by_cell = dir_alone_refuses(e_, w, dd, p_.lref) ? st_.refused_dir : st_.refused_pos;
                by_cell.resize(static_cast<std::size_t>(reader_.carrier_.count()), 0);
                by_cell[static_cast<std::size_t>(cell)] += 1;
            }
        }
        return true;
    }

}  // namespace bolt
