#include "walk.hpp"

#include <algorithm>
#include <utility>

#include "bolt/backend/channels/channels.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/query_counts.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt::front {

    void World::Walk::run() {
        while (!stack_.empty()) {
            const Packet next = stack_.back();
            stack_.pop_back();
            run_ = static_cast<int>(out_.runs.size());
            out_.runs.push_back(
                {next.from, next.divisor, static_cast<std::uint32_t>(out_.steps.size()), run_ + 1, next.marks});
            follow(next);
        }
    }

    void World::Walk::follow(Packet p) {
        int view_index = std::exchange(p.direction_sample, -1);
        left_by_ = -1;
        if (p.to_cut) {
            p.to_cut = false;
            cut(p);
        }
        for (;;) {
            if (p.at == Packet::At::EMPTY && !cross_empty(p, std::exchange(view_index, -1))) {
                return;
            }
            if (!(largest(p.weight) > 0.0)) {
                return;
            }
            if (largest(p.weight) <= numerics().walk_cut_weight) {
                ++st_.cut_by_weight;
                return;
            }
            if (p.events >= w_.event_limit_ || p.steps >= w_.options_.max_steps) {
                ++st_.cut_by_count;
                return;
            }
            const int i = p.cell;
            const UnifiedCell& c = cell(i);
            if (p.past_cut && std::find(passed_.begin(), passed_.end(), i) != passed_.end()) {
                Line line;
                line.direction = c.placement.to_local_direction(p.direction);
                RayExit exit;
                if (!ray_exit(c.geometry, c.placement.to_local(p.point), line.direction, exit)) {
                    return;
                }
                Answer straight;
                straight.kind = Answer::Kind::PASS;
                straight.face = exit.face;
                straight.st = exit.st;
                straight.point = exit.point;
                straight.direction = line.direction;
                straight.weight = p.weight;
                pass(p, line, straight);
                view_index = -1;
                continue;
            }
            if (p.crossing_ahead && p.at == Packet::At::ENTER) {
                p.crossing_ahead = false;
                if (!c.source.present() && c.declaration.gives != Gives::FIELD_ONLY && c.rays.present()) {
                    crossing(p, i, p.face, p.st, c.placement.to_local_direction(-p.direction), false);
                }
            }
            // A line that leaves an event is a new request, one that enters after a crossing is not.
            st_.outgoing_walks += p.at == Packet::At::LEAVE ? 1 : 0;
            ++p.steps;
            p.key = mix64(p.key ^ KEY_STEP);
            ++st_.steps;
            Line line;
            line.carries = Line::Carries::RADIANCE;
            line.weight = p.weight;
            line.key = p.key;
            line.direction = c.placement.to_local_direction(p.direction);
            if (p.at == Packet::At::ENTER) {
                line.start = Line::Start::ENTER;
                line.face = p.face;
                line.st = p.st;
                line.visibility_hint = std::exchange(entry_hint_, std::nullopt);
            } else {
                line.start = p.at == Packet::At::INSIDE ? Line::Start::INSIDE : Line::Start::LEAVE;
                line.handle = p.handle;
                line.origin = c.placement.to_local(p.point);
            }
            // A cell that gives the field part only has declared that its light is its bins, whatever ray part the
            // framework bound to it.
            if (!c.rays.present() || c.declaration.gives == Gives::FIELD_ONLY) {
                end_on_face(p, line);
                return;
            }
            // A cell whose light is not solved may never have made what it writes a row from: it is asked for its lines
            // alone.
            line.rows = known(i);
            const auto row_first = static_cast<std::uint32_t>(out_.weights.size());
            if (question_ != nullptr) {
                question_->chart = -1;
            }
            RowNotes notes(line.rows ? &out_.weights : nullptr, question_);
            const Answer a = c.rays.answer(line, notes);
            random_ = random_ || a.drawn;
            st_.rows_written += out_.weights.size() > row_first ? 1 : 0;
            wrote(p, a, row_first);
            if (a.kind == Answer::Kind::EVENT) {
                p.crossing_ahead = false;
                view_index = -1;
                if (!event(p, line, a, row_first)) {
                    return;
                }
                continue;
            }
            // The light a medium scatters into the segment crossed, whatever ended it.
            row(i, row_first, out_.weights.size() - row_first, Row::Kind::SEGMENT, a.point);
            if (a.kind == Answer::Kind::PASS) {
                pass(p, line, a);
                if (p.at == Packet::At::ENTER || !continues_straight(line, a.direction)) {
                    view_index = -1;
                }
                continue;
            }
            if (a.kind == Answer::Kind::EMIT) {
                if (counts_light(p, i)) {
                    light(hit_share(p, i) * a.radiance);
                }
            } else if (a.unresolved.x > 0.0 || a.unresolved.y > 0.0 || a.unresolved.z > 0.0) {
                // Ended by the cell's work budget (a line trapped in glass): counted, with the weight it still carried.
                ++st_.unresolved_lines;
                st_.unresolved_weight = st_.unresolved_weight + p.share * a.unresolved;
            }
            return;
        }
    }

    bool World::Walk::cross_empty(Packet& p, int view_index) {
        ++st_.empty_stretches;
        CarrierHit h;
        const int left_by = std::exchange(left_by_, -1);
        bool found = false;
        if (!p.leaves) {
            const Channels* channels = w_.in_.channels;
            if (const CarrierHit* seen = view_.look_up(w_.carrier_, p, view_index)) {
                h = *seen;
                found = h.cell >= 0;
            } else if (left_by >= 0 && channels != nullptr && channels->bound_to(w_.carrier_, w_.in_.scene) &&
                       channels->exposed_hit({p.cell, left_by, left_at_, p.point, p.direction, p.key}, h)) {
                found = h.cell >= 0;
            } else {
                found = w_.carrier_.first_region(p.point, p.direction, p.cell, p.key, &h);
            }
        }
        if (found) {
            p.at = Packet::At::ENTER;
            p.cell = h.cell;
            p.face = h.face;
            p.st = h.st;
            p.point = h.point;
            return true;
        }
        // The line has left every region: it is the empty space's, whose ray part gives the environment.
        const int e = w_.empty_;
        if (e >= 0 && cell(e).rays.present()) {
            const UnifiedCell& empty = cell(e);
            Line line;
            line.start = Line::Start::INSIDE;
            line.carries = Line::Carries::RADIANCE;
            line.weight = p.weight;
            line.key = p.key;
            line.origin = empty.placement.to_local(p.point);
            line.direction = empty.placement.to_local_direction(p.direction);
            RowNotes none(nullptr);
            const Answer a = empty.rays.answer(line, none);
            if (a.kind == Answer::Kind::EMIT && counts_light(p, e)) {
                light(a.radiance);
            }
        }
        return false;
    }

    void World::Walk::end_on_face(const Packet& p, const Line& line) {
        if (!known(p.cell)) {
            unknown(p.weight);
            return;
        }
        ++st_.field_only_ends;
        if (p.at == Packet::At::ENTER) {
            step(Step::Kind::FACE, out_.faces.size());
            out_.faces.push_back({p.cell, p.face, p.st, -1.0 * line.direction, p.weight});
        } else {
            // The line starts inside such a cell (a camera inside it): a picture of its inside is not defined.
            ++st_.face_unheld;
        }
    }

    void World::Walk::pass(Packet& p, const Line& line, const Answer& a) {
        const UnifiedCell& c = cell(p.cell);
        const bool straight = continues_straight(line, a.direction);
        if (!straight) {
            // What the last event took of the sources no longer stands for what the turned line meets.
            p.connected = false;
            p.mapped_taken = false;
            p.past_cut = false;
            p.hit_share = 1;
            p.hit_density = -1;
            p.direction = c.placement.to_world_direction(a.direction);
        }
        p.weight = a.weight;
        if (p.crossing_ahead) {
            if (!straight || !p.connected || p.steps >= w_.options_.max_steps || p.events >= w_.event_limit_ ||
                !(largest(p.weight) > numerics().walk_cut_weight)) {
                p.crossing_ahead = false;
            } else {
                crossing(p, p.cell, a.face, a.st, -a.direction, true);
            }
        }
        p.point = c.placement.to_world(a.point);
        const Across x = w_.carrier_.across(p.cell, a.face, p.point, p.key);
        if (x.cell >= 0) {
            p.at = Packet::At::ENTER;
            p.cell = x.cell;
            p.face = x.face;
            p.st = x.st;
        } else {
            p.at = Packet::At::EMPTY;
            left_by_ = a.face;
            left_at_ = a.st;
        }
    }

    void World::Walk::crossing(const Packet& p, int i, int face, Vec2 st, Vec3 direction, bool incoming) {
        const auto c = static_cast<std::size_t>(i);
        const CellEntries& entries = w_.in_.scene->cell_entries[c];
        const int count = incoming ? entries.in_count() : entries.out_count();
        if (face < 0 || !w_.locators_[c] || count == 0) {
            return;
        }
        const int entry = w_.locators_[c]->find(face, st, direction);
        step(Step::Kind::CROSSING, out_.crossings.size());
        out_.crossings.push_back({i, entry < count ? entry : -1, incoming, p.weight, uniform(p, SHELL_DRAW)});
    }

    void World::Walk::own_light(const Packet& p, const Answer& a, Part part) {
        // What a medium emits no connection has taken.
        if (a.value && (a.handle.collision || counts_light(p, p.cell))) {
            light(hit_share(p, p.cell) * *a.value, part);
        }
    }

    Real World::Walk::branch(const Packet& p, const Line& line, const Answer& a, const Event& e) {
        const UnifiedCell& c = cell(p.cell);
        const int lobes = w_.options_.lobes, count = a.handle.lattice;
        Real floor = -1;
        // A lobe's lattice goes on whole the first time the path meets one; after that one line of it.
        for (GoesOn g :
             lines_that_go_on(c.rays.line ? a.lines : 0, count, p.lattice_spent, uniform(p, PURPOSE_LATTICE_PICK))) {
            // Of a lattice larger than `lobes` one line a stratum goes on, with the stratum's multiplicity.
            if (g.of_lattice && !p.lattice_spent && lobes > 0 && count > lobes) {
                const int j = g.index - (a.lines - count);
                const auto groups = static_cast<std::int64_t>(lobes);
                const auto group = ((static_cast<std::int64_t>(j) + 1) * groups - 1) / count;
                const int begin = static_cast<int>(group * count / groups);
                const int size = static_cast<int>((group + 1) * count / groups) - begin;
                if (j - begin != static_cast<int>(mix64(p.key ^ mix64(KEY_LATTICE + group)) % size)) {
                    continue;
                }
                g.factor = static_cast<Real>(size);
            }
            ++st_.chain_lines;
            random_ = true;
            Packet child = slot(p, line, a, e, g, floor);
            if (!sharp_split(a.lines, count, g.index) || survives(child)) {
                stack_.push_back(child);
            }
        }
        return floor;
    }

    World::Packet World::Walk::slot(const Packet& p, const Line& line, const Answer& a, const Event& e, const GoesOn& g,
                                    Real& floor) {
        const UnifiedCell& c = cell(p.cell);
        const std::uint64_t purpose = PURPOSE_LINE + 2 * g.index;
        const Vec2 u{uniform(p, purpose), uniform(p, purpose + 1)};
        if (auto* q = query_counts()) {
            ++q->slots;
        }
        const LineDraw d = c.rays.line(a.handle, g.index, u);
        // A straight slot inherits what the last event took of the sources; any turn starts anew.
        const bool straight = continues_straight(line, d.direction);
        Packet child = p;
        child.at = Packet::At::LEAVE;
        child.from = run_;
        child.divisor = 1;
        child.point = c.placement.to_world(d.origin);
        child.direction = straight ? p.direction : c.placement.to_world_direction(d.direction);
        child.handle = a.handle;
        child.weight = g.factor * (p.weight * d.weight);
        child.lattice_spent = p.lattice_spent || g.of_lattice;
        child.connected = straight && p.connected;
        child.past_cut = straight && p.past_cut;
        child.mapped_taken = straight && p.mapped_taken;
        child.key = mix64(p.key ^ (KEY_LINE * (g.index + 1)));
        const Lamps::SlotShare share = w_.lamps_.line_share(c, e, g, d.direction, floor);
        child.hit_share = share.taken ? share.hit_share : straight ? p.hit_share : Real(1);
        child.hit_density = share.taken ? share.density : straight ? p.hit_density : Real(-1);
        child.hit_from = share.density >= 0 ? e.point : p.hit_from;
        if (share.taken) {
            open_slot(p, e, g, child.key, floor);
        }
        return child;
    }

    // One of several sharp branches goes on by a draw where its weight is small; the survivor's share grows, its weight
    // stays, so that no later cut and no answer of a cell sees the draw.
    bool World::Walk::survives(Packet& child) {
        const Real probability = branch_survival(largest(child.weight), child.branch_gain, w_.options_.branch_target,
                                                 numerics().walk_cut_weight);
        if (probability < 1) {
            ++st_.branch_trials;
            random_ = true;
            if (uniform(child, BRANCH_DRAW) >= probability) {
                ++st_.branch_skips;
                return false;
            }
            child.branch_gain /= probability;
            child.divisor = probability;
            child.share /= probability;
        }
        return true;
    }

}  // namespace bolt::front
