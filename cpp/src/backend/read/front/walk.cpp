#include "walk.hpp"

#include <algorithm>
#include <utility>

#include "bolt/backend/channels/channels.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/query_counts.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt::front {

    namespace {

        // The lines of the narrow lobes of a camera event that go on where the lobes are over half of its response in a
        // channel (a structural count).
        constexpr int LOBE_LINES = 8;

    }  // namespace

    void World::Walk::run() {
        while (!stack_.empty()) {
            const Packet next = stack_.back();
            stack_.pop_back();
            run_ = static_cast<int>(out_.runs.size());
            out_.runs.push_back(
                {next.from, next.divisor, static_cast<std::uint32_t>(out_.steps.size()), run_ + 1, next.marks});
            begins(next);
            follow(next);
        }
    }

    void World::Walk::begins(const Packet& p) {
        if (st_.heard == nullptr) {
            return;
        }
        HeardLine line;
        line.event = st_.heard->event;
        line.run = run_;
        line.from = p.from;
        line.marks = p.marks;
        line.cell = p.cell;
        line.handle = p.handle;
        line.origin = p.point;
        line.direction = p.direction;
        line.weight = p.weight;
        line.divisor = p.divisor;
        st_.heard->lines.push_back(line);
    }

    void World::Walk::comes_to(HeardLine::End end, int i, const Answer& a, std::size_t row) {
        if (st_.heard == nullptr || st_.heard->lines.empty() ||
            st_.heard->lines.back().end != HeardLine::End::NOTHING) {
            return;
        }
        HeardLine& line = st_.heard->lines.back();
        line.end = end;
        line.end_cell = i;
        line.side = a.visibility.side;
        line.key = a.visibility.key;
        line.point = cell(i).placement.to_world(a.point);
        line.row = static_cast<int>(row);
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
            line.rows = asks_rows_ && known(i);
            const auto row_first = static_cast<std::uint32_t>(out_.weights.size());
            if (question_ != nullptr) {
                question_->chart = -1;
            }
            RowNotes notes(line.rows ? &out_.weights : nullptr, question_);
            const Answer a = c.rays.answer(line, notes);
            p.travelled += a.distance;
            random_ = random_ || a.drawn;
            st_.rows_written += out_.weights.size() > row_first ? 1 : 0;
            wrote(p, a, row_first);
            if (a.kind == Answer::Kind::EVENT) {
                p.crossing_ahead = false;
                view_index = -1;
                comes_to(HeardLine::End::EVENT, i, a, out_.weights.size() - row_first);
                if (!event(p, line, a, row_first)) {
                    return;
                }
                continue;
            }
            // The light a medium scatters into the segment crossed, whatever ended it.
            row(i, row_first, out_.weights.size() - row_first, Row::Kind::SEGMENT, a.point);
            if (a.kind == Answer::Kind::PASS) {
                if (largest(a.radiance) > 0 && counts_light(p, i)) {
                    light(hit_share(p, i) * a.radiance);
                }
                pass(p, line, a);
                if (p.at == Packet::At::ENTER || !continues_straight(line, a.direction)) {
                    view_index = -1;
                }
                continue;
            }
            if (a.kind == Answer::Kind::EMIT) {
                comes_to(HeardLine::End::EMISSION, i, a, 0);
                emitted(p, i, hit_share(p, i) * a.radiance);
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
            p.travelled += length(h.point - p.point);
            p.cell = h.cell;
            p.face = h.face;
            p.st = h.st;
            p.point = h.point;
            return true;
        }
        // The line has left every region: it is the empty space's, whose ray part gives the environment.
        leaves(p);
        if (st_.heard != nullptr && !st_.heard->lines.empty() &&
            st_.heard->lines.back().end == HeardLine::End::NOTHING) {
            st_.heard->lines.back().end = HeardLine::End::WORLD;
        }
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
                const std::size_t at = out_.light.size();
                light(a.radiance);
                if (p.through_lobe_of >= 0 && out_.light.size() > at) {
                    brought_sky(at, p.through_lobe_of);
                }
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
            p.way = after(p.way, Turn::SHARP);
            p.through_lobe_of = -1;
            p.last_event = p.cell;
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
        if (a.value && a.handle.collision) {
            light(hit_share(p, p.cell) * *a.value, part);
        } else if (a.value) {
            emitted(p, p.cell, hit_share(p, p.cell) * *a.value, part);
        }
    }

    int World::Walk::lobe_lines(const Packet& p, const Answer& a, int first, int count) const {
        const RayPart& rays = cell(p.cell).rays;
        Colour lobes{}, others{};
        for (int i = 0; i < first + count; ++i) {
            Colour& part = i < first ? others : lobes;
            part = part + drawn(p, a, i).weight;
        }
        // The broad part by a few lines of the event's law.
        constexpr int SIDE = 2;
        for (int k = 0; k < SIDE * SIDE; ++k) {
            const Vec2 u{(static_cast<Real>(k % SIDE) + Real(0.5)) / SIDE,
                         (static_cast<Real>(k / SIDE) + Real(0.5)) / SIDE};
            others = others + (Real(1) / (SIDE * SIDE)) * rays.line(a.handle, a.lines, u).weight;
        }
        return lobes.x > others.x || lobes.y > others.y || lobes.z > others.z ? LOBE_LINES : 1;
    }

    Real World::Walk::branch(const Packet& p, const Line& line, const Answer& a, const Event& e) {
        const int lines = cell(p.cell).rays.line ? a.lines : 0, count = std::clamp(a.handle.lattice, 0, lines),
                  lobes = w_.options_.lobes, first = lines - count;
        Real floor = -1;
        const std::size_t stacked = stack_.size();
        const auto send = [&](const GoesOn& g, bool asks) {
            ++st_.chain_lines;
            random_ = true;
            Packet child = slot(p, line, a, e, g, asks, floor);
            if (!sharp_split(lines, count, g.index) || survives(child)) {
                stack_.push_back(child);
            }
        };
        for (int i = 0; i < first; ++i) {
            send({i, 1.0, false}, true);
        }
        // A lobe's lattice goes on whole, or of a larger one than `lobes` one line a stratum, the first time the path
        // meets one; after that one line of it. Where the narrow lobes are most of what a camera event answers to, one
        // line would decide the pixel, and several go on.
        const int groups = p.lattice_spent ? std::min(count, 1) : lobes > 0 ? std::min(count, lobes) : count;
        for (int group = 0; group < groups; ++group) {
            const auto from = [&](int k) {
                return first + static_cast<int>(static_cast<std::int64_t>(k) * count / groups);
            };
            const int begin = from(group), size = from(group + 1) - begin;
            if (size == 1) {
                send({begin, 1.0, true}, true);
                continue;
            }
            const std::uint64_t key = mix64(p.key ^ mix64(KEY_LATTICE + static_cast<std::uint64_t>(group)));
            const auto number = [&](std::uint64_t purpose) { return keyed_uniform(stream_, sample_, key, purpose); };
            const int several = groups == 1 && !p.lattice_spent && !p.continued ? lobe_lines(p, a, first, count) : 1;
            by_weight(
                begin, size, several, number(PURPOSE_LATTICE_PICK),
                [&](int k) { return largest(p.weight * drawn(p, a, k).weight); },
                [&](const GoesOn& g) {
                    const std::size_t before = stack_.size();
                    send(g, false);
                    if (stack_.size() > before) {
                        stack_.back().beside = several;
                    }
                });
            // The lamps are asked as often, through lines spread evenly.
            for (int k = 0; k < several; ++k) {
                const Real at = (static_cast<Real>(k) + number(PURPOSE_LATTICE_LAMPS)) / static_cast<Real>(several);
                const int even = std::min(size - 1, static_cast<int>(at * static_cast<Real>(size)));
                ask_lamps(p, a, e, {begin + even, static_cast<Real>(size) / static_cast<Real>(several), true}, floor);
            }
        }
        if (p.parted && one_goes_on_) {
            one_of(p, stacked);
        }
        for (std::size_t k = stacked; stack_.size() > stacked + 1 && k < stack_.size(); ++k) {
            stack_[k].parted = true;
        }
        return floor;
    }

    LineDraw World::Walk::drawn(const Packet& p, const Answer& a, int index) const {
        const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(index);
        return cell(p.cell).rays.line(a.handle, index, {uniform(p, purpose), uniform(p, purpose + 1)});
    }

    void World::Walk::ask_lamps(const Packet& p, const Answer& a, const Event& e, const GoesOn& g, Real& floor) {
        if (asks_lamps_ && w_.lamps_.line_share(cell(p.cell), e, g, drawn(p, a, g.index).direction, floor).taken) {
            random_ = true;
            open_slot(p, e, g, key_of(p, g.index), floor);
        }
    }

    void World::Walk::one_of(const Packet& p, std::size_t first) {
        if (stack_.size() < first + 2) {
            return;
        }
        const auto part_of = [this](std::size_t k) { return largest(stack_[k].weight) / stack_[k].divisor; };
        Real whole = 0;
        std::size_t k = first;  // the last of any weight up to where the number falls
        for (std::size_t j = first; j < stack_.size(); ++j) {
            whole += part_of(j);
        }
        const Real at = uniform(p, PURPOSE_BRANCH_PICK) * whole;
        Real before = 0;
        for (std::size_t j = first; j < stack_.size() && (before <= at || !(part_of(k) > 0)); ++j) {
            k = part_of(j) > 0 ? j : k;
            before += part_of(j);
        }
        const Real part = part_of(k);
        Packet one = stack_[k];
        stack_.resize(first);
        if (part > 0) {
            const Real chance = part / whole;
            one.divisor *= chance;
            one.share /= chance;
            one.branch_gain /= chance;
            random_ = true;
            stack_.push_back(one);
        }
    }

    World::Packet World::Walk::slot(const Packet& p, const Line& line, const Answer& a, const Event& e, const GoesOn& g,
                                    bool asks, Real& floor) {
        const UnifiedCell& c = cell(p.cell);
        if (auto* q = query_counts()) {
            ++q->slots;
        }
        const LineDraw d = drawn(p, a, g.index);
        // A straight slot inherits what the last event took of the sources; any turn starts anew.
        const bool straight = continues_straight(line, d.direction);
        Packet child = p;
        child.at = Packet::At::LEAVE;
        child.from = run_;
        child.divisor = 1;
        child.point = c.placement.to_world(d.origin);
        child.direction = straight ? p.direction : c.placement.to_world_direction(d.direction);
        child.handle = a.handle;
        child.last_event = p.cell;
        child.weight = g.factor * (p.weight * d.weight);
        child.lattice_spent = p.lattice_spent || g.of_lattice;
        child.connected = straight && p.connected;
        child.past_cut = straight && p.past_cut;
        child.through_lobe_of = straight                        ? p.through_lobe_of
                                : g.of_lattice && c.rays.kernel ? looks_through_lobes()
                                                                : -1;
        child.mapped_taken = straight && p.mapped_taken;
        child.key = key_of(p, g.index);
        if (w_.in_.lamps_turn || p.images != nullptr) {
            const Turn turn = w_.turns_.at(c, p.cell, a, g.index, d.direction);
            if (turn == Turn::LOBE && !p.continued) {
                // The lobe of a camera event answers to the light no line finds as all of its response does.
                child.lobe_after_lobe = p.given && p.way == Way::STRAIGHT;
                child.given = true;
                child.way = Way::STRAIGHT;
            } else if (turn == Turn::LOBE || !straight) {
                child.way = after(p.way, turn);
            }
        }
        const Lamps::SlotShare share =
            asks_lamps_ ? w_.lamps_.line_share(c, e, g, d.direction, floor) : Lamps::SlotShare{};
        child.hit_share = share.taken ? share.hit_share : straight ? p.hit_share : Real(1);
        child.hit_density = share.taken ? share.density : straight ? p.hit_density : Real(-1);
        child.hit_from = share.density >= 0 ? e.point : p.hit_from;
        if (share.taken && asks) {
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
