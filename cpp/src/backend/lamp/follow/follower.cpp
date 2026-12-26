#include "../follow.hpp"
#include "keys.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "bolt/core/numerics.hpp"

namespace bolt {
    namespace lamp_detail {

        Follower::Follower(const Carrier& carrier, const AssembledScene& scene,
                           const std::vector<std::unique_ptr<EntryLocator>>& locators, const Channels& channels,
                           const LampCounts& counts, TallyArrays* tally)
            : carrier_(carrier), scene_(scene), locators_(locators), channels_(channels), counts_(counts),
              tally_(tally), unknowns_(static_cast<std::size_t>(scene.numbering.unknown_count)) {
            if (!tally_) {
                buffer_.assign(4 * unknowns_, Colour{});
                marked_.assign(4 * unknowns_, 0);
            }
        }

        void Follower::touch(std::size_t index) {
            if (!marked_[index]) {
                marked_[index] = 1;
                touched_.push_back(index);
            }
        }

        void Follower::cross(int entry, Colour weight) {
            const std::size_t i = 2 * unknowns_ + static_cast<std::size_t>(entry);
            touch(i);
            buffer_[i] = buffer_[i] + weight;
        }

        int Follower::global_unknown(int cell, const Unknown& u) const {
            const EntryNumbering& n = scene_.numbering;
            int g = -1;
            switch (u.set.kind) {
                case SetKind::OUT: {
                    const std::vector<int>& map = n.out_global.at(static_cast<std::size_t>(cell));
                    if (u.index < 0 || u.index >= static_cast<int>(map.size())) {
                        throw std::out_of_range("lamp side: a row on an out-entry the cell does not have");
                    }
                    g = map[static_cast<std::size_t>(u.index)];
                    break;
                }
                case SetKind::PRIVATE: {
                    if (static_cast<std::size_t>(cell) >= n.private_first.size() || u.set.index < 0 ||
                        static_cast<std::size_t>(u.set.index) >=
                            n.private_first[static_cast<std::size_t>(cell)].size()) {
                        throw std::invalid_argument("lamp side: a row on a private set the scene has not "
                                                    "numbered (number_private_unknowns)");
                    }
                    g = n.private_first[static_cast<std::size_t>(cell)][static_cast<std::size_t>(u.set.index)] +
                        u.index;
                    break;
                }
                default:
                    throw std::invalid_argument("lamp side: a row of light is on out-entries and private "
                                                "unknowns, not on in-entries or products");
            }
            if (g < 0 || static_cast<std::size_t>(g) >= unknowns_) {
                throw std::out_of_range("lamp side: a row on an unknown out of range");
            }
            return g;
        }

        void Follower::leave(Packet* p, int face, Vec2 st) {
            Leaving line;
            line.cell = p->cell;
            line.face = face;
            line.st = st;
            line.point = p->point;
            line.direction = p->direction;
            line.key = p->key;
            const NextCell next = channels_.next(line, &ledger_.channel);
            if (next.cell < 0) {
                p->at = Packet::At::SINK;
                return;
            }
            p->at = Packet::At::ENTER;
            p->cell = next.cell;
            p->face = next.face;
            p->st = next.st;
            p->point = next.point;
        }

        Packet Follower::start(int c, const Line& l, std::uint64_t key) {
            const UnifiedCell& cell = carrier_.cell(c);
            Packet p;
            p.weight = l.weight;
            // A source's light is rays in (the lamp's own): the tally's two weights.
            p.wrl = l.weight;
            p.enter_wrl = l.weight;
            p.enter_total = l.weight;
            p.key = key;
            p.cut_at = numerics().walk_cut_weight * largest(l.weight);
            p.point = cell.placement.to_world(l.origin);
            p.direction = cell.placement.to_world_direction(l.direction);
            p.cell = c;
            p.source = c;
            p.emit_field = tally_ && carriers_ && static_cast<std::size_t>(c) < carriers_->size() &&
                           (*carriers_)[static_cast<std::size_t>(c)] == SourceCarrier::FIELD;
            switch (l.start) {
                case Line::Start::ENTER:
                    p.at = Packet::At::ENTER;
                    p.face = l.face;
                    p.st = l.st;
                    p.point =
                        cell.placement.to_world(cell.geometry.faces[static_cast<std::size_t>(l.face)].point(l.st));
                    break;
                case Line::Start::LEAVE:
                    if (tally_ && cell.geometry.has_region()) {
                        p.first = Packet::First::HOME_OUT;
                    }
                    p.at = Packet::At::LEAVE;
                    p.handle = l.handle;
                    break;
                case Line::Start::INSIDE: {
                    if (!cell.geometry.has_region()) {
                        // A source of the empty space: a world line.
                        if (tally_) {
                            p.first = Packet::First::WORLD_IN;
                            tally_->world = tally_->world + l.weight;
                        }
                        p.at = Packet::At::EMPTY;
                        p.cell = -1;
                        break;
                    }
                    const bool on_face = l.face >= 0 && static_cast<std::size_t>(l.face) < cell.geometry.faces.size();
                    if (on_face &&
                        dot(l.direction, cell.geometry.faces[static_cast<std::size_t>(l.face)].normal()) > 0.0) {
                        // On a face and outward: it leaves the cell at that point.
                        if (tally_) {
                            const int out = locators_[static_cast<std::size_t>(c)]->find(l.face, l.st, l.direction);
                            if (out >= 0) {
                                const std::size_t g = static_cast<std::size_t>(
                                    scene_.numbering
                                        .out_global[static_cast<std::size_t>(c)][static_cast<std::size_t>(out)]);
                                tally_->crossing(static_cast<int>(g), l.weight);
                                tally_->before[g] = tally_->before[g] + l.weight;
                                tally_->ray[g] = tally_->ray[g] + l.weight;
                                auto& emission = p.emit_field ? tally_->rf : tally_->rr;
                                emission[g] = emission[g] + l.weight;
                            } else {
                                tally_->crossing(-1, l.weight);
                            }
                        } else {
                            const int out = locators_[static_cast<std::size_t>(c)]->find(l.face, l.st, l.direction);
                            if (out >= 0) {
                                cross(scene_.numbering
                                          .out_global[static_cast<std::size_t>(c)][static_cast<std::size_t>(out)],
                                      l.weight);
                            }
                        }
                        leave(&p, l.face, l.st);
                    } else {
                        p.at = Packet::At::INSIDE;
                        if (tally_) {
                            p.first = Packet::First::HOME_OUT;
                        }
                    }
                    break;
                }
            }
            return p;
        }

        void Follower::follow(int cell, const Line& emitted, std::uint64_t key) {
            ledger_.lines += 1;
            ledger_.emitted = ledger_.emitted + emitted.weight;
            ++ledger_.dispatched;
            run(start(cell, emitted, key));
        }

        void Follower::note_turn(Packet* p, int cell) const {
            if (p->longer) {
                return;
            }
            if (static_cast<int>(p->turns.size()) >= counts_.sequence_length) {
                p->longer = true;
                return;
            }
            p->turns.push_back(cell);
        }

        void Follower::land(const Packet& p, Colour power) {
            if (kept_) {
                return;
            }
            landed_ = landed_ + power;
            if (p.turns.empty() && !p.longer) {
                return;
            }
            std::vector<int> key;
            if (p.longer) {
                key.push_back(-1);
            } else {
                key.push_back(p.source);
                key.insert(key.end(), p.turns.begin(), p.turns.end());
            }
            Colour& slot = sequences_[key][p.in_entry];
            slot = slot + power;
        }

        void Follower::follow_enter(int cell, int face, Vec2 st, Vec3 direction, Colour weight, std::uint64_t key) {
            const UnifiedCell& c = carrier_.cell(cell);
            ledger_.lines += 1;
            ledger_.emitted = ledger_.emitted + weight;
            Packet p;
            p.weight = weight;
            p.key = key;
            p.cut_at = numerics().walk_cut_weight * largest(weight);
            p.cell = cell;
            p.home = cell;
            p.first_visit = true;
            p.at = Packet::At::ENTER;
            p.face = face;
            p.st = st;
            p.point = c.placement.to_world(c.geometry.faces[static_cast<std::size_t>(face)].point(st));
            p.direction = c.placement.to_world_direction(direction);
            ++ledger_.dispatched;
            run(p);
        }

        void Follower::take_row(std::vector<std::pair<int, Colour>>* row,
                                std::vector<std::pair<int, Colour>>* crossings,
                                std::vector<std::pair<int, Colour>>* incident) {
            std::sort(touched_.begin(), touched_.end());
            for (const std::size_t t : touched_) {
                if (t < unknowns_) {
                    row->push_back({static_cast<int>(t), buffer_[t]});
                } else if (t < 2 * unknowns_) {
                    // A line stopped before the receiver's response: its IN is a field target too.
                    row->push_back({static_cast<int>(t - unknowns_), buffer_[t]});
                } else if (t < 3 * unknowns_ && crossings) {
                    crossings->push_back({static_cast<int>(t - 2 * unknowns_), buffer_[t]});
                } else if (t >= 3 * unknowns_ && incident) {
                    incident->push_back({static_cast<int>(t - 3 * unknowns_), buffer_[t]});
                }
                buffer_[t] = Colour{};
                marked_[t] = 0;
            }
            touched_.clear();
        }

        void Follower::pass_to_next(Packet& p, Vec3 point, Vec3 direction, int face, Vec2 st, bool turns) {
            if (!tally_ && turns && !p.mixed) {
                note_turn(&p, p.cell);
            }
            const Vec3 from = p.point;
            p.point = point;
            p.direction = direction;
            p.first_visit = false;
            leave(&p, face, st);
            if (turns) {
                p.beam_u = p.beam_v = p.beam_growth_u = p.beam_growth_v = Vec3{};
            } else {
                advance_beam(&p, from);
            }
        }

        void Follower::resume_first(Packet p, Colour weight) {
            if (!(largest(weight) > 0))
                return;
            p.weight = weight;
            // Only the first event is accounted for by the IN block. Any later
            // event (even before this cell's exit) lands in the relation once.
            p.first_visit = false;
            run(p);
        }

        void Follower::resume_home(const HomeExit& exit, Colour weight) {
            if (!(largest(weight) > 0)) {
                return;
            }
            Packet p = exit.p;
            p.weight = weight;
            if (exit.out >= 0) {
                cross(exit.out, weight);
            }
            const Vec3 d =
                exit.turns ? carrier_.cell(p.cell).placement.to_world_direction(exit.local_direction) : p.direction;
            p.point = exit.pass_from;
            pass_to_next(p, exit.p.point, d, exit.face, exit.st, exit.turns);
            run(p);  // A suspended PASS, not another dispatch or stage.
        }

        void Follower::follow_exit(const ExitRecord& record, Colour weight) {
            if (!(largest(weight) > 0.0)) {
                return;
            }
            Packet p = record.p;
            p.weight = weight;
            p.held = false;
            p.visit_mixed = false;
            p.first_visit = false;
            p.stage += 1;
            cross(record.out, weight);
            leave(&p, record.face, record.st);
            ++ledger_.dispatched;
            run(p);
        }

        Real Follower::landing_fine(int cell, int face, Vec2 st, Vec3 point, Vec3 direction, std::uint64_t key) const {
            if (!landing_ || !fine_) {
                return 0.0;
            }
            const int in = landing_->in_entry(cell, face, st, point, direction, key);
            return in < 0 ? Real(0.0) : (*fine_)[static_cast<std::size_t>(in)];
        }

        int Follower::event_piece(int cell, Vec3 local_point, Vec3 direction, Vec2* st) const {
            const UnifiedCell& c = carrier_.cell(cell);
            const CellEntries& en = scene_.cell_entries[static_cast<std::size_t>(cell)];
            for (std::size_t f = 0; f < c.geometry.faces.size(); ++f) {
                const FaceGeometry& face = c.geometry.faces[f];
                const Real height = dot(face.normal(), local_point - face.origin);
                // `entry_settle` is relative (no parameter is a length): against the size of the
                // coordinates the height was computed from.
                const Real size = length(local_point - face.origin);
                if (std::abs(height) > numerics().entry_settle * size) {
                    continue;
                }
                const Vec2 at = face.coords(local_point);
                bool leaving = false;
                const int e =
                    locators_[static_cast<std::size_t>(cell)]->find(static_cast<int>(f), at, direction, &leaving);
                if (e < 0) {
                    continue;
                }
                *st = at;
                return leaving ? en.out_ref[static_cast<std::size_t>(e)].piece
                               : en.in_ref[static_cast<std::size_t>(e)].piece;
            }
            return -1;
        }

        int Follower::in_face_of(const Packet& p) const {
            const std::size_t cell = static_cast<std::size_t>(p.cell);
            if (p.in_entry < 0) {
                return static_cast<int>(carrier_.cell(p.cell).geometry.faces.size());
            }
            const CellEntries& e = scene_.cell_entries[cell];
            const int local = scene_.numbering.local_of[static_cast<std::size_t>(p.in_entry)];
            return e.pieces[static_cast<std::size_t>(e.in_ref[static_cast<std::size_t>(local)].piece)].face;
        }

        bool Follower::leaving_exit(int cell, const LeavingDraw& draw, std::uint64_t key, ExitRecord* record) {
            const UnifiedCell& c = carrier_.cell(cell);
            ledger_.lines += 1;
            ledger_.emitted = ledger_.emitted + draw.weight;
            Line line;
            line.carries = Line::Carries::LIGHT;
            line.start = Line::Start::LEAVE;
            line.handle = draw.handle;
            line.origin = draw.origin;
            line.direction = draw.direction;
            line.weight = draw.weight;
            line.key = key;
            line.rows = true;
            struct Discard : public Receiver {
                void add(const Unknown&, Colour) override {}
            } discard;
            ++ledger_.dispatched;
            const Answer a = c.rays.answer(line, discard);
            ledger_.steps += 1;
            if (a.kind != Answer::Kind::PASS) {
                if (a.kind == Answer::Kind::EVENT) {
                    // Another patch of the cell: the table's private -> private part stands for it.
                    ledger_.events += 1;
                    dropped_ = dropped_ + draw.weight;
                } else if (a.kind == Answer::Kind::ENDED &&
                           (a.unresolved.x > 0.0 || a.unresolved.y > 0.0 || a.unresolved.z > 0.0)) {
                    // Ended by a work budget (a line trapped in glass): booked apart, neither absorbed
                    // nor lost, as the walk books it; the rest of the weight is absorbed.
                    ledger_.unresolved = ledger_.unresolved + a.unresolved;
                    ledger_.unresolved_lines += 1;
                    ledger_.absorbed = ledger_.absorbed + (draw.weight - a.unresolved);
                } else {
                    ledger_.absorbed = ledger_.absorbed + draw.weight;
                }
                return false;
            }
            ledger_.passes += 1;
            ledger_.absorbed = ledger_.absorbed + (draw.weight - a.weight);
            const int out = locators_[static_cast<std::size_t>(cell)]->find(a.face, a.st, a.direction);
            if (out < 0) {
                ledger_.lost = ledger_.lost + a.weight;
                return false;
            }
            ExitRecord r;
            r.p.at = Packet::At::LEAVE;
            r.p.cell = cell;
            r.p.home = cell;
            r.p.point = c.placement.to_world(a.point);
            r.p.direction = c.placement.to_world_direction(a.direction);
            r.p.weight = a.weight;
            r.p.key = key;
            r.p.cut_at = numerics().walk_cut_weight * largest(draw.weight);
            r.p.mixed = false;
            r.p.turned = !continues_straight(line, a.direction);
            r.face = a.face;
            r.st = a.st;
            r.out_local = out;
            r.out = scene_.numbering.out_global[static_cast<std::size_t>(cell)][static_cast<std::size_t>(out)];
            r.local_direction = a.direction;
            r.in_face = static_cast<int>(c.geometry.faces.size());
            *record = r;
            return true;
        }

        ExitRecord Follower::built_exit(int cell, const BuiltExit& x, int in_face) const {
            const UnifiedCell& c = carrier_.cell(cell);
            ExitRecord r;
            r.p.at = Packet::At::LEAVE;
            r.p.cell = cell;
            r.p.home = cell;
            r.p.point = c.placement.to_world(c.geometry.faces[static_cast<std::size_t>(x.face)].point(x.st));
            r.p.direction = c.placement.to_world_direction(x.direction);
            r.p.weight = x.weight;
            r.p.key = x.key;
            r.p.cut_at = numerics().builder_cut_weight * x.start;
            r.p.mixed = x.field_law;
            r.face = x.face;
            r.st = x.st;
            r.out_local = x.out;
            r.out = scene_.numbering.out_global[static_cast<std::size_t>(cell)][static_cast<std::size_t>(x.out)];
            r.local_direction = x.direction;
            r.in_face = in_face;
            return r;
        }

        void Follower::advance_beam(Packet* p, Vec3 from) {
            const Real length_flown = length(p->point - from);
            p->beam_u = p->beam_u + length_flown * p->beam_growth_u;
            p->beam_v = p->beam_v + length_flown * p->beam_growth_v;
        }

        void Follower::merge_into(LampSide* out, SequenceMap* sequences, Colour* landed) {
            for (const std::size_t t : touched_) {
                if (t < unknowns_) {
                    out->S[t] = out->S[t] + buffer_[t];
                } else if (t < 2 * unknowns_) {
                    out->laid_in[t - unknowns_] = out->laid_in[t - unknowns_] + buffer_[t];
                } else if (t < 3 * unknowns_) {
                    out->crossings[t - 2 * unknowns_] = out->crossings[t - 2 * unknowns_] + buffer_[t];
                } else {
                    out->incident[t - 3 * unknowns_] = out->incident[t - 3 * unknowns_] + buffer_[t];
                }
                buffer_[t] = Colour{};
                marked_[t] = 0;
            }
            touched_.clear();
            for (auto [j, w] : after)
                out->after_first.at(j) = out->after_first.at(j) + w;
            after.clear();
            out->ledger.add(ledger_);
            ledger_ = LampLedger{};
            for (const auto& [sequence, entries] : sequences_) {
                for (const auto& [entry, power] : entries) {
                    Colour& slot = (*sequences)[sequence][entry];
                    slot = slot + power;
                }
            }
            sequences_.clear();
            *landed = *landed + landed_;
            landed_ = Colour{};
        }

    }  // namespace lamp_detail
}  // namespace bolt
