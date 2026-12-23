#include "light_line.hpp"

#include <algorithm>
#include <limits>
#include <optional>
#include <stdexcept>

#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"

namespace bolt::gaze {

    namespace {

        // What a number of the follower decides (with the line's key).
        constexpr std::uint64_t PURPOSE_LINE = 100;  // + 2 i, + 2 i + 1
        constexpr std::uint64_t PURPOSE_ONE_LINE = 99;
        constexpr std::uint64_t KEY_STEP = 0x7d1b54c96e0f3a85ULL;
        constexpr std::uint64_t KEY_LINE = 0x3c79ac492ba7b653ULL;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        struct Packet {
            enum class At { EMPTY, ENTER, INSIDE, LEAVE } at = At::EMPTY;
            Vec3 point{}, direction{};
            int cell = -1, face = -1;
            Vec2 st;
            Handle handle;
            Colour weight{};
            // The line has taken a broad event that wrote no row: it stays in its cell and is laid on
            // the out-entry by which it leaves.
            bool broad = false;
            bool turned = false;
            // What a read finds again of it, but for a broad event (docs/gaze.md 11).
            History history = DIRECT;
            // It went straight on from an event, and whether a connection would is not known yet: the place it came
            // to the event from (the cell's frame), how far that is, and what the event makes of it if not.
            struct Straight {
                Vec3 from{};
                Real length = 0;
                bool lobe = false;
            };
            std::optional<Straight> straight;
            // It was not the heaviest line of an event of its chain: it takes one line of each event.
            bool one_line = false;
            // It is still in the cell whose region its source stands in.
            bool home = false;
            // Where its light comes from and what turned it (LightStart::place).
            ArrivalPlace place;
            std::vector<Landing::Turn> way;
            bool repeats = true;
            int steps = 0;
            std::uint64_t key = 0;
        };

        // Where light that a turn at `event` sends on from `start` along `direction` comes from: as far behind the
        // start as it had come (carry/unfound.hpp).
        ArrivalPlace turned(const ArrivalPlace& place, Vec3 event, Vec3 start, Vec3 direction) {
            ArrivalPlace out = place;
            out.from = place.far ? Real(-1) * direction
                                 : start - (length(event - place.from) + length(start - event)) * direction;
            return out;
        }

        // The row a cell writes for a line of light.
        class Row : public Receiver {
        public:
            void add(const Unknown& unknown, Colour weight) override { items.push_back({unknown, weight}); }
            void add_incident(const Unknown& unknown, Colour weight) override { incident.push_back({unknown, weight}); }
            std::vector<std::pair<Unknown, Colour>> items, incident;
        };

        class Follower {
        public:
            Follower(const Carrier& carrier, const MetCellOf& met, const LightStart& start, int line_steps,
                     Real branch_target)
                : carrier_(carrier), met_(met), stream_(start.key), line_steps_(line_steps), extent_(start.extent),
                  keeps_home_(start.keeps_home), branch_target_(branch_target), whole_(largest(start.weight)),
                  cut_at_(numerics().walk_cut_weight * whole_), start_(start.weight), lands_(start.place.has_value()) {
                Packet p;
                p.cell = start.cell >= 0 ? start.cell : carrier.inside(start.point);
                p.at = p.cell < 0 ? Packet::At::EMPTY : start.surface ? Packet::At::LEAVE : Packet::At::INSIDE;
                p.handle = start.surface.value_or(Handle{});
                p.point = start.point;
                p.direction = start.direction;
                p.weight = start.weight;
                p.key = mix64(start.key);
                p.home = p.cell >= 0 && start.face < 0;
                p.place = start.place.value_or(ArrivalPlace{});
                if (start.face >= 0) {
                    leave(&p, start.face);
                }
                stack_.push_back(p);
            }

            LightLine run() {
                while (!stack_.empty()) {
                    const Packet p = stack_.back();
                    stack_.pop_back();
                    carry(p);
                }
                return std::move(out_);
            }

        private:
            Real uniform(const Packet& p, std::uint64_t purpose) const {
                return keyed_uniform(stream_, 0, p.key, purpose);
            }

            static History history_of(const Packet& p) { return p.broad ? SCATTERED : p.history; }

            // A sharp event. A source with an extent is met again by a line that takes the event the other way; one
            // without is found again only from its first event, where that is a lobe with a density (`lobe`), to which
            // a read connects it.
            void take_sharp(Packet* p, bool lobe) const {
                if (p->history == DIRECT) {
                    p->history = extent_ || lobe ? TURNED : UNFOUND;
                }
            }

            // Whether a connection goes straight through what the cell has between two points of its frame.
            static bool connects(const RayPart& rays, Vec3 from, Vec3 direction, Real length) {
                if (!rays.transmit) {
                    return false;
                }
                LineSegment segment;
                segment.origin = from;
                segment.direction = direction;
                segment.length = length;
                return largest(rays.transmit(segment)) > 0;
            }

            // The line came straight out of an event and `a` is what it met next: the event was a sharp one where a
            // connection does not pass it.
            void settle_straight(Packet* p, const RayPart& rays, const Line& line, const Answer& a) const {
                if (p->straight &&
                    !connects(rays, p->straight->from, line.direction, p->straight->length + a.distance / 2)) {
                    take_sharp(p, p->straight->lobe);
                }
                p->straight.reset();
            }

            static Vec3 start_of(const UnifiedCell& cell, const Line& line) {
                return line.start == Line::Start::ENTER
                           ? cell.geometry.faces[static_cast<std::size_t>(line.face)].point(line.st)
                           : line.origin;
            }

            void cross(const Packet& p, int in) {
                if (in >= 0 && lands_ && history_of(p) == UNFOUND) {
                    out_.unfound_entered.push_back({{p.cell, in}, p.weight});
                }
                if (in >= 0) {
                    out_.laid.push_back({Laid::As::CROSSED, p.cell, {{SetKind::IN, 0}, in}, p.weight, history_of(p)});
                }
            }

            void lay(const Packet& p, const Unknown& unknown, Colour flux) {
                // On an in-entry the solve has it from here on: there it is no light of the line's own.
                const bool solved = history_of(p) == UNFOUND && unknown.set.kind == SetKind::IN;
                out_.laid.push_back({Laid::As::LAID, p.cell, unknown, flux, solved ? SCATTERED : history_of(p)});
                out_.laid_after_turn = out_.laid_after_turn || p.turned;
            }

            void land(const Packet& p, const UnifiedCell& cell, const Line& line, const Answer& a) {
                const auto share = [](Real part, Real whole) { return whole > 0 ? part / whole : Real(0); };
                Landing landing;
                landing.at = {p.cell,
                              line,
                              a,
                              cell.placement.to_world(a.point),
                              p.direction,
                              {share(p.weight.x, start_.x), share(p.weight.y, start_.y), share(p.weight.z, start_.z)},
                              p.place};
                landing.power = start_;
                landing.way = p.way;
                landing.repeats = p.repeats;
                out_.landings.push_back(std::move(landing));
            }

            bool enter_next(Packet* p) {
                CarrierHit hit;
                if (!carrier_.first_region(p->point, p->direction, p->cell, p->key, &hit)) {
                    out_.left = out_.left + p->weight;
                    return false;
                }
                p->at = Packet::At::ENTER;
                p->cell = hit.cell;
                p->face = hit.face;
                p->st = hit.st;
                p->point = hit.point;
                return true;
            }

            // What a line's end reads of the row: the light before the response where the cell says it; on a
            // private unknown for which it says none (a side whose arrival is by direction) the light laid.
            void keep_incident(const Packet& p, const Row& row) {
                for (const auto& [unknown, weight] : row.incident) {
                    out_.laid.push_back({Laid::As::INCIDENT, p.cell, unknown, weight, history_of(p)});
                }
                for (const auto& [unknown, weight] : row.items) {
                    const auto said = [&u = unknown](const auto& item) {
                        return item.first.set == u.set && item.first.index == u.index;
                    };
                    if (unknown.set.kind == SetKind::PRIVATE &&
                        std::none_of(row.incident.begin(), row.incident.end(), said)) {
                        out_.laid.push_back({Laid::As::INCIDENT, p.cell, unknown, weight, history_of(p)});
                    }
                }
            }

            // Out of its cell through a face, at the packet's point: into the cell across or the empty space.
            void leave(Packet* p, int face) const {
                const Across across = carrier_.across(p->cell, face, p->point, p->key);
                p->at = across.cell >= 0 ? Packet::At::ENTER : Packet::At::EMPTY;
                if (across.cell >= 0) {
                    p->cell = across.cell;
                    p->face = across.face;
                    p->st = across.st;
                }
            }

            static Line line_of(const Packet& p, const UnifiedCell& cell) {
                Line line;
                line.carries = Line::Carries::LIGHT;
                line.weight = p.weight;
                line.key = p.key;
                line.direction = cell.placement.to_local_direction(p.direction);
                if (p.at == Packet::At::ENTER) {
                    line.start = Line::Start::ENTER;
                    line.face = p.face;
                    line.st = p.st;
                } else {
                    line.start = p.at == Packet::At::LEAVE ? Line::Start::LEAVE : Line::Start::INSIDE;
                    line.handle = p.handle;
                    line.origin = cell.placement.to_local(p.point);
                }
                return line;
            }

            // The line after a PASS. False: it was laid on the out-entry it left by.
            bool pass(Packet* p, const UnifiedCell& cell, const RayPart& rays, const MetCell* met, const Line& line,
                      const Answer& a) {
                if (p->broad) {
                    const int out = met->locator->find(a.face, a.st, a.direction);
                    if (out >= 0) {
                        lay(*p, {{SetKind::OUT, 0}, out}, a.weight);
                    } else {
                        out_.lost = out_.lost + a.weight;
                    }
                    return false;
                }
                if (!continues_straight(line, a.direction)) {
                    p->direction = cell.placement.to_world_direction(a.direction);
                    p->turned = true;
                    if (lands_) {
                        p->place =
                            bolt::gaze::turned(p->place, p->point, cell.placement.to_world(a.point), p->direction);
                        p->way.push_back({p->cell, -1});
                    }
                    take_sharp(p, false);
                } else if (p->history == DIRECT && !same(a.weight, p->weight) &&
                           !connects(rays, start_of(cell, line), line.direction, a.distance)) {
                    // It left as it came, but not by free passage.
                    take_sharp(p, false);
                }
                p->point = cell.placement.to_world(a.point);
                p->weight = a.weight;
                p->home = false;
                leave(p, a.face);
                return true;
            }

            static bool same(Colour a, Colour b) { return a.x == b.x && a.y == b.y && a.z == b.z; }

            // Whether the i-th line of the event is drawn from a density: a read then connects a source without
            // extent to the event.
            static bool is_lobe(const RayPart& rays, const Line& line, const Answer& a, int i) {
                return rays.line_kernel &&
                       rays.line_kernel(a.handle, i, Toward{false, Real(-1) * line.direction}).has_value();
            }

            // The lines of an event that go on (6.5, the lines of an event): along the heaviest chain
            // all of them, off it one, drawn in proportion to the weights and carrying their sum.
            void branch(const Packet& p, const UnifiedCell& cell, const RayPart& rays, const Line& line,
                        const Answer& a, bool with_broad, bool kept) {
                std::vector<Packet> lines;
                for (int i = 0; rays.line && i < a.lines + (with_broad ? 1 : 0); ++i) {
                    const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(i);
                    const LineDraw d = rays.line(a.handle, i, {uniform(p, purpose), uniform(p, purpose + 1)});
                    Packet child = p;
                    child.weight = p.weight * d.weight;
                    if (!(largest(child.weight) > 0)) {
                        continue;
                    }
                    if (i == a.lines && !kept) {
                        out_.home = out_.home + child.weight;
                        continue;
                    }
                    child.at = Packet::At::LEAVE;
                    child.point = cell.placement.to_world(d.origin);
                    if (lands_ && i < a.lines) {
                        const Vec3 on = cell.placement.to_world_direction(d.direction);
                        const bool lobe = is_lobe(rays, line, a, i);
                        child.place =
                            lobe ? ArrivalPlace{child.point, false, false, {}, {}}
                            : continues_straight(line, d.direction)
                                ? p.place
                                : bolt::gaze::turned(p.place, cell.placement.to_world(a.point), child.point, on);
                        child.way.push_back({p.cell, i});
                        child.repeats = p.repeats && !lobe;
                    }
                    if (!continues_straight(line, d.direction)) {
                        child.direction = cell.placement.to_world_direction(d.direction);
                        child.turned = child.turned || i < a.lines;
                        if (i < a.lines) {
                            take_sharp(&child, is_lobe(rays, line, a, i));
                        }
                    } else if (i < a.lines && child.history == DIRECT) {
                        child.straight = Packet::Straight{start_of(cell, line), a.distance, is_lobe(rays, line, a, i)};
                    }
                    child.handle = a.handle;
                    child.broad = p.broad || i == a.lines;
                    child.key = mix64(p.key ^ (KEY_LINE * static_cast<std::uint64_t>(i + 1)));
                    lines.push_back(child);
                }
                const auto lighter = [](const Packet& x, const Packet& y) {
                    return largest(x.weight) < largest(y.weight);
                };
                if (lines.size() > 1 && p.one_line) {
                    lines = {one_of(lines, uniform(p, PURPOSE_ONE_LINE))};
                } else if (lines.size() > 1) {
                    const auto heaviest = std::max_element(lines.begin(), lines.end(), lighter);
                    for (auto child = lines.begin(); child != lines.end(); ++child) {
                        child->one_line = child != heaviest;
                    }
                }
                const bool split = lines.size() > 1;
                for (Packet& child : lines) {
                    const Real kept = split ? branch_survival(largest(child.weight) / whole_, 1, branch_target_,
                                                              numerics().walk_cut_weight)
                                            : Real(1);
                    if (kept < 1 && uniform(child, BRANCH_DRAW) >= kept) {
                        continue;
                    }
                    child.weight = (1 / kept) * child.weight;
                    stack_.push_back(child);
                }
            }

            static Packet one_of(const std::vector<Packet>& lines, Real u) {
                Real total = 0;
                for (const Packet& l : lines) {
                    total += largest(l.weight);
                }
                std::size_t k = 0;
                for (Real left = u * total; k + 1 < lines.size() && left >= largest(lines[k].weight); ++k) {
                    left -= largest(lines[k].weight);
                }
                Packet one = lines[k];
                one.weight = (total / largest(one.weight)) * one.weight;
                return one;
            }

            void carry(Packet p) {
                for (;;) {
                    if (p.at == Packet::At::EMPTY && !enter_next(&p)) {
                        return;
                    }
                    if (!(largest(p.weight) > cut_at_) || p.steps >= line_steps_) {
                        out_.cut = out_.cut + p.weight;
                        return;
                    }
                    const UnifiedCell& cell = carrier_.cell(p.cell);
                    const MetCell* const known = met_(p.cell);
                    const RayPart& rays = known ? *known->rays : cell.rays;
                    const MetCell* const met = known && known->locator ? known : nullptr;  // in the solve
                    int in = -1;
                    if (met && p.at == Packet::At::ENTER) {
                        in = met->locator->find(p.face, p.st, cell.placement.to_local_direction(p.direction));
                    }
                    // A cell that gives no ray part of its own takes the line on its in-entry (6.5).
                    if (!cell.rays.present() || cell.declaration.gives == Gives::FIELD_ONLY) {
                        if (!met) {
                            out_.elsewhere = out_.elsewhere + p.weight;
                        } else if (in >= 0) {
                            lay(p, {{SetKind::IN, 0}, in}, p.weight);
                        } else {
                            out_.lost = out_.lost + p.weight;
                        }
                        return;
                    }
                    cross(p, in);
                    ++p.steps;
                    p.key = mix64(p.key ^ KEY_STEP);
                    ++out_.segments;
                    const Line line = line_of(p, cell);
                    Row row;
                    const Answer a = rays.answer(line, row);
                    settle_straight(&p, rays, line, a);
                    const bool kept = keeps_home_ || !p.home;
                    for (const auto& [unknown, weight] : row.items) {
                        if (unknown.set.kind != SetKind::OUT && unknown.set.kind != SetKind::PRIVATE) {
                            throw std::runtime_error("gaze: the row of a line of LIGHT is on an out-entry or a "
                                                     "private unknown");
                        }
                        if (!kept) {
                            out_.home = out_.home + weight;
                        } else if (met) {
                            lay(p, unknown, weight);
                            out_.unread =
                                p.home && unknown.set.kind == SetKind::OUT ? out_.unread + weight : out_.unread;
                        } else {
                            out_.elsewhere = out_.elsewhere + weight;
                        }
                    }
                    if (met && lands_ && a.kind == Answer::Kind::EVENT && history_of(p) == UNFOUND) {
                        land(p, cell, line, a);
                    }
                    if (met && kept) {
                        keep_incident(p, row);
                    }
                    if (a.kind == Answer::Kind::PASS && largest(a.weight) > 0 && pass(&p, cell, rays, met, line, a)) {
                        continue;
                    }
                    if (a.kind == Answer::Kind::ENDED) {
                        out_.cut = out_.cut + a.unresolved;
                    }
                    if (a.kind == Answer::Kind::EVENT) {
                        // The event's own row stands for its broad part; what a segment wrote before the
                        // event does not.
                        const bool has_row = static_cast<int>(row.items.size()) > a.segment_row_items;
                        branch(p, cell, rays, line, a, (met || !kept) && !has_row, kept);
                    }
                    return;
                }
            }

            const Carrier& carrier_;
            const MetCellOf& met_;
            const std::uint64_t stream_;
            const int line_steps_;
            // Whether the source has an extent.
            const bool extent_, keeps_home_;
            const Real branch_target_, whole_, cut_at_;
            const Colour start_;
            const bool lands_;  // whether LightLine::landings are wanted
            std::vector<Packet> stack_;
            LightLine out_;
        };

    }  // namespace

    LightStart emitted_line(const UnifiedCell& cell, int number, const Line& line) {
        if (line.start == Line::Start::ENTER) {
            throw std::runtime_error("gaze: a source emits its lines from inside its cell or from a surface of it");
        }
        LightStart start;
        start.cell = cell.geometry.has_region() ? number : -1;
        start.extent = cell.geometry.has_region();
        if (line.start == Line::Start::LEAVE) {
            start.surface = line.handle;
        }
        const auto face = static_cast<std::size_t>(line.face);
        if (line.face >= 0 && face < cell.geometry.faces.size() &&
            dot(line.direction, cell.geometry.faces[face].normal()) > 0) {
            start.face = line.face;
        }
        start.point = cell.placement.to_world(line.origin);
        start.direction = cell.placement.to_world_direction(line.direction);
        start.weight = line.weight;
        return start;
    }

    std::optional<LightAt> follow_way(const Carrier& carrier, const MetCellOf& met, const LightStart& start,
                                      const Landing& landing, int line_steps) {
        class Nothing : public Receiver {
            void add(const Unknown&, Colour) override {}
        } nothing;
        LightAt out;
        out.cell = start.cell >= 0 ? start.cell : carrier.inside(start.point);
        out.point = start.point;
        out.direction = start.direction;
        out.place = start.place.value_or(ArrivalPlace{});
        Line& line = out.line;
        line.carries = Line::Carries::LIGHT;
        line.weight = {1, 1, 1};
        line.key = landing.at.line.key;
        line.start = Line::Start::INSIDE;
        bool empty = out.cell < 0;
        std::size_t turns = 0;
        for (int step = 0; step < line_steps; ++step) {
            if (empty) {
                CarrierHit hit;
                if (!carrier.first_region(out.point, out.direction, out.cell, line.key, &hit)) {
                    return std::nullopt;
                }
                out.cell = hit.cell;
                out.point = hit.point;
                line.start = Line::Start::ENTER;
                line.face = hit.face;
                line.st = hit.st;
                empty = false;
            }
            const UnifiedCell& cell = carrier.cell(out.cell);
            const MetCell* const known = met(out.cell);
            const RayPart& rays = known ? *known->rays : cell.rays;
            if (!cell.rays.present() || cell.declaration.gives == Gives::FIELD_ONLY) {
                return std::nullopt;
            }
            line.origin = cell.placement.to_local(out.point);
            line.direction = cell.placement.to_local_direction(out.direction);
            const Answer a = rays.answer(line, nothing);
            const bool last = turns == landing.way.size();
            if (a.kind == Answer::Kind::EVENT && last) {
                const Answer& own = landing.at.answer;
                if (out.cell != landing.at.cell || a.lines != own.lines || a.handle.lattice != own.handle.lattice ||
                    (a.patch >= 0) != (own.patch >= 0)) {
                    return std::nullopt;
                }
                out.answer = a;
                out.point = cell.placement.to_world(a.point);
                out.weight = landing.at.weight;
                return out;
            }
            if (a.kind == Answer::Kind::EVENT) {
                const Landing::Turn turn = landing.way[turns++];
                if (turn.cell != out.cell || turn.slot < 0 || turn.slot >= a.lines || !rays.line) {
                    return std::nullopt;
                }
                const LineDraw d = rays.line(a.handle, turn.slot, {Real(0.5), Real(0.5)});
                const Vec3 on = cell.placement.to_world_direction(d.direction),
                           from = cell.placement.to_world(d.origin);
                if (!continues_straight(line, d.direction)) {
                    out.place = turned(out.place, cell.placement.to_world(a.point), from, on);
                    out.direction = on;
                }
                out.point = from;
                line.start = Line::Start::LEAVE;
                line.handle = a.handle;
                continue;
            }
            if (a.kind != Answer::Kind::PASS) {
                return std::nullopt;
            }
            const Vec3 exit = cell.placement.to_world(a.point);
            if (!continues_straight(line, a.direction)) {
                if (last || landing.way[turns].cell != out.cell || landing.way[turns].slot >= 0) {
                    return std::nullopt;
                }
                ++turns;
                const Vec3 on = cell.placement.to_world_direction(a.direction);
                out.place = turned(out.place, out.point, exit, on);
                out.direction = on;
            }
            out.point = exit;
            const Across across = carrier.across(out.cell, a.face, out.point, line.key);
            empty = across.cell < 0;
            if (!empty) {
                out.cell = across.cell;
                line.start = Line::Start::ENTER;
                line.face = across.face;
                line.st = across.st;
            }
        }
        return std::nullopt;
    }

    LightLine follow_light(const Carrier& carrier, const MetCellOf& met, const LightStart& start, int line_steps,
                           Real branch_target) {
        if (line_steps < 1) {
            throw std::invalid_argument("gaze: a line needs a count of answers of 1 or more");
        }
        if (!(largest(start.weight) > 0)) {
            return {};
        }
        return Follower(carrier, met, start, line_steps, branch_target).run();
    }

}  // namespace bolt::gaze
