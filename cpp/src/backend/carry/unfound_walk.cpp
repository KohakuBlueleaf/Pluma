#include "unfound_walk.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>

#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/backend/carry/walk.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt::carry_detail {

    namespace {

        constexpr std::uint64_t KEY_NEXT = 0x9b1f6c3d2e85a749ULL, PURPOSE_SLOT = 100, PURPOSE_LOBE = 3100,
                                PURPOSE_LINE = 3400;

        // The cells of a sheet one thread takes at a time.
        constexpr std::size_t RUN = 64;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // The rows on the way are the medium's, which are not followed; an event's are written where it is laid.
        class Unwritten : public Receiver {
        public:
            void add(const Unknown& /*u*/, Colour /*w*/) override {}
        };

        // A line on its way to its next event.
        struct Thread {
            enum class At { EMPTY, ENTER, INSIDE, LEAVE } at = At::EMPTY;
            Vec3 point{}, direction{};
            // Where it left its source.
            Vec3 start{};
            int cell = -1, face = -1;
            Vec2 st;
            Handle handle;
            // The share of the source's light it still carries, and where that light comes from.
            Colour weight{1.0, 1.0, 1.0};
            ArrivalPlace place;
            std::uint64_t key = 0;
            int events = 0, steps = 0;
            // It went on straight from an event, or through a cell that lets no connection pass the same way.
            bool passed = false;
            // The cell of its first event, such a passage included.
            int first = -1;
            // What it met: nothing more, an event, or a passage that turned it; the line it was asked with.
            enum class Met { NOTHING, EVENT, TURNED } met = Met::NOTHING;
            Line line;
            Answer answer;
            Vec3 at_point{};
        };

        class Walk {
        public:
            Walk(const Carrier& carrier, const AssembledScene& scene, const UnfoundCounts& counts,
                 const std::vector<std::unique_ptr<EntryLocator>>& locators)
                : carrier_(carrier), scene_(scene), counts_(counts), locators_(locators) {}

            // The light of one cell of a sheet: the cell's own line, drawn in it, decides what becomes of all of it,
            // which is right in the mean whatever lies in the cell; where the four corners of the cell go the same way,
            // the light is spread between them.
            void lay(const UnfoundSheet& sheet, const UnfoundSheet::Cell& cell, std::uint64_t key);

            UnfoundDeposits out;
            UnfoundWork work;
            // Whether a line met a branch first, in the cell the present sheet is for.
            bool met_first = false;

        private:
            // The line of a cell and, while they go the same way, its corners.
            struct Beam {
                Thread line;
                std::array<Thread, 4> corners;
                bool spread = false;
                // Its first event was a branch; before that a beam is only followed.
                bool unfound = false;
                // The power it stands for.
                Colour power{};
            };

            const UnifiedCell& cell(int i) const { return carrier_.cell(i); }
            // `enters`: the light that crosses the in-entries on the way, which are booked with it; null: not booked.
            void next_event(Thread& t, const Colour* enters);
            // Follows the beam to its next event, and goes on from there by every branch.
            void follow(Beam beam);
            void go_on(const Beam& beam);
            // Whether a branch goes on: one that carries a small share of its cell's light by a draw, its light kept in
            // the mean.
            bool stays(Beam* b) const;
            Thread leaving(Vec2 at, std::uint64_t key) const;
            // The ray slots of an event that are not lines of its narrow lobes.
            static int branches(const Answer& a) { return a.lines - std::clamp(a.handle.lattice, 0, a.lines); }
            // Whether the corners met what the line met, on one surface.
            bool together(const Beam& b) const;
            bool may_branch(const Thread& t) const {
                return t.met == Thread::Met::TURNED || (t.met == Thread::Met::EVENT && t.answer.lines > 0);
            }
            bool is_lobe(const Thread& t, int slot, Vec3 direction) const {
                const RayPart& rays = cell(t.cell).rays;
                return rays.line_kernel &&
                       rays.line_kernel(t.answer.handle, slot, Toward{false, direction}).has_value();
            }
            // What the cell lets a connection from p to q, both on its border, take through.
            static Colour passage(const UnifiedCell& c, Vec3 p, Vec3 q);
            // The straight way from the event back to the source is closed to a connection.
            bool closed(const Thread& t) const;
            static void turn(Thread& t, Vec3 event, Vec3 start, Vec3 direction);
            // The width at the line's event of the beam between the corners as they went out of the last event they had
            // in common with it: its cell lays the line's light over that much of the surface it met.
            void widen(Thread* line, const std::array<Thread, 4>& corners) const;
            // Its light laid where it is, if it is wanted there.
            void land(const Beam& b);
            static LightAt met(const Thread& t) {
                return {t.cell, t.line, t.answer, t.at_point, t.direction, t.weight, t.place};
            }
            static std::array<LightAt, 4> met(const std::array<Thread, 4>& t) {
                return {met(t[0]), met(t[1]), met(t[2]), met(t[3])};
            }

            const Carrier& carrier_;
            const AssembledScene& scene_;
            const UnfoundCounts& counts_;
            const std::vector<std::unique_ptr<EntryLocator>>& locators_;
            const UnfoundSheet* sheet_ = nullptr;
            // The power of the present cell.
            Real whole_ = 0.0;
        };

        void Walk::next_event(Thread& t, const Colour* enters) {
            t.met = Thread::Met::NOTHING;
            while (t.steps < counts_.max_steps && t.events < counts_.max_events &&
                   largest(t.weight) > numerics().walk_cut_weight) {
                if (t.at == Thread::At::EMPTY) {
                    CarrierHit h;
                    if (!carrier_.first_region(t.point, t.direction, t.cell, t.key, &h)) {
                        return;
                    }
                    t.at = Thread::At::ENTER;
                    t.cell = h.cell;
                    t.face = h.face;
                    t.st = h.st;
                    t.point = h.point;
                }
                const UnifiedCell& c = cell(t.cell);
                if (!c.rays.present() || c.declaration.gives == Gives::FIELD_ONLY) {
                    return;
                }
                ++t.steps;
                ++work.answers;
                Line line;
                line.carries = Line::Carries::LIGHT;
                line.weight = t.weight;
                line.key = mix64(t.key ^ KEY_NEXT ^ mix64(static_cast<std::uint64_t>(t.cell) + 1));
                line.direction = c.placement.to_local_direction(t.direction);
                if (t.at == Thread::At::ENTER) {
                    line.start = Line::Start::ENTER;
                    line.face = t.face;
                    line.st = t.st;
                    if (enters != nullptr && locators_[static_cast<std::size_t>(t.cell)]) {
                        const int in = locators_[static_cast<std::size_t>(t.cell)]->find(t.face, t.st, line.direction);
                        if (in >= 0) {
                            out.entered.emplace_back(scene_.numbering.in_global[static_cast<std::size_t>(t.cell)]
                                                                               [static_cast<std::size_t>(in)],
                                                     *enters * t.weight);
                        }
                    }
                } else {
                    line.start = t.at == Thread::At::LEAVE ? Line::Start::LEAVE : Line::Start::INSIDE;
                    line.handle = t.handle;
                    line.origin = c.placement.to_local(t.point);
                }
                Unwritten rows;
                const Answer a = c.rays.answer(line, rows);
                if (a.kind == Answer::Kind::EVENT) {
                    t.met = Thread::Met::EVENT;
                    t.first = t.first < 0 ? t.cell : t.first;
                    t.line = line;
                    t.answer = a;
                    t.at_point = c.placement.to_world(a.point);
                    return;
                }
                if (a.kind != Answer::Kind::PASS) {
                    return;
                }
                const bool straight = continues_straight(line, a.direction);
                const Vec3 exit = c.placement.to_world(a.point);
                if (!straight || !c.abilities.has(Ability::PASSES_UNCHANGED)) {
                    const bool shut = !straight || !(largest(passage(c, t.point, exit)) > 0.0);
                    t.passed = t.passed || (straight && shut);
                    t.first = t.first < 0 && shut ? t.cell : t.first;
                }
                if (!straight) {
                    turn(t, t.point, exit, c.placement.to_world_direction(a.direction));
                }
                t.weight = a.weight;
                t.point = exit;
                const int left = t.cell;
                const Across x = carrier_.across(t.cell, a.face, t.point, t.key);
                if (x.cell >= 0) {
                    t.at = Thread::At::ENTER;
                    t.cell = x.cell;
                    t.face = x.face;
                    t.st = x.st;
                } else {
                    t.at = Thread::At::EMPTY;
                }
                if (!straight) {
                    t.met = Thread::Met::TURNED;
                    t.answer = a;
                    // The cell that turned it: the corners of a beam must have it in common.
                    t.line.face = left;
                    ++t.events;
                    return;
                }
            }
        }

        // The place is as far behind the start as the light had come, along its new direction.
        void Walk::turn(Thread& t, Vec3 event, Vec3 start, Vec3 direction) {
            t.place.from = t.place.far ? -1.0 * direction
                                       : start - (length(event - t.place.from) + length(start - event)) * direction;
            t.direction = direction;
        }

        Colour Walk::passage(const UnifiedCell& c, Vec3 p, Vec3 q) {
            LineSegment way;
            way.origin = c.placement.to_local(p);
            way.length = length(q - p);
            if (!c.rays.transmit || !(way.length > 0.0)) {
                return c.rays.transmit ? Colour{1.0, 1.0, 1.0} : Colour{};
            }
            way.direction = c.placement.to_local_direction((1.0 / way.length) * (q - p));
            RayExit exit;
            if (ray_exit(c.geometry, way.origin, way.direction, exit)) {
                way.face = exit.face;
                way.st = exit.st;
            }
            return c.rays.transmit(way);
        }

        bool Walk::closed(const Thread& t) const {
            if (!t.passed) {
                return false;
            }
            // It has not turned yet, so that way is the one it came by.
            const Colour open =
                general_transmittance(carrier_, t.cell, t.at_point, t.start, carrier_.inside(t.start), t.key);
            return !(largest(open) > 0.0);
        }

        bool Walk::together(const Beam& b) const {
            const Thread& t = b.line;
            for (const Thread& o : b.corners) {
                if (o.met != t.met || (t.met == Thread::Met::TURNED && o.line.face != t.line.face)) {
                    return false;
                }
                // (Of a lobe that is narrow at one corner and broad at the next the lines differ in number; they go on
                // from the line alone.)
                if (t.met == Thread::Met::EVENT && (o.cell != t.cell || branches(o.answer) != branches(t.answer) ||
                                                    (o.answer.patch >= 0) != (t.answer.patch >= 0))) {
                    return false;
                }
            }
            if (t.met != Thread::Met::EVENT) {
                return true;
            }
            // The line lies between its corners: with one of them in its place they are one surface too.
            const std::array<LightAt, 4> corners = met(b.corners);
            return one_surface(carrier_, corners) &&
                   one_surface(carrier_, {corners[0], corners[1], met(t), corners[3]});
        }

        void Walk::land(const Beam& b) {
            if (b.spread) {
                lay_beam(carrier_, scene_.numbering, met(b.corners), b.power, &out);
            } else {
                lay_line(carrier_, scene_.numbering, met(b.line), b.power, &out);
            }
        }

        bool Walk::stays(Beam* b) const {
            const Real weight = largest(b->line.weight);
            // A beam stands for a place, so its faint light is worth the way; a line alone is a draw as it is.
            const Real target =
                b->spread ? WalkOptions{}.branch_target : std::max(WalkOptions{}.branch_target, counts_.branch_target);
            const Real chance = branch_survival(weight, largest(b->power) / whole_, target, numerics().walk_cut_weight);
            if (!(weight > 0.0) || (chance < 1.0 && keyed_uniform(b->line.key, 0, 0, BRANCH_DRAW) >= chance)) {
                return false;
            }
            b->power = (Real(1.0) / chance) * b->power;
            return true;
        }

        void Walk::widen(Thread* line, const std::array<Thread, 4>& corners) const {
            const Placement& placement = cell(line->cell).placement;
            const Vec3 n = placement.to_world_direction(line->answer.visibility.geometric_normal);
            const Real facing = dot(line->direction, n);
            std::array<Vec3, 4> x;
            for (std::size_t k = 0; k < 4; ++k) {
                const Real along = dot(corners[k].direction, n), depth = dot(line->at_point - corners[k].point, n);
                if (!(along * facing > 0.0) || !(depth * facing > 0.0)) {
                    return;  // a corner that never comes to that plane: the line keeps to its point
                }
                x[k] = corners[k].point + (depth / along) * corners[k].direction;
            }
            const auto across = [&](Vec3 v) {
                return placement.to_local_direction(v - dot(v, line->direction) * line->direction);
            };
            line->line.beam_u = across(0.5 * ((x[1] - x[0]) + (x[2] - x[3])));
            line->line.beam_v = across(0.5 * ((x[3] - x[0]) + (x[2] - x[1])));
        }

        void Walk::follow(Beam b) {
            ++work.beams;
            next_event(b.line, b.unfound ? &b.power : nullptr);
            if (b.line.met == Thread::Met::NOTHING || (!b.unfound && !b.line.passed && !may_branch(b.line))) {
                return;  // a broad surface, met first: its light is found
            }
            if (!b.unfound && b.line.first != sheet_->turned_by) {
                return;  // the sheet of another cell has it
            }
            met_first = true;
            if (b.spread) {
                const std::array<Thread, 4> before = b.corners;
                for (Thread& t : b.corners) {
                    next_event(t, nullptr);
                }
                b.spread = together(b);
                if (!b.spread && b.line.met == Thread::Met::EVENT) {
                    widen(&b.line, before);
                }
            }
            if (!b.spread) {
                ++work.singles;
            }
            go_on(b);
        }

        void Walk::go_on(const Beam& b) {
            const Thread& at = b.line;
            if (at.met == Thread::Met::TURNED) {
                Beam next = b;
                next.unfound = true;
                follow(next);
                return;
            }
            const bool here = b.unfound || closed(at);
            if (here) {
                land(b);
            }
            const UnifiedCell& c = cell(at.cell);
            const int lines = c.rays.line ? at.answer.lines : 0;
            const int lattice = std::clamp(at.answer.handle.lattice, 0, lines);
            // The line after ray slot `slot` of its event; a lobe is a place of its own.
            const auto after = [&](const Thread& t, int slot, std::uint64_t key, bool lobe, Real factor, Thread* next) {
                const Vec2 u{keyed_uniform(key, 0, static_cast<std::uint64_t>(slot), PURPOSE_SLOT),
                             keyed_uniform(key, 0, static_cast<std::uint64_t>(slot), PURPOSE_SLOT + 1)};
                const LineDraw d = c.rays.line(t.answer.handle, slot, u);
                *next = t;
                next->at = Thread::At::LEAVE;
                next->handle = t.answer.handle;
                next->weight = factor * (t.weight * d.weight);
                next->point = c.placement.to_world(d.origin);
                next->events = t.events + 1;
                next->key = mix64(key ^ (static_cast<std::uint64_t>(slot) + 1));
                if (lobe) {
                    next->direction = c.placement.to_world_direction(d.direction);
                    next->place = {next->point, false};
                    return true;
                }
                if (continues_straight(t.line, d.direction)) {
                    next->passed = true;
                    return false;
                }
                turn(*next, t.at_point, next->point, c.placement.to_world_direction(d.direction));
                return true;
            };
            for (int slot = 0; slot < lines - lattice; ++slot) {
                const LineDraw way = c.rays.line(at.answer.handle, slot, {0.5, 0.5});
                const bool lobe = is_lobe(at, slot, way.direction);
                if (lobe && !here) {
                    continue;  // found from this event
                }
                Beam next = b;
                next.unfound = after(at, slot, at.key, lobe, 1.0, &next.line) || here;
                if (!stays(&next)) {
                    continue;
                }
                for (std::size_t k = 0; b.spread && k < 4; ++k) {
                    after(b.corners[k], slot, b.corners[k].key, lobe, 1.0, &next.corners[k]);
                }
                follow(next);
            }
            if (lattice > 0 && here) {
                // Of the lines of the narrow lobes one goes on, with the weight of all.
                const std::uint64_t key = mix64(at.key ^ KEY_NEXT);
                const int pick =
                    std::min(lattice - 1, static_cast<int>(keyed_uniform(key, 0, 0, PURPOSE_LOBE) * lattice));
                Beam next = b;
                next.spread = false;
                next.unfound = true;
                after(at, lines - lattice + pick, key, true, static_cast<Real>(lattice), &next.line);
                if (stays(&next)) {
                    follow(next);
                }
            }
        }

        Thread Walk::leaving(Vec2 at, std::uint64_t key) const {
            const UnfoundSheet::Corner c = sheet_->corner(at.x, at.y);
            Thread t;
            t.point = t.start = c.point;
            t.direction = c.direction;
            t.place = sheet_->far ? ArrivalPlace{-1.0 * c.direction, true} : ArrivalPlace{c.point, false};
            t.key = key;
            if (sheet_->origin_cell >= 0) {
                t.at = Thread::At::INSIDE;
                t.cell = sheet_->origin_cell;
            }
            return t;
        }

        void Walk::lay(const UnfoundSheet& sheet, const UnfoundSheet::Cell& r, std::uint64_t key) {
            sheet_ = &sheet;
            Beam b;
            b.power = sheet.power(r);
            whole_ = largest(b.power);
            if (!(whole_ > 0.0)) {
                return;
            }
            const Real u = keyed_uniform(key, 0, 0, PURPOSE_LINE), v = keyed_uniform(key, 0, 1, PURPOSE_LINE);
            b.line = leaving({r.a0 + u * (r.a1 - r.a0), r.b0 + v * (r.b1 - r.b0)}, key);
            b.corners = {leaving({r.a0, r.b0}, key), leaving({r.a1, r.b0}, key), leaving({r.a1, r.b1}, key),
                         leaving({r.a0, r.b1}, key)};
            b.spread = true;
            follow(b);
        }

    }  // namespace

    UnfoundDeposits follow_unfound(const Carrier& carrier, const AssembledScene& scene,
                                   const std::vector<UnfoundSheet>& sheets, const UnfoundCounts& counts,
                                   UnfoundWork* work) {
        if (counts.max_events < 1 || counts.max_steps < 1 || !(counts.branch_target >= 0.0)) {
            throw std::invalid_argument(
                "unfound: the events and the steps are counts of 1 or more, the target is 0 or more");
        }
        UnfoundDeposits out;
        if (sheets.empty()) {
            return out;
        }
        std::vector<std::unique_ptr<EntryLocator>> locators;
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            locators.push_back(
                cell.geometry.has_region()
                    ? std::make_unique<EntryLocator>(cell.geometry, scene.cell_entries[static_cast<std::size_t>(c)])
                    : nullptr);
        }
        // The cells go by runs of a fixed number, whose deposits are joined in their order whatever the threads.
        struct Run {
            std::size_t sheet = 0, first = 0;
        };
        std::vector<Run> runs;
        for (std::size_t s = 0; s < sheets.size(); ++s) {
            for (std::size_t k = 0; k < sheets[s].cells.size(); k += RUN) {
                runs.push_back({s, k});
            }
        }
        std::vector<UnfoundDeposits> parts(runs.size());
        // By sheet: whether a line of it met first the cell it is for.
        std::vector<char> met(sheets.size(), 0);
#pragma omp parallel
        {
            Walk walk(carrier, scene, counts, locators);
#pragma omp for schedule(dynamic, 1)
            for (std::size_t p = 0; p < runs.size(); ++p) {
                const UnfoundSheet& sheet = sheets[runs[p].sheet];
                walk.met_first = false;
                for (std::size_t k = runs[p].first; k < std::min(sheet.cells.size(), runs[p].first + RUN); ++k) {
                    walk.lay(sheet, sheet.cells[k], mix64(sheet.key ^ static_cast<std::uint64_t>(k)));
                }
                if (walk.met_first) {
#pragma omp atomic write
                    met[runs[p].sheet] = 1;
                }
                walk.work.answers += walk.out.answers;
                walk.work.arrivals += static_cast<long>(walk.out.arrivals.size());
                parts[p] = std::move(walk.out);
                walk.out = UnfoundDeposits{};
            }
#pragma omp critical(unfound_work)
            {
                if (work != nullptr) {
                    work->answers += walk.work.answers;
                    work->beams += walk.work.beams;
                    work->singles += walk.work.singles;
                    work->arrivals += walk.work.arrivals;
                }
            }
        }
        for (UnfoundDeposits& part : parts) {
            out.append(std::move(part));
        }
        if (work != nullptr) {
            std::map<int, bool> by_cell;
            for (std::size_t s = 0; s < sheets.size(); ++s) {
                bool& any = by_cell[sheets[s].turned_by];
                any = any || met[s] != 0;
            }
            for (const auto& [cell, any] : by_cell) {
                ++work->turning;
                work->unmet += any ? 0 : 1;
            }
        }
        return out;
    }

}  // namespace bolt::carry_detail
