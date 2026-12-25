#include "light_threads.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/backend/carry/walk.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt::carry_detail {

    namespace {

        constexpr std::uint64_t PURPOSE_SLOT = 100;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // The rows on the way are the medium's, which are not followed; an event's are written where it is laid.
        class Unwritten : public Receiver {
        public:
            void add(const Unknown& /*u*/, Colour /*w*/) override {}
        };

    }  // namespace

    std::vector<std::unique_ptr<EntryLocator>> entry_locators(const Carrier& carrier, const AssembledScene& scene) {
        std::vector<std::unique_ptr<EntryLocator>> out;
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            out.push_back(
                cell.geometry.has_region()
                    ? std::make_unique<EntryLocator>(cell.geometry, scene.cell_entries[static_cast<std::size_t>(c)])
                    : nullptr);
        }
        return out;
    }

    Thread LightThreads::leaving(const UnfoundSheet& sheet, Vec2 at, std::uint64_t key) {
        const UnfoundSheet::Corner c = sheet.corner(at.x, at.y);
        Thread t;
        t.point = t.start = c.point;
        t.direction = c.direction;
        t.place = sheet.far ? ArrivalPlace{-1.0 * c.direction, true} : ArrivalPlace{c.point, false};
        t.key = key;
        if (sheet.origin_cell >= 0) {
            t.at = Thread::At::INSIDE;
            t.cell = sheet.origin_cell;
            if (sheet.leaves) {
                t.at = sheet.leaves->start == Line::Start::LEAVE ? Thread::At::LEAVE : Thread::At::INSIDE;
                t.handle = sheet.leaves->handle;
                t.face = sheet.leaves->face;
                t.st = sheet.leaves->st;
            }
        }
        return t;
    }

    bool LightThreads::after(const Thread& t, int slot, std::uint64_t key, bool lobe, Real factor, Thread* next,
                             const Vec2* numbers) const {
        const UnifiedCell& c = cell(t.cell);
        const Vec2 u = numbers != nullptr
                           ? *numbers
                           : Vec2{keyed_uniform(key, 0, static_cast<std::uint64_t>(slot), PURPOSE_SLOT),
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
            const Vec3 n = t.answer.visibility.geometric_normal;
            const Real leaves = std::abs(dot(d.direction, n));
            next->glint = leaves > 0 ? d.density * std::abs(dot(t.line.direction, n)) / leaves : Real(0);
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
    }

    void LightThreads::next_event(Thread& t, const Colour* enters) {
        t.met = Thread::Met::NOTHING;
        while (t.steps < max_steps_ && t.events < max_events_ && largest(t.weight) > numerics().walk_cut_weight) {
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
                        out.entered.emplace_back(
                            scene_.numbering.in(static_cast<std::size_t>(t.cell), static_cast<std::size_t>(in)),
                            *enters * t.weight);
                    }
                }
            } else {
                line.start = t.at == Thread::At::LEAVE ? Line::Start::LEAVE : Line::Start::INSIDE;
                line.face = t.at == Thread::At::INSIDE ? t.face : -1;
                line.st = t.at == Thread::At::INSIDE ? t.st : Vec2{};
                line.handle = t.handle;
                line.origin = c.placement.to_local(t.point);
            }
            Unwritten rows;
            const Answer a = c.rays.answer(line, rows);
            if (a.kind == Answer::Kind::EVENT) {
                t.met = Thread::Met::EVENT;
                t.first_at = t.first < 0 ? c.placement.to_world(a.point) : t.first_at;
                t.first = t.first < 0 ? t.cell : t.first;
                t.begun = t.begun < 0 ? t.cell : t.begun;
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
                t.first_at = t.first < 0 && shut ? t.point : t.first_at;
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
                t.begun = t.begun < 0 ? left : t.begun;
                ++t.events;
                return;
            }
        }
    }

    // The place is as far behind the start as the light had come, along its new direction.
    void LightThreads::turn(Thread& t, Vec3 event, Vec3 start, Vec3 direction) {
        t.place.from =
            t.place.far ? -1.0 * direction : start - (length(event - t.place.from) + length(start - event)) * direction;
        t.direction = direction;
    }

    Colour LightThreads::passage(const UnifiedCell& c, Vec3 p, Vec3 q) {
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

    void LightThreads::widen(Thread* line, const std::array<Thread, 4>& corners) const {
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


}  // namespace bolt::carry_detail
