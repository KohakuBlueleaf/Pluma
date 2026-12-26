#include "bolt/backend/gaze/follow.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/carry/turned/sharp_turns.hpp"
#include "bolt/backend/gaze/row.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"

namespace bolt::gaze {

    namespace {

        // What a number of the follower decides (with the line's key).
        constexpr std::uint64_t PURPOSE_LINE = 100;  // + 2 i, + 2 i + 1
        constexpr std::uint64_t PURPOSE_LATTICE_PICK = 3100;
        constexpr std::uint64_t KEY_STEP = 0x51ed2701f3a5c2b7ULL;
        constexpr std::uint64_t KEY_LINE = 0x2545f4914f6cdd1dULL;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        struct Packet {
            enum class At { EMPTY, ENTER, INSIDE, LEAVE } at = At::EMPTY;
            Vec3 point{}, direction{};
            int cell = -1, face = -1;
            Vec2 st;
            Handle handle;
            // The weight as the cells are given it, and the factor of the branches that were thinned.
            Colour weight{};
            Real gain = 1;
            bool lattice_met = false;
            // Whether it was turned on its way, not only passed: until now, and before it entered this cell.
            bool turned = false, turned_before = false;
            front::Way way = front::Way::STRAIGHT;
            int turned_by = -1;
            int steps = 0;
            std::uint64_t key = 0;
        };

        class Follower {
        public:
            Follower(World& world, const GazeCounts& counts, const LineStart& start)
                : world_(world), carrier_(world.carrier()), counts_(counts), stream_(start.key),
                  scale_(largest(start.weight)) {
                if (counts.line_steps < 1) {
                    throw std::invalid_argument("gaze: a line needs a count of answers of 1 or more");
                }
                Packet p;
                p.at = start.at == LineStart::At::EMPTY   ? Packet::At::EMPTY
                       : start.at == LineStart::At::ENTER ? Packet::At::ENTER
                                                          : Packet::At::INSIDE;
                p.point = start.point;
                p.direction = start.direction;
                p.cell = start.cell;
                p.face = start.face;
                p.st = start.st;
                p.weight = start.weight;
                p.key = mix64(start.key);
                p.way = start.way;
                p.turned_by = start.turned_by;
                stack_.push_back(p);
            }

            Followed run() {
                while (scale_ > 0 && !stack_.empty()) {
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

            // Whether the line meets a region, entered then; one that meets none is given back.
            bool enter_next(Packet* p) {
                CarrierHit hit;
                if (!carrier_.first_region(p->point, p->direction, p->cell, p->key, &hit)) {
                    out_.left.push_back({p->direction, p->gain * p->weight, p->turned});
                    return false;
                }
                p->at = Packet::At::ENTER;
                p->cell = hit.cell;
                p->face = hit.face;
                p->st = hit.st;
                p->point = hit.point;
                return true;
            }

            static Line line_of(const Packet& p, const UnifiedCell& cell) {
                Line line;
                line.carries = Line::Carries::RADIANCE;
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

            [[noreturn]] static void refuse(int cell, const char* what) {
                throw std::runtime_error("gaze: cell " + std::to_string(cell) + " " + what);
            }

            // Whether the event has a part its own ray lines do not hold: what the field-law line would carry.
            bool has_broad_part(const Packet& p, const RayPart& rays, const Answer& a) const {
                const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(a.lines);
                return !rays.line ||
                       largest(rays.line(a.handle, a.lines, {uniform(p, purpose), uniform(p, purpose + 1)}).weight) > 0;
            }

            // The row, the value and the emission of an answer.
            void take_broad(const Packet& p, const RowItems& items, const Answer& a) {
                if (!items.empty()) {
                    EventRow row = row_on_unknowns(world_.asset(p.cell).bound, world_.asset(p.cell), items);
                    for (RowItems* part : {&row.on, &row.laid}) {
                        for (auto& item : *part) {
                            item.second = p.gain * item.second;
                        }
                    }
                    LineEnd end{p.cell, std::move(row.on), std::move(row.laid), p.turned_before};
                    out_.ends.push_back(std::move(end));
                    out_.weights.push_back(p.gain * p.weight);
                    out_.places.push_back(world_.cell(p.cell).placement.to_world(a.point));
                }
                if (a.kind == Answer::Kind::EMIT) {
                    out_.emitted.push_back({p.cell, p.turned_before, p.gain * a.radiance, p.turned && !p.turned_before,
                                            p.way, p.turned_by});
                } else if (a.kind == Answer::Kind::PASS && largest(a.radiance) > 0) {
                    // (What it lets through beside that has not turned here.)
                    out_.emitted.push_back({p.cell, p.turned_before, p.gain * a.radiance, false, p.way, p.turned_by});
                } else if (a.kind == Answer::Kind::EVENT && a.value) {
                    out_.emitted.push_back(
                        {p.cell, p.turned_before, p.gain * *a.value, p.turned && !p.turned_before, p.way, p.turned_by});
                }
            }

            // The line after a PASS: into the cell across the face, or into the empty space.
            void pass(Packet* p, const UnifiedCell& cell, const Line& line, const Answer& a) {
                if (!continues_straight(line, a.direction)) {
                    p->turned = true;
                    p->way = front::after(p->way, front::Turn::SHARP);
                    p->turned_by = p->cell;
                    p->direction = cell.placement.to_world_direction(a.direction);
                }
                p->point = cell.placement.to_world(a.point);
                p->weight = a.weight;
                p->turned_before = p->turned;
                const Across across = carrier_.across(p->cell, a.face, p->point, p->key);
                p->at = across.cell >= 0 ? Packet::At::ENTER : Packet::At::EMPTY;
                if (across.cell >= 0) {
                    p->cell = across.cell;
                    p->face = across.face;
                    p->st = across.st;
                }
            }

            // The ray lines of an event that go on, pushed. The field-law line is not among them: the
            // row stands for it.
            void branch(const Packet& p, const UnifiedCell& cell, const RayPart& rays, const Line& line,
                        const Answer& a) {
                if (!rays.line || a.lines < 1) {
                    return;
                }
                const Real pick = uniform(p, PURPOSE_LATTICE_PICK);
                for (const GoesOn& on : lines_that_go_on(a.lines, a.handle.lattice, p.lattice_met, pick)) {
                    const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(on.index);
                    const LineDraw d = rays.line(a.handle, on.index, {uniform(p, purpose), uniform(p, purpose + 1)});
                    Packet child = p;
                    child.at = Packet::At::LEAVE;
                    child.point = cell.placement.to_world(d.origin);
                    const bool straight = continues_straight(line, d.direction);
                    const front::Turn turn = turn_of(cell, rays, a, on.index, d.direction);
                    child.turned_by = p.cell;
                    child.way = straight && turn != front::Turn::LOBE ? p.way : front::after(p.way, turn);
                    if (!straight) {
                        child.turned = true;
                        child.direction = cell.placement.to_world_direction(d.direction);
                    }
                    child.handle = a.handle;
                    child.weight = on.factor * (p.weight * d.weight);
                    child.lattice_met = p.lattice_met || on.of_lattice;
                    child.key = mix64(p.key ^ (KEY_LINE * static_cast<std::uint64_t>(on.index + 1)));
                    if (sharp_split(a.lines, a.handle.lattice, on.index)) {
                        const Real kept = branch_survival(largest(child.weight) / scale_, child.gain,
                                                          counts_.branch_target, numerics().walk_cut_weight);
                        if (kept < 1) {
                            if (uniform(child, BRANCH_DRAW) >= kept) {
                                continue;
                            }
                            child.gain /= kept;
                        }
                    }
                    if (largest(child.weight) > 0) {
                        stack_.push_back(child);
                    }
                }
            }

            void carry(Packet p) {
                for (;;) {
                    if (p.at == Packet::At::EMPTY && !enter_next(&p)) {
                        return;
                    }
                    const bool light = !(largest(p.weight) > scale_ * numerics().walk_cut_weight);
                    if (light || p.steps >= counts_.line_steps) {
                        Colour& cut = light ? out_.cut.by_weight : out_.cut.by_steps;
                        cut = cut + p.gain * p.weight;
                        return;
                    }
                    const UnifiedCell& cell = carrier_.cell(p.cell);
                    const RayPart& rays = world_.asset(p.cell).rays;
                    if (!rays.present()) {
                        refuse(p.cell, "has no ray part");
                    }
                    ++p.steps;
                    p.key = mix64(p.key ^ KEY_STEP);
                    ++out_.segments;
                    const Line line = line_of(p, cell);
                    RowReceiver row;
                    const Answer a = rays.answer(line, row);
                    if (a.kind == Answer::Kind::EVENT && row.items.empty() && has_broad_part(p, rays, a)) {
                        refuse(p.cell, "answers a broad event of a line that carries RADIANCE with no row");
                    }
                    take_broad(p, row.items, a);
                    switch (a.kind) {
                        case Answer::Kind::ENDED:
                            out_.cut.by_budget = out_.cut.by_budget + p.gain * a.unresolved;
                            return;
                        case Answer::Kind::EMIT:
                            return;
                        case Answer::Kind::PASS:
                            if (!(largest(a.weight) > 0)) {
                                return;
                            }
                            pass(&p, cell, line, a);
                            continue;
                        case Answer::Kind::EVENT:
                            ++out_.events;
                            branch(p, cell, rays, line, a);
                            return;
                    }
                }
            }

            World& world_;
            const Carrier& carrier_;
            const GazeCounts& counts_;
            const std::uint64_t stream_;
            // The largest channel of the weight the line started with.
            const Real scale_;
            std::vector<Packet> stack_;
            Followed out_;
        };

    }  // namespace

    Followed follow(World& world, const LineStart& start, const GazeCounts& counts) {
        return Follower(world, counts, start).run();
    }

}  // namespace bolt::gaze
