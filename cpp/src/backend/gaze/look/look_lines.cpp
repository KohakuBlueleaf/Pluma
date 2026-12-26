#include "look_lines.hpp"

#include <algorithm>
#include <optional>

#include "bolt/backend/carry/turned/sharp_turns.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"

namespace bolt::gaze {

    namespace {

        // What a number of a try decides (with the try's key).
        enum Purpose : std::uint64_t {
            PURPOSE_OPENING = 1,
            PURPOSE_BRANCH,
            PURPOSE_LINE  // + 2 i, + 2 i + 1
        };
        constexpr std::uint64_t LOOK_STREAM = 0x6c6f6f6b5f6c696eULL;
        constexpr std::uint64_t KEY_STEP = 0x51ed2701f3a5c2b7ULL;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        class Discard : public Receiver {
        public:
            void add(const Unknown&, Colour) override {}
        };

        // Where a line stands when it has left the seen cell: ready for the follower, its weight what passing
        // and turning left of 1, over the chance of the way it took.
        struct Out {
            LineStart next;
            bool turned = false;
        };

        // The line that enters a cell carried to its exit along one way: at an event one branch, drawn in
        // proportion to its largest channel, its weight divided by that chance. Nothing where the way ends on a
        // broad surface or absorbs all, whose part of the light is no part of what comes through.
        std::optional<Out> pass_through(World& world, LineStart in, const GazeCounts& counts, LookCounts* done) {
            const UnifiedCell& cell = world.cell(in.cell);
            const RayPart& rays = world.asset(in.cell).rays;
            if (!rays.present()) {
                return std::nullopt;
            }
            Line line;
            line.start = Line::Start::ENTER;
            line.carries = Line::Carries::RADIANCE;
            line.face = in.face;
            line.st = in.st;
            line.direction = cell.placement.to_local_direction(in.direction);
            line.weight = {1, 1, 1};
            line.key = in.key;
            Out out;
            Vec3 direction = in.direction;
            for (int step = 0; step < counts.line_steps; ++step) {
                Discard row;
                const Answer a = rays.answer(line, row);
                ++done->segments;
                const auto number = [&](std::uint64_t purpose) { return keyed_uniform(line.key, 0, 0, purpose); };
                if (a.kind == Answer::Kind::PASS) {
                    if (!(largest(a.weight) > 0)) {
                        return std::nullopt;
                    }
                    if (!continues_straight(line, a.direction)) {
                        direction = cell.placement.to_world_direction(a.direction);
                        out.turned = true;
                        out.next.way = front::after(out.next.way, front::Turn::SHARP);
                        out.next.turned_by = in.cell;
                    }
                    out.next.point = cell.placement.to_world(a.point);
                    out.next.direction = direction;
                    out.next.weight = a.weight;
                    out.next.key = mix64(line.key ^ KEY_STEP);
                    const Across across = world.carrier().across(in.cell, a.face, out.next.point, line.key);
                    out.next.at = across.cell >= 0 ? LineStart::At::ENTER : LineStart::At::EMPTY;
                    out.next.cell = across.cell >= 0 ? across.cell : in.cell;
                    out.next.face = across.face;
                    out.next.st = across.st;
                    return out;
                }
                if (a.kind != Answer::Kind::EVENT || !rays.line || a.lines < 1) {
                    return std::nullopt;
                }
                ++done->events;
                std::vector<LineDraw> ways;
                Real all = 0;
                for (int i = 0; i < a.lines; ++i) {
                    const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(i);
                    ways.push_back(rays.line(a.handle, i, {number(purpose), number(purpose + 1)}));
                    all += largest(ways.back().weight);
                }
                if (!(all > 0)) {
                    return std::nullopt;
                }
                Real at = number(PURPOSE_BRANCH) * all;
                std::size_t way = 0;
                for (std::size_t i = 0; i < ways.size(); ++i) {
                    const Real part = largest(ways[i].weight);
                    if (part > 0) {
                        way = i;  // (the last that sends anything, where rounding runs past the end)
                        if (at < part) {
                            break;
                        }
                        at -= part;
                    }
                }
                const LineDraw& d = ways[way];
                line.weight = (all / largest(d.weight)) * (line.weight * d.weight);
                if (!(largest(line.weight) > numerics().walk_cut_weight)) {
                    return std::nullopt;
                }
                const bool straight = continues_straight(line, d.direction);
                const front::Turn turn = turn_of(cell, rays, a, static_cast<int>(way), d.direction);
                out.next.way = straight && turn != front::Turn::LOBE ? out.next.way : front::after(out.next.way, turn);
                out.next.turned_by = in.cell;
                if (!straight) {
                    direction = cell.placement.to_world_direction(d.direction);
                    out.turned = true;
                }
                line.start = Line::Start::LEAVE;
                line.handle = a.handle;
                line.origin = d.origin;
                line.direction = d.direction;
                line.key = mix64(line.key ^ KEY_STEP);
            }
            return std::nullopt;
        }

    }  // namespace

    void draw_lines(World& world, Port in, std::span<const Opening> openings, int count, const GazeCounts& counts,
                    Relation* relation, LookCounts* done) {
        if (openings.empty()) {
            return;
        }
        const std::uint64_t stream =
            mix64(mix64(LOOK_STREAM ^ counts.stream) ^ mix64(static_cast<std::uint64_t>(in.cell) + 1)) ^
            mix64(static_cast<std::uint64_t>(in.entry) + 1);
        // The openings that let something out, and the sum of what they let out up to each.
        std::vector<Out> found;
        std::vector<Real> before;
        Real all = 0;
        // (Again with other numbers where none did: a way can be missed that has a small chance.)
        for (std::size_t t = 0;
             found.empty() && t < std::max(openings.size(), static_cast<std::size_t>(counts.max_tries));
             t += openings.size()) {
            for (std::size_t k = 0; k < openings.size(); ++k) {
                LineStart start = openings[k].line;
                start.key = mix64(stream ^ mix64(t + k));
                ++relation->tried;
                ++done->lines;
                if (std::optional<Out> out = pass_through(world, start, counts, done)) {
                    all += openings[k].measure * largest(out->next.weight);
                    before.push_back(all);
                    found.push_back(*out);
                } else {
                    ++done->lines_refused;
                }
            }
        }
        if (found.empty()) {
            return;
        }
        // The lines, evenly along that sum, and how many of the entry's each stands for.
        std::vector<std::pair<const Out*, int>> through;
        const Real first = keyed_uniform(stream, 0, 0, PURPOSE_OPENING);
        std::size_t k = 0;
        for (int n = 0; n < count; ++n) {
            const Real at = (static_cast<Real>(n) + first) / static_cast<Real>(count) * all;
            while (k + 1 < found.size() && at >= before[k]) {
                ++k;
            }
            if (through.empty() || through.back().first != &found[k]) {
                through.push_back({&found[k], 0});
            }
            ++through.back().second;
        }
        relation->went_on = count;
        for (const auto& [o, times] : through) {
            // Followed with a weight whose largest channel is 1, and carried to a flux after it.
            LineStart next = o->next;
            next.weight = (1 / largest(o->next.weight)) * o->next.weight;
            const Real carries = relation->through * static_cast<Real>(times) / static_cast<Real>(count);
            Followed f = follow(world, next, counts);
            done->segments += f.segments;
            done->events += f.events;
            for (LineEnd& end : f.ends) {
                for (auto* items : {&end.row, &end.laid}) {
                    for (auto& [unknown, weight] : *items) {
                        weight = carries * weight;
                    }
                }
                end.turned = end.turned || o->turned;
                relation->ends.push_back(std::move(end));
            }
            for (const EmissionMet& met : f.emitted) {
                relation->emitted.push_back({met.cell, met.turned || o->turned, carries * met.flux, met.turned_at_home,
                                             met.way, met.turned_by});
            }
            for (const auto& [direction, weight, turned] : f.left) {
                const Colour sky = carries * (weight * world.sky(direction));
                relation->sky_by_lines = relation->sky_by_lines + sky;
                Colour& part = turned || o->turned ? relation->sky_turned : relation->sky_straight;
                part = part + sky;
            }
        }
    }

}  // namespace bolt::gaze
