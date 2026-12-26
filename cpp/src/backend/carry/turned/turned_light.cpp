#include "bolt/backend/carry/turned/turned_light.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>

#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/carry/turned/sharp_turns.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "../unfound/light_threads.hpp"

namespace bolt {

    namespace {

        using carry_detail::Thread;
        using front::Way;

        constexpr std::uint64_t PURPOSE_LINE = 3500, PURPOSE_LOBE = 3501, PURPOSE_GOES_ON = 3502;
        // The tiles of a sheet one thread takes at a time.
        constexpr std::size_t RUN = 4;
        // A tile's light is laid evenly between its corners where the area it is spread over changes by no more than
        // this from one corner to another.
        constexpr Real EVEN = Real(1.1);
        // The light of a line alone falls to nothing over so much of the width it is laid with, at the least: no tile
        // beside it shares its border.
        constexpr Real BORDER = 1;
        // Two sides of a tile that stand so little apart, by the sine, are laid as its length and its width across it.
        constexpr Real SLENDER = 0.5;
        // A line sent to a place has come there if it lands no farther from it than this share of its way from the
        // middle of the tile (a surface that turns is left by the tile's plane).
        constexpr Real BESIDE = 0.25;
        // A tile wider than this part of what its sheet spans, a side, is divided though no corner of it met the cell.
        constexpr Real SEEN = 0.25;
        // A line that goes on behind a second lobe stands for no more than this part of its sheet: with a fourth,
        // single lines are seen as strokes on a wall.
        constexpr Real GOES_ON = Real(1) / 16;
        // The width, in tiles, that the light of a line alone is laid with where no lines beside it come its way (what
        // is round it is not known, and wide it is a faint error and no spot); and how many times as wide at the most
        // it is along a surface it slants to.
        constexpr Real APART = 4, STRETCHED = 4;
        // The light of a line alone is laid between four that go its way round it, each as far from it as the corners
        // of its tile are from the middle or, where it goes another way there, half as far and so on down to this
        // share: so its light is all on the surface it came to.
        constexpr Real NEAREST = 0.125;
        // A line alone that still carries less than this share of its tile's light is laid by the way it came: it is
        // not asked how wide the tile lands. (In a bottle one line comes down in many places, most of them faint.)
        constexpr Real FAINT = Real(0.07);

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        class Walk : public carry_detail::LightThreads {
        public:
            Walk(const Carrier& carrier, const AssembledScene& scene, const TurnedCounts& counts,
                 const SharpTurns& turns, const std::vector<std::unique_ptr<EntryLocator>>& locators)
                : LightThreads(carrier, scene, counts.max_events, counts.max_steps, locators), counts_(counts),
                  turns_(turns) {}

            void lay(const UnfoundSheet& sheet, std::size_t tile);

            std::vector<TurnedBeam> beams;
            // (Their sheet is not named yet.)
            std::vector<TurnedLight::Landing> landings;
            Colour in_beams{}, in_rest{};
            // TurnedLight::moved, by sum, and the light it is over.
            Real moved = 0, moving = 0;
            // TurnedLight::reached.
            Real reached = 0;

            TurnedWork done;

        private:
            // A corner, or none: it did not come the way the others came.
            using Corner = std::optional<Thread>;

            // What a line met, as far as others are to have met the same.
            struct Kind {
                Thread::Met met = Thread::Met::NOTHING;
                // The cell, and of an event its sharp slots, whether it has a width, whether it names a patch and
                // whether it is a flat mirror.
                int cell = -1, slots = 0;
                bool broad = false, patch = false, flat = false;
                // For a sheet that takes a line of a lobe, how many there are.
                int lattice = 0;
                bool operator==(const Kind&) const = default;
            };
            Kind kind_of(const Thread& t) const {
                switch (t.met) {
                    case Thread::Met::EVENT:
                        return {t.met,
                                t.cell,
                                branches(t.answer),
                                t.broad,
                                t.answer.patch >= 0,
                                turns_.is_flat_mirror(t.cell, t.answer.visibility.key),
                                sheet_->lobe ? t.answer.handle.lattice : 0};
                    case Thread::Met::TURNED:
                        return {t.met, t.line.face};  // (the cell that turned it)
                    case Thread::Met::NOTHING:
                        break;
                }
                return {};
            }
            // A turn: at what, and the slot it took there; -1: a passage. `lobes`: of how many lines of lobes it is
            // one.
            struct Turn {
                Kind at;
                int slot = -1, lobes = 0;
            };

            // The light of a tile that has come one way.
            struct Beam {
                UnfoundSheet::Cell tile;
                std::uint64_t key = 0;
                int level = 0;
                std::vector<Turn> way;
                Way by = Way::STRAIGHT;
                // By more than one lobe: `connected_part` of all but the last, and where the light came to that one
                // from.
                Colour part{1, 1, 1};
                Vec3 from{};
                // As they left the last event of the way.
                std::array<Corner, 4> corners;
                // The tile's own line, drawn in it, which decides whether its light comes this way.
                Corner line;
                Vec2 drawn{};
                // What the draws on the way have made of its power.
                Real gain = 1.0;
                // Only what is laid at the way's next event, one of this kind, is still wanted: all else has been seen
                // to.
                std::optional<Kind> lands;
            };

            // Whether it is this sheet that brings the light of the beam's way.
            bool wanted(const Beam& b) const {
                return b.by == (sheet_->lobe ? Way::ONE_LOBE : Way::SHARP) || goes_on_by_lobes(b.by);
            }
            // What came by lobes from a source without extent goes on by the next event's lobe, however many there are.
            bool goes_on_by_lobes(Way by) const { return sheet_->lobe && bare() && front::by_lobes(by); }
            // How many lobes a way went by, and the line that the sheet takes of the next.
            static int lobes_on(const std::vector<Turn>& way) {
                return static_cast<int>(
                    std::count_if(way.begin(), way.end(), [](const Turn& turn) { return turn.lobes > 0; }));
            }
            UnfoundSheet::LobeLine lobe_line(int before) const {
                UnfoundSheet::LobeLine out = *sheet_->lobe;
                if (before > 0) {
                    const auto number = [&](std::uint64_t n) {
                        return keyed_uniform(sheet_->key, static_cast<std::uint64_t>(before), n, PURPOSE_LOBE);
                    };
                    out.share = number(0);
                    out.numbers = {number(1), number(2)};
                }
                return out;
            }

            // To its next event, and whether that answers to light with a density.
            void go(Thread& t, const Colour* enters) {
                next_event(t, enters);
                t.broad = t.met == Thread::Met::EVENT && has_width(t);
            }
            bool has_width(const Thread& t) const {
                const RayPart& rays = cell(t.cell).rays;
                const Toward normal{false, t.answer.visibility.shading_normal};
                bool out = rays.kernel && largest(rays.kernel(t.answer.handle, normal).value) > 0;
                for (int slot = 0; !out && rays.line && slot < t.answer.lines; ++slot) {
                    out = is_lobe(t, slot, normal.where);
                }
                return out;
            }
            Thread start(Vec2 at, std::uint64_t key) {
                ++done.lines;
                return leaving(*sheet_, at, key);
            }
            Corner sent_from(Thread t, const std::vector<Turn>& way);
            // The slots of an event that are lines of its lobes.
            std::vector<int> lobes_of(const Thread& t) const;
            // The sheet is of a source without extent.
            bool bare() const { return !(length(sheet_->part[0]) > 0); }
            // For a sheet by a lobe, whether the event has a response that is no line from here: from the other end it
            // may be one. It is sent on by the slot after the last (RayPart::line).
            bool has_wide(const Thread& t) const {
                return sheet_->lobe && cell(t.cell).rays.line &&
                       largest(cell(t.cell).rays.line(t.answer.handle, t.answer.lines, {0.5, 0.5}).weight) > 0;
            }
            // Of the light by a lobe that landed: the part that a line from there would find of the source, or connect
            // to it. The rest of the lobe is wide as seen from there, and in the row of its cell. (Which it is, is
            // told by where one looks from; the event's own line is asked, so that no light has two owners or none.)
            Colour connected_part(const Thread& line, const Beam& b);
            // After the event by one of its slots; of a lobe's, of which there are `lobes`, by the numbers of the
            // sheet, or by those of `line`.
            bool goes(const Thread& t, const Turn& turn, int before, Thread* next) const {
                return goes(t, turn, turn.lobes > 0 ? lobe_line(before) : UnfoundSheet::LobeLine{}, next);
            }
            bool goes(const Thread& t, const Turn& turn, const UnfoundSheet::LobeLine& line, Thread* next) const;
            // A line of the sheet sent a way; none where it goes another.
            Corner sent(Vec2 at, std::uint64_t key, const std::vector<Turn>& way);
            // The tile's own line, drawn in it, sent the beam's way.
            void draw(Beam* b) {
                const Real u = keyed_uniform(b->key, 0, 0, PURPOSE_LINE), v = keyed_uniform(b->key, 0, 1, PURPOSE_LINE);
                b->drawn = {b->tile.a0 + u * (b->tile.a1 - b->tile.a0), b->tile.b0 + v * (b->tile.b1 - b->tile.b0)};
                b->line = sent(b->drawn, b->key, b->way);
            }
            // `line`: the tile's own line where it landed; `together`: the four are the tile's corners.
            // False: it has no width there that can be told from none.
            bool lay_between(const std::array<LightAt, 4>& at, const Thread& line, const Beam& b, bool together,
                             Colour flux) {
                if (sheet_->lobe) {
                    flux = flux * connected_part(line, b);
                    if (!(largest(flux) > 0)) {
                        return true;
                    }
                }
                TurnedBeam beam;
                beam.cell = at[0].cell;
                beam.goes_on = goes_on_by_lobes(b.by);
                for (std::size_t k = 0; k < 4; ++k) {
                    beam.at[k] = at[k].point;
                    beam.along[k] = at[k].direction;
                    beam.normal[k] =
                        cell(beam.cell).placement.to_world_direction(at[k].answer.visibility.geometric_normal);
                }
                beam.flux = flux;
                spread_by_its_part(line, b, together, &beam);
                const Vec3 a = beam.at[2] - beam.at[0], c = beam.at[3] - beam.at[1];
                const Real least = numerics().unfound_same_place * length(line.at_point);
                if (!(length(cross(a, c)) > least * std::max(length(a), length(c)))) {
                    return false;
                }
                ++done.beams;
                in_beams = in_beams + flux;
                beams.push_back(beam);
                landed(line, b, flux);
                return true;
            }
            // What a tile's line is moved by where it lands: along two sides by the part of the lamp that its point
            // stands for, and evenly about by the part of the lobe that its line of it does; `all`: by the whole lobe.
            struct Moves {
                std::array<Vec3, 2> lamp{};
                Real lobe = 0, all = 0;
            };
            Moves moves_of(const Thread& line, const Beam& b);
            // Where the light of a sheet gathers, a tile is spread by what moves it, for its neighbours land so narrow
            // that each sheet would be seen by itself; and so is the light of a line alone.
            void spread_by_its_part(const Thread& line, const Beam& b, bool together, TurnedBeam* beam);
            // Lays the beam round `middle` on a parallelogram of the sides a and b, spread by `moves`: over that more
            // its light falls to nothing, `least` of the sides at the least. As a sum of beams beside each other it
            // stays even. It is spread no farther than the surface goes on, and else left as it is.
            void spread(const Thread& line, std::array<Vec3, 2> sides, const Moves& moves, Real least,
                        TurnedBeam* beam);
            // Whether the surface the line met goes on to x in its cell: what a line beside this one, of the same
            // direction and through x, meets in that cell (after an event in the cell itself: one from there to x).
            bool goes_on_to(const Thread& line, Vec3 x);
            // How far from the line of a tile that one lands which took another line of the lobe.
            Real another_line(const Thread& line, const Beam& b);
            // The light of the line alone, over the width its tile has where it lands; false: that is not known.
            bool lay_round(const Thread& t, const Beam& b);
            // The light of the line alone, over the width its tile would have at the end of as long a straight way:
            // more than that is not known. Along the surface it is wider by the slant it comes at, up to STRETCHED
            // times.
            void landed(const Thread& t, const Beam& b, Colour flux) {
                if (counts_.landings) {
                    const Vec3 way = t.first_at - t.start;
                    const Real over = across(b.tile) * (sheet_->far ? Real(1) : dot(way, way));
                    landings.push_back(
                        {-1, met(t), flux,
                         bare() && over > 0 ? t.glint * largest(sheet_->power(b.tile)) / over : Real(0)});
                }
            }
            // The solid angle of a tile or, where the lines are parallel, its area across them.
            Real across(const UnfoundSheet::Cell& r) const {
                const auto at = [&](Real a, Real s) {
                    const UnfoundSheet::Corner c = sheet_->corner(a, s);
                    return sheet_->far ? c.point : c.direction;
                };
                return Real(0.5) * length(cross(at(r.a1, r.b1) - at(r.a0, r.b0), at(r.a0, r.b1) - at(r.a1, r.b0)));
            }
            void lay_by_way(const Thread& t, const Beam& b) {
                ++done.singles;
                const Real half = Real(0.5) * APART * std::sqrt(across(b.tile)) *
                                  (sheet_->far ? Real(1) : length(t.at_point - t.place.from));
                const Colour sent = power(b) * (sheet_->lobe ? connected_part(t, b) : Colour{1, 1, 1}),
                             flux = sent * t.weight;
                if (!(largest(flux) > 0)) {
                    return;
                }
                in_rest = in_rest + flux;
                landed(t, b, flux);
                if (!(half > numerics().unfound_same_place * length(t.at_point))) {
                    lay_line(carrier_, scene_.numbering, met(t), sent, &out);
                    return;
                }
                const Vec3 n = cell(t.cell).placement.to_world_direction(t.answer.visibility.geometric_normal),
                           helper = std::abs(n.x) < Real(0.5) ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
                const Real facing = dot(t.direction, n), slant = std::max(std::abs(facing), 1 / STRETCHED);
                const Vec3 along = t.direction - facing * n;
                const Vec3 u = normalize(dot(along, along) > 0 ? along : cross(n, helper)), v = cross(n, u);
                const Vec3 a = (half / slant) * u, c = half * v;
                TurnedBeam beam;
                beam.cell = t.cell;
                beam.goes_on = goes_on_by_lobes(b.by);
                beam.flux = flux;
                beam.alone = true;
                beam.along = {t.direction, t.direction, t.direction, t.direction};
                beam.normal = {n, n, n, n};
                beam.at = {t.at_point - a - c, t.at_point + a - c, t.at_point + a + c, t.at_point - a + c};
                const bool faint = b.gain * largest(t.weight) < FAINT;
                spread(t, {Real(2) * a, Real(2) * c}, faint ? Moves{} : moves_of(t, b), BORDER, &beam);
                beams.push_back(beam);
            }
            Colour power(const Beam& b) const { return b.gain * sheet_->power(b.tile); }

            // Whether a tile is divided further: while it carries more than an undivided line of the last level.
            bool divides(const Beam& b) const {
                Real carried = 0;
                for (const Corner& c : b.corners) {
                    carried = std::max(carried, c ? largest(c->weight) : Real(0));
                }
                return b.level < sheet_->levels && std::ldexp(b.gain * carried, 2 * (sheet_->levels - b.level)) > 1;
            }

            // Whether a tile is wider than the part SEEN of what the sheet spans: the cell that turns light may stand
            // between its corners unmet.
            bool is_wide(const UnfoundSheet::Cell& tile) const {
                const UnfoundSheet::Cell &from = sheet_->cells.front(), &to = sheet_->cells.back();
                return tile.a1 - tile.a0 > SEEN * (to.a1 - from.a0) || tile.b1 - tile.b0 > SEEN * (to.b1 - from.b0);
            }

            // Whether the sheet may bring the light of a tile's own line, from the event it has met. A tile that is not
            // divided brings no other, so where this is false its corners need not be sent.
            bool may_land(const Thread& t, const Beam& b);
            void follow(Beam b);
            void divide(const Beam& b);
            // The line alone, from the event it has met: what no corner went with.
            void alone(Thread t, const Beam& b);
            // The slots of an event that go on, the sharp ones or the one of a lobe that the sheet takes: each(the turn
            // but for its kind, the line after it, the way it has come then from `by`).
            template <typename Each> void slots(const Thread& t, const Beam& b, const Each& each) const;
            // A tile is made small for the outline of its first landings; behind the second lobe there is none left. So
            // of tiles that are less than the part GOES_ON of what the sheet spans so many go on that each stands for
            // that much. `on` has just taken that lobe.
            bool goes_on_for_others(const Beam& before, Beam* on) const {
                if (before.by != Way::ONE_LOBE || on->by != Way::LOBES) {
                    return true;
                }
                const UnfoundSheet::Cell &from = sheet_->cells.front(), &to = sheet_->cells.back(), &tile = before.tile;
                const Real part = (tile.a1 - tile.a0) * (tile.b1 - tile.b0) / ((to.a1 - from.a0) * (to.b1 - from.b0)),
                           chance = std::min(part / GOES_ON, Real(1));
                on->gain /= chance;
                return chance >= 1 || keyed_uniform(before.key, 0, 0, PURPOSE_GOES_ON) < chance;
            }
            // One draw for all tiles of a sheet: a faint branch has fewer sheets, and each is whole.
            bool goes_on(Real weight, Beam* b) const;

            // Whether light that met this first may be the sheet's.
            bool ours(const Thread& t) const {
                return t.met != Thread::Met::NOTHING && t.begun == sheet_->turned_by &&
                       (sheet_->lobe ? t.met == Thread::Met::EVENT && (!lobes_of(t).empty() || has_wide(t))
                                     : t.met == Thread::Met::TURNED || branches(t.answer) > 0);
            }
            // Whether the light between the corners is spread about evenly over one surface.
            bool even(const std::array<LightAt, 4>& at) const;

            const TurnedCounts& counts_;
            const SharpTurns& turns_;
            const UnfoundSheet* sheet_ = nullptr;
        };

        Walk::Corner Walk::sent(Vec2 at, std::uint64_t key, const std::vector<Turn>& way) {
            return sent_from(start(at, key), way);
        }

        Walk::Corner Walk::sent_from(Thread t, const std::vector<Turn>& way) {
            int before = 0;
            for (const Turn& turn : way) {
                go(t, nullptr);
                if (!(kind_of(t) == turn.at) || t.begun != sheet_->turned_by) {
                    return std::nullopt;
                }
                if (turn.slot >= 0) {
                    Thread next;
                    goes(t, turn, before, &next);
                    t = next;
                    before += turn.lobes > 0 ? 1 : 0;
                }
            }
            return t;
        }

        bool Walk::even(const std::array<LightAt, 4>& at) const {
            if (!one_surface(carrier_, at)) {
                return false;
            }
            const Vec3 n = cell(at[0].cell).placement.to_world_direction(at[0].answer.visibility.geometric_normal);
            Real least = 0, most = 0;
            for (std::size_t k = 0; k < 4; ++k) {
                const Vec3 x = at[k].point;
                const Real area = dot(n, cross(at[(k + 1) % 4].point - x, at[(k + 3) % 4].point - x));
                least = k == 0 ? area : std::min(least, area);
                most = k == 0 ? area : std::max(most, area);
            }
            return least > 0 ? most <= EVEN * least : most < 0 && -least <= EVEN * -most;
        }

        template <typename Each> void Walk::slots(const Thread& t, const Beam& b, const Each& each) const {
            const Way by = b.by;
            const int before = lobes_on(b.way);
            if (sheet_->lobe) {
                const bool goes_on = by == Way::STRAIGHT || goes_on_by_lobes(by);
                const std::vector<int> lobes = goes_on ? lobes_of(t) : std::vector<int>{};
                if (!lobes.empty()) {
                    const auto all = static_cast<int>(lobes.size());
                    const int k = std::min(all - 1, static_cast<int>(lobe_line(before).share * static_cast<Real>(all)));
                    const Turn turn{{}, lobes[static_cast<std::size_t>(k)], all};
                    Thread next;
                    goes(t, turn, before, &next);
                    each(turn, next, front::after(by, front::Turn::LOBE));
                }
                if (goes_on && has_wide(t)) {
                    const Turn turn{{}, t.answer.lines, 1};
                    Thread next;
                    goes(t, turn, before, &next);
                    each(turn, next, front::after(by, front::Turn::LOBE));
                }
                return;
            }
            const int count = cell(t.cell).rays.line ? branches(t.answer) : 0;
            for (int slot = 0; slot < count; ++slot) {
                const LineDraw way = cell(t.cell).rays.line(t.answer.handle, slot, {0.5, 0.5});
                const front::Turn turn = turns_.at(cell(t.cell), t.cell, t.answer, slot, way.direction);
                if (turn != front::Turn::LOBE) {
                    Thread next;
                    const bool turned = goes(t, Turn{{}, slot, 0}, before, &next);
                    each(Turn{{}, slot, 0}, next, turned ? front::after(by, turn) : by);
                }
            }
        }

        std::vector<int> Walk::lobes_of(const Thread& t) const {
            std::vector<int> out;
            const Vec3 normal = t.answer.visibility.shading_normal;
            for (int slot = 0; cell(t.cell).rays.line && slot < t.answer.lines; ++slot) {
                if (slot >= branches(t.answer) || is_lobe(t, slot, normal)) {
                    out.push_back(slot);
                }
            }
            return out;
        }

        bool Walk::goes(const Thread& t, const Turn& turn, const UnfoundSheet::LobeLine& line, Thread* next) const {
            if (turn.lobes == 0) {
                return after(t, turn.slot, t.key, false, 1.0, next);
            }
            // The same line of the lobe for every line of the sheet, so that its tiles lie beside each other.
            Thread from = t;
            from.answer.handle.shift = line.numbers;
            const bool turned =
                after(from, turn.slot, sheet_->key, true, static_cast<Real>(turn.lobes), next, &line.numbers);
            // (What a line back finds is what the lobe beside the source makes of its light.)
            next->glint = t.glint > 0 ? t.glint : next->glint;
            return turned;
        }

        bool Walk::goes_on(Real weight, Beam* b) const {
            std::uint64_t key = sheet_->key;
            for (const Turn& turn : b->way) {
                key = mix64(key ^ static_cast<std::uint64_t>(turn.slot + 2));
            }
            const Real chance = branch_survival(weight, b->gain, counts_.branch_target, numerics().walk_cut_weight);
            if (!(weight > 0) || (chance < 1 && keyed_uniform(key, 0, 0, BRANCH_DRAW) >= chance)) {
                return false;
            }
            b->gain /= chance;
            return true;
        }

        Walk::Moves Walk::moves_of(const Thread& line, const Beam& b) {
            Moves out;
            for (std::size_t k = 0; k < 2; ++k) {
                if (!(length(sheet_->part[k]) > 0)) {
                    continue;
                }
                Thread t = leaving(*sheet_, b.drawn, b.key);
                ++done.lines;
                t.point = t.start = t.point + sheet_->part[k];
                t.place.from = t.point;
                t.direction = normalize(line.first_at - t.point);
                Corner c = sent_from(t, b.way);
                if (c) {
                    go(*c, nullptr);
                    if (kind_of(line) == kind_of(*c)) {
                        out.lamp[k] = c->at_point - line.at_point;
                    }
                }
            }
            out.all = another_line(line, b);
            out.lobe = sheet_->lobe ? sheet_->lobe->part * out.all : Real(0);
            return out;
        }

        bool Walk::goes_on_to(const Thread& line, Vec3 x) {
            const Real far = length(x - line.at_point);
            Thread t = line;
            ++done.lines;
            t.steps = t.events = 0;
            t.weight = {1, 1, 1};
            if (line.at == Thread::At::ENTER) {
                const Vec3 from = line.place.from + (x - line.at_point);
                Real enters = 0;
                if (!carrier_.enter_candidate(line.cell, from, line.direction, std::numeric_limits<Real>::infinity(),
                                              &enters, &t.face) ||
                    !(enters > 0)) {
                    return false;
                }
                t.point = from + enters * line.direction;
                t.st = cell(line.cell).geometry.faces[static_cast<std::size_t>(t.face)].coords(
                    cell(line.cell).placement.to_local(t.point));
            } else {
                t.direction = normalize(x - t.point);
            }
            go(t, nullptr);
            return kind_of(t) == kind_of(line) && length(t.at_point - x) <= BESIDE * far;
        }

        void Walk::spread(const Thread& line, std::array<Vec3, 2> sides, const Moves& moves, Real least,
                          TurnedBeam* beam) {
            const auto& p = beam->at;
            const Vec3 n = normalize(beam->normal[0]), middle = Real(0.25) * (p[0] + p[1] + p[2] + p[3]);
            const auto on = [&](Vec3 v) { return v - dot(v, n) * n; };
            sides = {on(sides[0]), on(sides[1])};
            const Real area = std::abs(dot(n, cross(sides[0], sides[1])));
            if (!(area > 0)) {
                return;
            }
            if (area < SLENDER * length(sides[0]) * length(sides[1])) {
                const std::size_t longer = length(sides[0]) >= length(sides[1]) ? 0 : 1;
                const Real far = length(sides[longer]);
                sides[1 - longer] = (area / far) * cross(n, (1 / far) * sides[longer]);
            }
            // By how much of a side each movement goes along it; the lobe's goes about evenly.
            const auto part = [&](Vec3 other) {
                Real sum = moves.lobe * length(other) / area;
                for (const Vec3& m : moves.lamp) {
                    sum += std::abs(dot(n, cross(on(m), other))) / area;
                }
                return std::max(least, sum);
            };
            const Vec2 whole{part(sides[1]), part(sides[0])};
            for (Real share = 1; share >= NEAREST; share /= 2) {
                const Vec2 fall = share * whole;
                const Vec3 u = (Real(0.5) * (1 + fall.x)) * sides[0], v = (Real(0.5) * (1 + fall.y)) * sides[1];
                const std::array<Vec3, 4> at{middle - u - v, middle + u - v, middle + u + v, middle - u + v};
                if (std::all_of(at.begin(), at.end(), [&](Vec3 x) { return goes_on_to(line, x); })) {
                    beam->at = at;
                    beam->fall = fall;
                    const Vec3 along = normalize(beam->along[0] + beam->along[1] + beam->along[2] + beam->along[3]);
                    beam->along = {along, along, along, along};
                    return;
                }
            }
        }

        void Walk::spread_by_its_part(const Thread& line, const Beam& b, bool together, TurnedBeam* beam) {
            const auto& p = beam->at;
            // The middle lines of the beam.
            const Vec3 a = Real(0.5) * ((p[1] - p[0]) + (p[2] - p[3])), c = Real(0.5) * ((p[3] - p[0]) + (p[2] - p[1])),
                       here = cross(a, c);
            const Moves moves = moves_of(line, b);
            // (Of a tile whose corners came together, and of no line alone: that says how wide the tiles land.)
            const Real wide = std::sqrt(length(here));
            if (wide > 0 && together) {
                const Real light = largest(beam->flux);
                moved += light * std::max({length(moves.lamp[0]), length(moves.lamp[1]), moves.all}) / wide;
                moving += light;
            }
            // It gathers where it is narrower, across its way, than it was at its first event.
            const Vec3 way = line.first_at - line.start;
            const bool gathers =
                std::abs(dot(here, line.direction)) < across(b.tile) * (sheet_->far ? Real(1) : dot(way, way));
            if (!together || gathers) {
                spread(line, {a, c}, moves, together ? Real(0) : BORDER, beam);
            }
        }

        Colour Walk::connected_part(const Thread& line, const Beam& b) {
            Thread back;
            back.at = Thread::At::LEAVE;
            back.cell = line.cell;
            back.handle = line.answer.handle;
            back.point = cell(line.cell).placement.to_world(
                cell(line.cell).rays.line(line.answer.handle, line.answer.lines, {0.5, 0.5}).origin);
            back.direction = normalize(line.place.from - back.point);
            back.key = line.key;
            ++done.lines;
            next_event(back, nullptr);
            const Turn& last = b.way.back();
            const bool same = back.met == Thread::Met::EVENT && back.cell == last.at.cell;
            if (!same) {
                // (By rounding, beside an edge: as it is from the source's side.)
                return last.slot < last.at.slots + last.at.lattice ? b.part : Colour{};
            }
            const UnifiedCell& c = cell(back.cell);
            const UnfoundSheet::Corner from = sheet_->corner(b.drawn.x, b.drawn.y);
            const Toward to = b.by == Way::LOBES ? Toward{true, c.placement.to_local(b.from)}
                              : sheet_->far ? Toward{false, c.placement.to_local_direction(Real(-1) * from.direction)}
                                            : Toward{true, c.placement.to_local(from.point)};
            Colour lines{}, wide = c.rays.kernel ? c.rays.kernel(back.answer.handle, to).value : Colour{};
            for (int slot = 0; c.rays.line_kernel && slot < back.answer.lines; ++slot) {
                if (const auto of = c.rays.line_kernel(back.answer.handle, slot, to)) {
                    lines = lines + of->value;
                }
            }
            const auto part = [](Real l, Real w) { return l > 0 ? l / (l + w) : Real(0); };
            return Colour{part(lines.x, wide.x), part(lines.y, wide.y), part(lines.z, wide.z)} * b.part;
        }

        Real Walk::another_line(const Thread& line, const Beam& b) {
            if (!sheet_->lobe || b.way.empty()) {
                return 0;
            }
            // (Of its last lobe.)
            Turn turn = b.way.back();
            Corner c = sent(b.drawn, b.key, {b.way.begin(), std::prev(b.way.end())});
            if (!c) {
                return 0;
            }
            go(*c, nullptr);
            std::vector<int> lobes = kind_of(*c) == turn.at ? lobes_of(*c) : std::vector<int>{};
            if (turn.slot >= c->answer.lines && kind_of(*c) == turn.at) {
                lobes = {turn.slot};
            }
            if (lobes.empty()) {
                return 0;
            }
            // Half of all on from the sheet's own.
            UnfoundSheet::LobeLine other = lobe_line(lobes_on(b.way) - 1);
            const Real share = other.share + Real(0.5), of = share < 1 ? share : share - 1;
            const std::size_t k = static_cast<std::size_t>(of * static_cast<Real>(lobes.size()));
            // (A lobe that is one line for each pair of numbers: other numbers.)
            if ((bare() || turn.slot >= c->answer.lines) && lobes.size() == 1) {
                other.numbers = {other.numbers.x < Real(0.5) ? other.numbers.x + Real(0.5)
                                                             : other.numbers.x - Real(0.5),
                                 other.numbers.y};
            }
            Thread next;
            turn.slot = lobes[std::min(k, lobes.size() - 1)];
            goes(*c, turn, other, &next);
            const Vec3 from = next.point, toward = next.direction;
            go(next, nullptr);
            if (kind_of(next) == kind_of(line)) {
                return length(next.at_point - line.at_point);
            }
            // It landed elsewhere. The light of a source without extent has no other width than the lobe's: as far as
            // the two part on the way that this line has gone.
            return bare() ? length(toward - line.direction) * length(line.at_point - from) : Real(0);
        }

        bool Walk::lay_round(const Thread& t, const Beam& b) {
            const Real a = (b.tile.a1 - b.tile.a0) / 2, s = (b.tile.b1 - b.tile.b0) / 2;
            const std::array<Vec2, 4> corners{Vec2{-a, -s}, Vec2{a, -s}, Vec2{a, s}, Vec2{-a, s}};
            // By corner the shares of the way that were sent, from the whole one on, and what came of each that went
            // the line's way.
            std::array<std::vector<std::optional<LightAt>>, 4> sent_so;
            const auto at_share = [&](std::size_t k, std::size_t n) -> const std::optional<LightAt>& {
                while (sent_so[k].size() <= n) {
                    sent_so[k].emplace_back(std::nullopt);
                    Corner c = sent(b.drawn + std::ldexp(Real(1), 1 - static_cast<int>(sent_so[k].size())) * corners[k],
                                    b.key, b.way);
                    if (c) {
                        go(*c, nullptr);
                        if (kind_of(t) == kind_of(*c)) {
                            sent_so[k].back() = met(*c);
                        }
                    }
                }
                return sent_so[k][n];
            };
            std::size_t first = 0;
            for (Real farthest = 1; farthest >= NEAREST; farthest /= 2, ++first) {
                std::array<LightAt, 4> at;
                for (std::size_t k = 0; k < 4; ++k) {
                    std::size_t n = first;
                    Real far = farthest;
                    while (far >= NEAREST && !at_share(k, n)) {
                        far /= 2;
                        ++n;
                    }
                    if (far < NEAREST) {
                        return false;
                    }
                    at[k] = *at_share(k, n);
                }
                if (one_surface(carrier_, at)) {
                    return lay_between(at, t, b, false, power(b) * t.weight);
                }
            }
            return false;
        }

        void Walk::alone(Thread t, const Beam& b) {
            if (t.met == Thread::Met::NOTHING || (b.by == Way::STRAIGHT && !ours(t))) {
                return;
            }
            Beam next = b;
            if (t.met == Thread::Met::TURNED) {
                next.by = front::after(next.by, front::Turn::SHARP);
                next.way.push_back({kind_of(t), -1});
                const Colour enters = power(next);
                go(t, wanted(next) ? &enters : nullptr);
                alone(t, next);
                return;
            }
            if (wanted(b) && t.broad && (b.gain * largest(t.weight) < FAINT || !lay_round(t, b))) {
                lay_by_way(t, b);
            }
            if (b.lands) {
                return;
            }
            slots(t, b, [&](Turn turn, const Thread& after, Way by) {
                Beam on = b;
                turn.at = kind_of(t);
                on.way.push_back(turn);
                on.by = by;
                if (by == Way::LOBES) {
                    if (!goes_on_for_others(b, &on)) {
                        return;
                    }
                    on.part = connected_part(t, b);
                    on.from = t.place.from;
                }
                if (goes_on(largest(after.weight), &on)) {
                    Thread line = after;
                    const Colour enters = power(on);
                    go(line, wanted(on) ? &enters : nullptr);
                    alone(line, on);
                }
            });
        }

        bool Walk::may_land(const Thread& t, const Beam& b) {
            if (t.met == Thread::Met::NOTHING || (b.by == Way::STRAIGHT && !ours(t))) {
                return false;
            }
            bool out = false;
            const auto goes_by = [&](Thread next, Way by) {
                Beam on = b;
                on.by = by;
                out = out || wanted(on);
                if (!out) {
                    go(next, nullptr);
                    out = may_land(next, on);
                }
            };
            if (t.met == Thread::Met::TURNED) {
                goes_by(t, front::after(b.by, front::Turn::SHARP));
            } else {
                slots(t, b, [&](const Turn&, const Thread& next, Way by) { goes_by(next, by); });
            }
            return out;
        }

        void Walk::follow(Beam b) {
            const std::array<Corner, 4> before = b.corners;
            const std::size_t entered = out.entered.size();
            bool all = true, any = false;
            for (Corner& c : b.corners) {
                if (c) {
                    go(*c, nullptr);
                    if (b.lands && !(kind_of(*c) == *b.lands)) {
                        c.reset();
                    }
                }
                all = all && c && b.corners[0] && kind_of(*b.corners[0]) == kind_of(*c);
                any = any || (c && (b.by != Way::STRAIGHT ? c->met != Thread::Met::NOTHING : ours(*c)));
            }
            if (b.line) {
                // (What it crosses on the way to where a tile only lands was booked with the rest.)
                const Colour enters = power(b);
                go(*b.line, wanted(b) && !b.lands ? &enters : nullptr);
                if (b.lands && !(kind_of(*b.line) == *b.lands)) {
                    b.line.reset();
                }
            }
            if (b.way.empty() && b.level == 0 && b.line && ours(*b.line)) {
                reached += largest(power(b));
            }
            const auto line_alone = [&] {
                if (b.line) {
                    if (b.line->met == Thread::Met::EVENT && before[0] && before[1] && before[2] && before[3]) {
                        widen(&*b.line, {*before[0], *before[1], *before[2], *before[3]});
                    }
                    alone(*b.line, b);
                }
            };
            const bool unseen = b.by == Way::STRAIGHT && !any && is_wide(b.tile);
            if (!all || unseen) {
                if ((any || unseen) && divides(b)) {
                    // The quarters' lines take the place of this one from its last event on.
                    out.entered.resize(entered);
                    b.corners = before;
                    divide(b);
                } else {
                    done.last += any || unseen ? 1 : 0;
                    line_alone();
                }
                return;
            }
            const Thread& first = *b.corners[0];
            const Kind kind = kind_of(first);
            if (b.line && !(kind_of(*b.line) == kind)) {
                line_alone();
                b.line.reset();
            }
            if (first.met == Thread::Met::NOTHING || (b.by == Way::STRAIGHT && !ours(first))) {
                return;
            }
            if (first.met == Thread::Met::TURNED) {
                b.way.push_back({kind, -1});
                b.by = front::after(b.by, front::Turn::SHARP);
                follow(std::move(b));
                return;
            }
            if (wanted(b) && first.broad) {
                const std::array<LightAt, 4> at = met({*b.corners[0], *b.corners[1], *b.corners[2], *b.corners[3]});
                const bool last = !divides(b), evenly = even(at);
                done.last += last && !evenly ? 1 : 0;
                if (evenly || (last && one_surface(carrier_, at))) {
                    if (b.line) {
                        Colour weight{};
                        for (const LightAt& c : at) {
                            weight = weight + Real(0.25) * c.weight;
                        }
                        if (!lay_between(at, *b.line, b, true, power(b) * weight)) {
                            lay_by_way(*b.line, b);
                        }
                    }
                } else if (!last) {
                    Beam whole = b;
                    whole.corners = before;
                    whole.lands = kind;
                    divide(whole);
                } else if (b.line) {
                    Beam lands = b;
                    lands.lands = kind;
                    alone(*b.line, lands);
                }
            }
            if (b.lands) {
                return;
            }
            slots(first, b, [&](Turn turn, const Thread& to, Way by) {
                Beam on = b;
                on.by = by;
                if (by == Way::LOBES) {
                    if (!b.line || !goes_on_for_others(b, &on)) {
                        return;
                    }
                    on.part = connected_part(*b.line, b);
                    on.from = b.line->place.from;
                }
                turn.at = kind;
                on.way.push_back(turn);
                if (!goes_on(largest(to.weight), &on)) {
                    return;
                }
                if (by == Way::LOBES && b.by == Way::ONE_LOBE && b.level > 0) {
                    Thread line;
                    goes(*b.line, turn, lobes_on(b.way), &line);
                    const Colour enters = power(on);
                    go(line, &enters);
                    alone(line, on);
                    return;
                }
                for (std::size_t k = 0; k < 4; ++k) {
                    goes(*b.corners[k], turn, lobes_on(b.way), &*on.corners[k]);
                }
                if (b.line) {
                    goes(*b.line, turn, lobes_on(b.way), &*on.line);
                }
                follow(std::move(on));
            });
        }

        void Walk::divide(const Beam& b) {
            ++done.divided;
            const Real am = (b.tile.a0 + b.tile.a1) / 2, bm = (b.tile.b0 + b.tile.b1) / 2;
            const std::array<Real, 3> a{b.tile.a0, am, b.tile.a1}, s{b.tile.b0, bm, b.tile.b1};
            // The nine points of the quarters, row by row; the tile has four of them.
            std::array<Corner, 9> grid;
            grid[0] = b.corners[0];
            grid[2] = b.corners[1];
            grid[8] = b.corners[2];
            grid[6] = b.corners[3];
            for (const std::size_t k : {1, 3, 4, 5, 7}) {
                grid[k] = sent({a[k % 3], s[k / 3]}, sheet_->key, b.way);
            }
            for (std::size_t q = 0; q < 4; ++q) {
                const std::size_t i = q % 2, j = q / 2, at = 3 * j + i;
                Beam quarter = b;
                quarter.tile = {a[i], a[i + 1], s[j], s[j + 1]};
                quarter.key = mix64(b.key ^ (q + 1));
                ++quarter.level;
                quarter.corners = {grid[at], grid[at + 1], grid[at + 4], grid[at + 3]};
                draw(&quarter);
                follow(std::move(quarter));
            }
        }

        void Walk::lay(const UnfoundSheet& sheet, std::size_t tile) {
            sheet_ = &sheet;
            ++done.tiles;
            Beam b;
            b.tile = sheet.cells[tile];
            b.key = mix64(sheet.key ^ mix64(static_cast<std::uint64_t>(tile) + 1));
            const auto& r = b.tile;
            draw(&b);
            if (sheet.levels == 0) {
                Thread line = *b.line;
                go(line, nullptr);
                if (!may_land(line, b)) {
                    reached += ours(line) ? largest(power(b)) : Real(0);
                    return;
                }
            }
            b.corners = {start({r.a0, r.b0}, sheet.key), start({r.a1, r.b0}, sheet.key), start({r.a1, r.b1}, sheet.key),
                         start({r.a0, r.b1}, sheet.key)};
            follow(std::move(b));
        }

    }  // namespace

    struct TurningScene::Parts {
        const Carrier& carrier;
        const AssembledScene& scene;
        std::vector<std::unique_ptr<EntryLocator>> locators;
        SharpTurns turns;
    };

    TurningScene::TurningScene(const Carrier& carrier, const AssembledScene& scene, bool mirror_images)
        : parts_(new Parts{carrier, scene, carry_detail::entry_locators(carrier, scene),
                           SharpTurns(carrier, mirror_images)}) {
    }

    TurningScene::~TurningScene() = default;

    TurnedLight turned_light(const Carrier& carrier, const AssembledScene& scene,
                             const std::vector<UnfoundSheet>& sheets, const TurnedCounts& counts, TurnedWork* work) {
        return turned_light(TurningScene(carrier, scene, counts.mirror_images), sheets, counts, work);
    }

    TurnedLight turned_light(const TurningScene& scene, const std::vector<UnfoundSheet>& sheets,
                             const TurnedCounts& counts, TurnedWork* work) {
        if (counts.max_events < 1 || counts.max_steps < 1 || !(counts.branch_target >= 0)) {
            throw std::invalid_argument(
                "turned light: the events and the steps are counts of 1 or more, the target 0 or more");
        }
        TurnedLight out;
        if (sheets.empty()) {
            return out;
        }
        const TurningScene::Parts& whole = scene.parts();
        // Joined in the order of the tiles, whatever the threads.
        std::vector<std::pair<std::size_t, std::size_t>> runs;
        for (std::size_t s = 0; s < sheets.size(); ++s) {
            for (std::size_t k = 0; k < sheets[s].cells.size(); k += RUN) {
                runs.push_back({s, k});
            }
        }
        std::vector<TurnedLight> parts(runs.size());
#pragma omp parallel
        {
            Walk walk(whole.carrier, whole.scene, counts, whole.turns, whole.locators);
#pragma omp for schedule(dynamic, 1)
            for (std::size_t p = 0; p < runs.size(); ++p) {
                const UnfoundSheet& sheet = sheets[runs[p].first];
                for (std::size_t k = runs[p].second; k < std::min(sheet.cells.size(), runs[p].second + RUN); ++k) {
                    walk.lay(sheet, k);
                }
                walk.done.answers += walk.out.answers;
                parts[p] = {std::move(walk.beams), std::move(walk.out),       walk.in_beams,
                            walk.in_rest,          {walk.moved, walk.moving}, {},
                            {walk.reached},        std::move(walk.landings),  {}};
                walk.landings = {};
                walk.beams = {};
                walk.out = UnfoundDeposits{};
                walk.in_beams = walk.in_rest = {};
                walk.moved = walk.moving = walk.reached = 0;
            }
#pragma omp critical(turned_work)
            {
                if (work != nullptr) {
                    work->tiles += walk.done.tiles;
                    work->divided += walk.done.divided;
                    work->last += walk.done.last;
                    work->lines += walk.done.lines;
                    work->answers += walk.done.answers + walk.work.answers;
                    work->beams += walk.done.beams;
                    work->singles += walk.done.singles;
                }
            }
        }
        std::vector<std::array<Real, 2>> moved(sheets.size());
        out.landed.resize(sheets.size());
        out.reached.resize(sheets.size());
        for (std::size_t p = 0; p < parts.size(); ++p) {
            TurnedLight& part = parts[p];
            moved[runs[p].first][0] += part.moved[0];
            moved[runs[p].first][1] += part.moved[1];
            out.reached[runs[p].first] += part.reached[0];
            out.landed[runs[p].first] = out.landed[runs[p].first] + part.in_beams + part.in_rest;
            out.beams.insert(out.beams.end(), part.beams.begin(), part.beams.end());
            for (TurnedLight::Landing& landing : part.landings) {
                landing.sheet = static_cast<int>(runs[p].first);
                out.landings.push_back(std::move(landing));
            }
            for (const auto& [entry, flux] : part.rest.entered) {
                if (counts.landings) {
                    out.crossings.push_back({static_cast<int>(runs[p].first), entry, flux});
                }
            }
            out.rest.append(std::move(part.rest));
            out.in_beams = out.in_beams + part.in_beams;
            out.in_rest = out.in_rest + part.in_rest;
        }
        for (const auto& [sum, over] : moved) {
            out.moved.push_back(over > 0 ? sum / over : Real(0));
        }
        return out;
    }

}  // namespace bolt
