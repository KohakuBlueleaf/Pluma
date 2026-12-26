#include "bolt/backend/gaze/look.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>

#include "bolt/backend/interface/interface.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "../in_parallel.hpp"
#include "look_gather.hpp"
#include "look_lines.hpp"
#include "look_raster.hpp"
#include "../demand/waves/telling_apart.hpp"

namespace bolt::gaze {

    namespace {

        // What a number of a direction, or of a direction square, of a face decides.
        enum Purpose : std::uint64_t { PURPOSE_SHIFT_S = 1, PURPOSE_SHIFT_T, PURPOSE_TURN_U, PURPOSE_TURN_V };
        constexpr std::uint64_t FACE_STREAM = 0x666163655f6c6f6bULL;

        // The s x s directions of a square each look from a lattice of points of their own, shifted within its cell:
        // the shift of the direction (a, b) lies at the place (i, j) of s x s given here. The places are all different,
        // and any two of the four numbers a, b, i, j are together even over s x s: no side of the piece goes with a
        // side of the square. There is such a rule modulo an odd s, and for s = 4, 8, ... by the field of s elements;
        // for another even s there is none here, and nothing is given.
        std::optional<std::array<int, 2>> place_of(int a, int b, int s) {
            if (s % 2 == 1) {
                return {{(a + b) % s, (a + 2 * b) % s}};
            }
            // x^m + ..., irreducible, for s = 2^m from 4 on.
            constexpr int IRREDUCIBLE[] = {7, 11, 19, 37, 67, 131, 283};
            for (std::size_t m = 0; m < std::size(IRREDUCIBLE); ++m) {
                if (s == 4 << m) {
                    const int twice = (b << 1) ^ (((b << 1) & s) != 0 ? IRREDUCIBLE[m] : 0);
                    return {{a ^ b, a ^ twice}};
                }
            }
            return std::nullopt;
        }

        // The points a side of a look: twice an entry's where a block looks out, for what one of them meets by chance
        // is laid on all its places, where entries that look by themselves would each have met something else.
        int points_a_side(const GazeCounts& counts, int level) {
            return level > 0 ? 2 * counts.look_points : counts.look_points;
        }

        // The look of entries of one face, of several levels at once: what each sees, and the points something comes
        // through at. The directions are gone through once for all levels (section 13).
        class FaceLook {
        public:
            // `looks`: of one face.
            FaceLook(World& world, const std::vector<const Looking*>& looks, const GazeCounts& counts, bool openings)
                : world_(world), face_(looks.front()->face), counts_(counts), want_openings_(openings),
                  cell_(world.cell(face_.cell)), entries_(world.asset(face_.cell).entries),
                  frame_(cell_.geometry.faces.at(static_cast<std::size_t>(face_.face)).frame()),
                  raster_(world, face_, levels_of(looks, counts)), parts_(looks.size()),
                  asked_(looks.size(), std::vector<char>(entries_.pieces.size())) {
                for (std::size_t n = 0; n < looks.size(); ++n) {
                    take(n, *looks[n]);
                }
            }

            void look(LookCounts* done) {
                for (const int square : squares_) {
                    for (std::size_t n = 0; n < parts_.size(); ++n) {
                        ask(n, square);
                    }
                    for (int b = 0; b < counts_.look_side; ++b) {
                        for (int a = 0; a < counts_.look_side; ++a) {
                            along(square, a, b, done);
                        }
                    }
                }
                done->regions_drawn += raster_.regions_drawn();
                for (Part& part : parts_) {
                    done->looks += static_cast<long>(part.relations.size());
                    gather(part.found, &part.relations);
                }
            }

            // Of the n-th of the looks, by entry in the order they were given.
            std::vector<Relation>& relations(std::size_t n) { return parts_[n].relations; }
            // Its measure, or its group's.
            const std::vector<Real>& measures(std::size_t n) const { return parts_[n].measure; }
            std::vector<std::vector<Opening>>& openings(std::size_t n) { return parts_[n].openings; }

        private:
            // The entries of one level.
            struct Part {
                // The entries of each direction square: the piece and the place in the list.
                std::map<int, std::vector<std::pair<int, int>>> by_square;
                std::vector<int> slot;      // by piece
                std::vector<int> count;     // by slot, the points of the direction in hand
                std::vector<Real> measure;  // by slot
                std::vector<MeasureFound> found;
                std::vector<Relation> relations;
                std::vector<std::vector<Opening>> openings;
            };

            static std::vector<RasterLevel> levels_of(const std::vector<const Looking*>& looks,
                                                      const GazeCounts& counts) {
                std::vector<RasterLevel> levels;
                for (const Looking* const look : looks) {
                    levels.push_back({points_a_side(counts, look->level), look->level});
                }
                return levels;
            }

            void take(std::size_t n, const Looking& look) {
                Part& part = parts_[n];
                const std::vector<Port>& in = look.in;
                part.relations.resize(in.size());
                part.openings.resize(in.size());
                part.measure.resize(in.size());
                part.slot.resize(entries_.pieces.size());
                part.count.resize(in.size());
                for (std::size_t k = 0; k < in.size(); ++k) {
                    const EntryRef ref = entries_.in_ref.at(static_cast<std::size_t>(in[k].entry));
                    if (in[k].cell != face_.cell ||
                        entries_.pieces[static_cast<std::size_t>(ref.piece)].face != face_.face) {
                        throw std::invalid_argument("gaze: a look by face is given an entry of another face");
                    }
                    if (raster_.groups(n)[static_cast<std::size_t>(ref.piece)] != ref.piece) {
                        throw std::invalid_argument("gaze: a group looks out by its first entry");
                    }
                    part.relations[k].in = in[k];
                    part.by_square[ref.square].push_back({ref.piece, static_cast<int>(k)});
                    squares_.insert(ref.square);
                }
                const int side = counts_.look_side * points_a_side(counts_, look.level);
                part.found.reserve(in.size() * static_cast<std::size_t>(side * side));
            }

            // Marks the pieces of a level that look in this square.
            void ask(std::size_t n, int square) {
                Part& part = parts_[n];
                std::vector<char>& asked = asked_[n];
                std::fill(asked.begin(), asked.end(), 0);
                const auto entries = part.by_square.find(square);
                if (entries == part.by_square.end()) {
                    return;
                }
                for (const auto& [piece, slot] : entries->second) {
                    asked[static_cast<std::size_t>(piece)] = 1;
                    part.slot[static_cast<std::size_t>(piece)] = slot;
                }
                // The pieces of a group do as its first, and its measure is that of all.
                for (std::size_t p = 0; p < asked.size(); ++p) {
                    const int first = raster_.groups(n)[p];
                    if (first >= 0 && asked[static_cast<std::size_t>(first)] != 0) {
                        asked[p] = 1;
                        part.slot[p] = part.slot[static_cast<std::size_t>(first)];
                        part.measure[static_cast<std::size_t>(part.slot[p])] +=
                            entries_.in_measure[static_cast<std::size_t>(entries_.in_group[p].first + square)];
                    }
                }
            }

            // The out-squares of a face met that hold the light of the direction in hand.
            struct Met {
                int cell = -1, face = -1, count = 0;
                std::pair<int, Real> held[4];
                const Asset* asset = nullptr;
            };

            const Met& met_by(int cell, int face, Vec3 d) {
                for (const Met& m : met_) {
                    if (m.cell == cell && m.face == face) {
                        return m;
                    }
                }
                const UnifiedCell& theirs = world_.cell(cell);
                Met& m = met_.emplace_back();
                m.cell = cell;
                m.face = face;
                m.count =
                    squares_holding_into(theirs.geometry.faces[static_cast<std::size_t>(face)].frame(),
                                         Real(-1) * theirs.placement.to_local_direction(d), theirs.geometry.K, m.held);
                m.asset = &world_.asset(cell);
                return m;
            }

            // The direction (a, b) of the square's regular ones, from the points at its place. Direction and place are
            // each drawn within their own cell of s x s; the places as a whole are turned by numbers of the square.
            void along(int square, int a, int b, LookCounts* done) {
                const int K = cell_.geometry.K, side = counts_.look_side;
                const std::uint64_t whole = mix64(
                    mix64(mix64(FACE_STREAM ^ counts_.stream) ^ mix64(static_cast<std::uint64_t>(face_.cell) + 1)) ^
                    mix64((static_cast<std::uint64_t>(face_.face) << 32) + static_cast<std::uint64_t>(square) + 1));
                const std::uint64_t own = mix64(whole ^ mix64(static_cast<std::uint64_t>(a + side * b) + 1));
                const auto u = [own](Purpose what) { return keyed_uniform(own, 0, 0, what); };
                const Real turn = Real(1) / static_cast<Real>(K * side);
                const Vec2 toward{static_cast<Real>(square % K * side + a) * turn,
                                  static_cast<Real>(square / K * side + b) * turn};
                const Vec3 outward =
                    Real(-1) *
                    face_square_direction(frame_, toward + turn * Vec2{u(PURPOSE_TURN_U), u(PURPOSE_TURN_V)}, false);
                Vec2 shift{u(PURPOSE_SHIFT_S), u(PURPOSE_SHIFT_T)};
                if (const auto place = place_of(a, b, side)) {
                    const auto within = [&](int at, Purpose what, Real by) {
                        const int turned =
                            at + static_cast<int>(keyed_uniform(whole, 0, 0, what) * static_cast<Real>(side));
                        return (static_cast<Real>(turned % side) + by) / static_cast<Real>(side);
                    };
                    shift = {within((*place)[0], PURPOSE_SHIFT_S, shift.x),
                             within((*place)[1], PURPOSE_SHIFT_T, shift.y)};
                }
                raster_.along(outward, shift, asked_);
                const Vec3 d = cell_.placement.to_world_direction(outward);
                ++done->directions;
                met_.clear();
                for (std::size_t n = 0; n < parts_.size(); ++n) {
                    done->points += static_cast<long>(raster_.points(n).size());
                    lay(&parts_[n], raster_.points(n), d);
                }
            }

            // What the points of one level found along the direction.
            void lay(Part* on, const std::vector<LookPoint>& points, Vec3 d) {
                std::fill(on->count.begin(), on->count.end(), 0);
                for (const LookPoint& p : points) {
                    ++on->count[static_cast<std::size_t>(on->slot[static_cast<std::size_t>(p.piece)])];
                }
                const Real part = Real(1) / static_cast<Real>(counts_.look_side * counts_.look_side);
                const LookPoint* last = nullptr;  // the last point that found something, and what
                bool single = false, opened = false;
                for (const LookPoint& p : points) {
                    const int slot = on->slot[static_cast<std::size_t>(p.piece)];
                    Relation& r = on->relations[static_cast<std::size_t>(slot)];
                    const Real measure = on->measure[static_cast<std::size_t>(slot)] * part /
                                         static_cast<Real>(on->count[static_cast<std::size_t>(slot)]);
                    if (p.cell < 0) {
                        // (A direction's part of the sky is one term, whatever its points.)
                        if (r.sky.empty() || !(r.sky.back().direction.x == d.x && r.sky.back().direction.y == d.y &&
                                               r.sky.back().direction.z == d.z)) {
                            r.sky.push_back({d, 0});
                        }
                        r.sky.back().measure += measure;
                        continue;
                    }
                    if (p.piece_there < 0) {
                        r.lost += measure;
                        continue;
                    }
                    if (last != nullptr && on->slot[static_cast<std::size_t>(last->piece)] == slot &&
                        last->cell == p.cell && last->piece_there == p.piece_there && single) {
                        // (The point before, of the same entry, found the same.)
                        ++on->found.back().count;
                        if (opened) {
                            open(&on->openings[static_cast<std::size_t>(slot)], p, measure, d);
                        }
                        continue;
                    }
                    const Met& m = met_by(p.cell, p.face, d);
                    const int first = m.asset->entries.out_group[static_cast<std::size_t>(p.piece_there)].first;
                    // (A point on a node is kept whatever passes there: it goes on when the node is opened.)
                    bool opens = world_.tree() != nullptr && world_.tree()->is_node(p.cell);
                    for (int k = 0; k < m.count; ++k) {
                        const int out = first + m.held[k].first;
                        on->found.push_back({slot, {p.cell, out}, measure * m.held[k].second});
                        opens = opens || m.asset->through_share[static_cast<std::size_t>(out)] > 0;
                    }
                    last = &p;
                    single = m.count == 1;
                    opened = opens && want_openings_;
                    if (opened) {
                        open(&on->openings[static_cast<std::size_t>(slot)], p, measure, d);
                    }
                }
            }

            void open(std::vector<Opening>* to, const LookPoint& p, Real measure, Vec3 d) {
                Opening o;
                o.line.at = LineStart::At::ENTER;
                o.line.cell = p.cell;
                o.line.face = p.face;
                o.line.st = p.there;
                o.line.direction = d;
                const UnifiedCell& theirs = world_.cell(p.cell);
                o.line.point =
                    theirs.placement.to_world(theirs.geometry.faces[static_cast<std::size_t>(p.face)].point(p.there));
                o.measure = measure;
                to->push_back(o);
            }

            World& world_;
            const Face face_;
            const GazeCounts& counts_;
            const bool want_openings_;
            const UnifiedCell& cell_;
            const CellEntries& entries_;
            const Frame frame_;
            FaceRaster raster_;
            std::vector<Part> parts_;
            std::vector<std::vector<char>> asked_;  // by part and piece
            std::set<int> squares_;
            std::vector<Met> met_;
        };

        // The lines an entry of the demand asks for (at least one).
        int lines_for(Real demand, Real price) {
            constexpr Real MOST = static_cast<Real>(std::numeric_limits<int>::max() / 2);
            return static_cast<int>(std::clamp(std::ceil(demand / price), Real(1), MOST));
        }

        [[noreturn]] void refuse(Port in, const std::string& what) {
            throw std::runtime_error("gaze: the look of in-entry " + std::to_string(in.entry) + " of cell " +
                                     std::to_string(in.cell) + ": " + what);
        }

        // Of an entry with lines to draw: its place in the look, and what passes freely, for the field to carry if no
        // line finds a way.
        struct Drawing {
            std::size_t entry;
            Real free;
        };

        // (B1), what comes through and by which way; nothing where that is not by lines.
        // `nu`: the measure of the entry, or of its group.
        std::optional<Drawing> settle(World& world, std::size_t entry, Real nu, Real demand, const GazeCounts& counts,
                                      Relation* r, LookCounts* done) {
            Real all = r->lost;
            // The field's way: what it would carry, and whether it is open (nothing seen turns light, and what passes
            // a seen entry is a row of at most 1).
            Real passes = 0;
            bool open = true, rows = true;
            for (const SkySeen& s : r->sky) {
                all += s.measure;
            }
            const Asset* theirs = nullptr;
            int cell = -1;
            for (const Seen& s : r->seen) {
                if (s.out.cell != cell) {
                    cell = s.out.cell;
                    theirs = &world.asset(cell);
                }
                const std::size_t j = static_cast<std::size_t>(s.out.entry);
                all += s.measure;
                r->through += s.measure * theirs->through_share[j];
                passes += s.measure * theirs->passing_share[j];
                rows = rows && theirs->passing_share[j] <= 1 + numerics().gaze_row_excess;
                open = open && !(theirs->turns[j] && theirs->through_share[j] > 0);
            }
            done->largest_row = std::fabs(all - nu) / nu;
            if (!(done->largest_row <= numerics().gaze_row_excess)) {
                refuse(r->in, "its lines have the measure " + std::to_string(all) + " and the entry " +
                                  std::to_string(nu) + " (B1)");
            }
            done->measure = nu;
            done->lost = r->lost;
            const Real free = rows ? passes : Real(0);
            if (free > 0 && open && demand < counts.line_price) {
                r->by = Through::FIELD;
                r->through = free;
            } else if (r->through > numerics().gaze_row_excess * nu) {
                return Drawing{entry, free};
            } else {
                // Nothing comes through, or less than (B1) allows an entry to miss.
                done->unknown = r->through;
                r->through = 0;
            }
            done->through = r->through + done->unknown;
            return std::nullopt;
        }

        void draw(World& world, const std::vector<Opening>& openings, Real demand, Real free, const GazeCounts& counts,
                  Relation* r, LookCounts* done) {
            draw_lines(world, r->in, openings, lines_for(demand, counts.line_price), counts, r, done);
            r->by = Through::LINES;
            if (r->went_on == 0) {
                // No line found a way: the field carries what passes freely, the rest is unknown.
                r->by = free > 0 ? Through::FIELD : Through::NONE;
                done->unknown = std::max(Real(0), r->through - free);
                r->through = free;
            }
            done->through = r->through + done->unknown;
        }

        void check(const GazeCounts& counts) {
            if (counts.look_side < 1 || counts.look_points < 1) {
                throw std::invalid_argument("gaze: a look needs its directions and its points of 1 or more");
            }
        }

        // Whether a node stands in what the entry sees or where its lines end.
        bool sees_node(const World& world, const Relation& r) {
            const ScaleTree* const tree = world.tree();
            return tree != nullptr &&
                   (std::any_of(r.seen.begin(), r.seen.end(),
                                [&](const Seen& s) { return tree->is_node(s.out.cell); }) ||
                    std::any_of(r.ends.begin(), r.ends.end(), [&](const LineEnd& e) { return tree->is_node(e.cell); }));
        }

        // What a look has found: the entries whose lines are still to be drawn, the points these start from, and what
        // was done for the face and for each entry.
        struct Seeing {
            std::vector<Relation> relations;
            std::vector<std::vector<Opening>> openings;
            std::vector<Drawing> drawings;
            LookCounts face;
            std::vector<LookCounts> entries;
        };

    }  // namespace

    void LookCounts::add(const LookCounts& o) {
        looks += o.looks;
        directions += o.directions;
        points += o.points;
        regions_drawn += o.regions_drawn;
        went_on += o.went_on;
        points_on += o.points_on;
        lines += o.lines;
        lines_refused += o.lines_refused;
        segments += o.segments;
        events += o.events;
        largest_row = std::max(largest_row, o.largest_row);
        measure += o.measure;
        through += o.through;
        lost += o.lost;
        unknown += o.unknown;
    }

    std::vector<std::vector<Relation>> look_out(World& world, const std::vector<Looking>& looks,
                                                const GazeCounts& counts, LookCounts* done) {
        return look_out(world, looks, counts, done, nullptr, nullptr);
    }

    std::vector<std::vector<Relation>> look_out(World& world, const std::vector<Looking>& looks,
                                                const GazeCounts& counts, LookCounts* done,
                                                std::vector<std::vector<std::vector<Opening>>>* openings,
                                                std::vector<std::vector<Real>>* measures) {
        check(counts);
        const bool matched =
            std::all_of(looks.begin(), looks.end(), [](const Looking& l) { return l.demand.size() == l.in.size(); });
        if (counts.max_tries < 1 || counts.line_steps < 1 || !(counts.line_price > 0) || !matched) {
            throw std::invalid_argument("gaze: a look needs a demand an entry, tries and answers of a line of 1 or "
                                        "more, and a line price above 0");
        }
        std::vector<Seeing> seeing(looks.size());
        if (openings != nullptr) {
            openings->assign(looks.size(), {});
            measures->assign(looks.size(), {});
        }
        // Looks after each other of one direction square of a face go through its directions together: pass p has those
        // from passes[p] to passes[p + 1] - 1.
        std::vector<std::size_t> passes;
        const CellEntries* entries = nullptr;  // of the cell of the look before
        for (std::size_t n = 0, last = 0; n < looks.size(); last = n++) {
            if (n == 0 || looks[n].face.cell != looks[last].face.cell) {
                entries = &world.asset(looks[n].face.cell).entries;
            }
            const auto square = [&](std::size_t k) {
                return looks[k].in.empty()
                           ? -1
                           : entries->in_ref.at(static_cast<std::size_t>(looks[k].in.front().entry)).square;
            };
            if (n == 0 || !(looks[n].face == looks[last].face) || square(n) != square(last)) {
                passes.push_back(n);
            }
        }
        const std::size_t count = passes.size();
        passes.push_back(looks.size());
        world.in_parallel(count, [&](std::size_t p) {
            std::vector<const Looking*> together;
            for (std::size_t n = passes[p]; n < passes[p + 1]; ++n) {
                together.push_back(&looks[n]);
            }
            FaceLook look(world, together, counts, true);
            // (Laid down at the end: a pass may be begun anew, when it meets an asset that is still to be made.)
            std::vector<Seeing> made(together.size());
            look.look(&made.front().face);
            for (std::size_t part = 0; part < together.size(); ++part) {
                const std::size_t n = passes[p] + part;
                Seeing& s = made[part];
                const std::vector<Real>& measures_of = look.measures(part);
                std::vector<std::vector<Opening>>& openings_of = look.openings(part);
                s.relations = std::move(look.relations(part));
                s.entries.resize(s.relations.size());
                if (openings != nullptr) {
                    (*measures)[n] = measures_of;
                    (*openings)[n].resize(s.relations.size());
                }
                for (std::size_t k = 0; k < s.relations.size(); ++k) {
                    if (const auto lines = settle(world, k, measures_of[k], looks[n].demand[k], counts, &s.relations[k],
                                                  &s.entries[k])) {
                        s.drawings.push_back(*lines);
                        s.openings.push_back(std::move(openings_of[k]));
                    } else if (openings != nullptr && sees_node(world, s.relations[k])) {
                        (*openings)[n][k] = std::move(openings_of[k]);
                    }
                }
            }
            for (std::size_t part = 0; part < together.size(); ++part) {
                seeing[passes[p] + part] = std::move(made[part]);
            }
        });
        // An entry's lines can take longer than its whole look: each such entry is a task.
        std::vector<std::pair<std::size_t, std::size_t>> drawings;
        for (std::size_t n = 0; n < seeing.size(); ++n) {
            for (std::size_t i = 0; i < seeing[n].drawings.size(); ++i) {
                drawings.push_back({n, i});
            }
        }
        world.in_parallel(drawings.size(), [&](std::size_t t) {
            const auto [n, i] = drawings[t];
            Seeing& s = seeing[n];
            const auto [k, free] = s.drawings[i];
            Relation relation = s.relations[k];
            LookCounts done_here = s.entries[k];
            draw(world, s.openings[i], looks[n].demand[k], free, counts, &relation, &done_here);
            s.relations[k] = std::move(relation);
            s.entries[k] = done_here;
            if (openings != nullptr && sees_node(world, s.relations[k])) {
                (*openings)[n][k] = std::move(s.openings[i]);
            }
        });
        std::vector<std::vector<Relation>> found(seeing.size());
        in_parallel(seeing.size(), [&](std::size_t n) {
            Seeing& s = seeing[n];
            for (const LookCounts& entry : s.entries) {
                s.face.add(entry);
            }
            found[n] = std::move(s.relations);
            std::vector<std::vector<Opening>>().swap(s.openings);
            std::vector<LookCounts>().swap(s.entries);
        });
        for (const Seeing& s : seeing) {
            if (done != nullptr) {
                done->add(s.face);
            }
        }
        return found;
    }

    void look_on(World& world, const std::vector<KeptLook*>& looks, const std::function<bool(int cell)>& gone,
                 const GazeCounts& counts, LookCounts* done) {
        std::vector<LookCounts> counted(looks.size());
        std::vector<KeptLook> made(looks.size());
        world.in_parallel(looks.size(), [&](std::size_t n) {
            const KeptLook& old = *looks[n];
            LookCounts here;
            KeptLook look{old.level, old.measure, old.demand, {}, {}};
            std::vector<Relation> relation(1);
            Relation& r = relation.front();
            r.in = old.relation.in;
            r.sky = old.relation.sky;
            r.lost = old.relation.lost;
            std::vector<MeasureFound> found;
            for (const Seen& s : old.relation.seen) {
                if (!gone(s.out.cell)) {
                    found.push_back({0, s.out, s.measure});
                }
            }
            for (const Opening& o : old.openings) {
                if (!gone(o.line.cell)) {
                    look.openings.push_back(o);
                    continue;
                }
                ++here.points_on;
                CarrierHit hit;
                if (!world.carrier().first_region(o.line.point, o.line.direction, r.in.cell, counts.stream, &hit)) {
                    r.sky.push_back({o.line.direction, o.measure});
                    continue;
                }
                const PieceGrid& places = world.pieces_by_place(hit.cell);
                const int piece = places.at(hit.face, hit.st);
                // (What it shares with the cell that looks is met at the distance 0; with another, by rounding.)
                const int shared_with =
                    piece >= 0 && places.shared(piece) ? world.piece_across(hit.cell, piece).cell : -1;
                if (piece < 0 || (shared_with >= 0 && shared_with != r.in.cell)) {
                    r.lost += o.measure;
                    continue;
                }
                const UnifiedCell& theirs = world.cell(hit.cell);
                const Asset& asset = world.asset(hit.cell);
                std::pair<int, Real> held[4];
                const int squares = squares_holding_into(
                    theirs.geometry.faces[static_cast<std::size_t>(hit.face)].frame(),
                    Real(-1) * theirs.placement.to_local_direction(o.line.direction), theirs.geometry.K, held);
                const int first = asset.entries.out_group[static_cast<std::size_t>(piece)].first;
                bool opens = world.tree()->is_node(hit.cell);
                for (int k = 0; k < squares; ++k) {
                    const int out = first + held[k].first;
                    found.push_back({0, {hit.cell, out}, o.measure * held[k].second});
                    opens = opens || asset.through_share[static_cast<std::size_t>(out)] > 0;
                }
                if (opens) {
                    Opening on = o;
                    on.line.cell = hit.cell;
                    on.line.face = hit.face;
                    on.line.st = hit.st;
                    on.line.point = hit.point;
                    look.openings.push_back(on);
                }
            }
            gather(found, &relation);
            here.went_on = 1;
            LookCounts entry;
            if (const auto lines = settle(world, 0, look.measure, look.demand, counts, &r, &entry)) {
                draw(world, look.openings, look.demand, lines->free, counts, &r, &entry);
            }
            here.lines = entry.lines;
            here.lines_refused = entry.lines_refused;
            here.segments = entry.segments;
            here.events = entry.events;
            here.largest_row = entry.largest_row;
            if (!sees_node(world, r)) {
                look.openings.clear();
            }
            look.relation = std::move(r);
            made[n] = std::move(look);
            counted[n] = here;
        });
        for (std::size_t n = 0; n < looks.size(); ++n) {
            *looks[n] = std::move(made[n]);
            done->add(counted[n]);
        }
    }

    std::vector<Relation> look_out(World& world, Face face, const std::vector<Port>& in,
                                   const std::vector<Real>& demand, const GazeCounts& counts, LookCounts* done) {
        return std::move(look_out(world, {{face, in, demand, 0}}, counts, done).front());
    }

    std::vector<Relation> look_seen(World& world, Face face, const std::vector<Port>& in, const GazeCounts& counts,
                                    LookCounts* done, int level) {
        check(counts);
        LookCounts here;
        const Looking one{face, in, {}, level};
        FaceLook look(world, {&one}, counts, false);
        look.look(&here);
        if (done != nullptr) {
            done->add(here);
        }
        return std::move(look.relations(0));
    }

}  // namespace bolt::gaze
