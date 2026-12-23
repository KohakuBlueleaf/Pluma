#include "bolt/backend/gaze/look.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>

#include "bolt/backend/interface/interface.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "in_parallel.hpp"
#include "look_gather.hpp"
#include "look_lines.hpp"
#include "look_raster.hpp"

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

        // The look of the entries of one face: what each sees, and the points something comes through at.
        class FaceLook {
        public:
            FaceLook(World& world, Face face, const std::vector<Port>& in, const GazeCounts& counts, bool openings)
                : world_(world), face_(face), in_(in), counts_(counts), want_openings_(openings),
                  cell_(world.cell(face.cell)), entries_(world.asset(face.cell).entries),
                  geometry_(cell_.geometry.faces.at(static_cast<std::size_t>(face.face))), frame_(geometry_.frame()),
                  raster_(world, face, counts.look_points), relations_(in.size()), openings_(in.size()) {
                const std::size_t pieces = entries_.pieces.size();
                asked_.resize(pieces);
                slot_.resize(pieces);
                count_.resize(pieces);
                for (std::size_t k = 0; k < in.size(); ++k) {
                    const EntryRef ref = entries_.in_ref.at(static_cast<std::size_t>(in[k].entry));
                    if (in[k].cell != face.cell ||
                        entries_.pieces[static_cast<std::size_t>(ref.piece)].face != face.face) {
                        throw std::invalid_argument("gaze: a look by face is given an entry of another face");
                    }
                    relations_[k].in = in[k];
                    by_square_[ref.square].push_back({ref.piece, static_cast<int>(k)});
                }
                const int side = counts.look_side * counts.look_points;
                found_.reserve(in.size() * static_cast<std::size_t>(side * side));
            }

            void look(LookCounts* done) {
                for (const auto& [square, entries] : by_square_) {
                    std::fill(asked_.begin(), asked_.end(), 0);
                    for (const auto& [piece, slot] : entries) {
                        asked_[static_cast<std::size_t>(piece)] = 1;
                        slot_[static_cast<std::size_t>(piece)] = slot;
                    }
                    for (int b = 0; b < counts_.look_side; ++b) {
                        for (int a = 0; a < counts_.look_side; ++a) {
                            along(square, a, b, done);
                        }
                    }
                }
                done->looks += static_cast<long>(in_.size());
                done->regions_drawn += raster_.regions_drawn();
                gather(found_, &relations_);
            }

            std::vector<Relation>& relations() { return relations_; }
            // By entry, in the order they were given.
            std::vector<std::vector<Opening>>& openings() { return openings_; }

        private:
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
                const std::vector<LookPoint>& points = raster_.along(outward, shift, asked_);
                const Vec3 d = cell_.placement.to_world_direction(outward);
                ++done->directions;
                done->points += static_cast<long>(points.size());
                std::fill(count_.begin(), count_.end(), 0);
                for (const LookPoint& p : points) {
                    ++count_[static_cast<std::size_t>(p.piece)];
                }
                met_.clear();
                const Real part = Real(1) / static_cast<Real>(side * side);
                const LookPoint* last = nullptr;  // the last point that found something, and what
                bool single = false, opened = false;
                for (const LookPoint& p : points) {
                    const std::size_t piece = static_cast<std::size_t>(p.piece);
                    const int slot = slot_[piece];
                    Relation& r = relations_[static_cast<std::size_t>(slot)];
                    const Real measure = entries_.in_measure[static_cast<std::size_t>(r.in.entry)] * part /
                                         static_cast<Real>(count_[piece]);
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
                    if (last != nullptr && last->piece == p.piece && last->cell == p.cell &&
                        last->piece_there == p.piece_there && single) {
                        // (A piece lies on one face: the point before found the same.)
                        ++found_.back().count;
                        if (opened) {
                            open(slot, p, measure, d);
                        }
                        continue;
                    }
                    const Met& m = met_by(p.cell, p.face, d);
                    const int first = m.asset->entries.out_group[static_cast<std::size_t>(p.piece_there)].first;
                    bool opens = false;
                    for (int k = 0; k < m.count; ++k) {
                        const int out = first + m.held[k].first;
                        found_.push_back({slot, {p.cell, out}, measure * m.held[k].second});
                        opens = opens || m.asset->through_share[static_cast<std::size_t>(out)] > 0;
                    }
                    last = &p;
                    single = m.count == 1;
                    opened = opens && want_openings_;
                    if (opened) {
                        open(slot, p, measure, d);
                    }
                }
            }

            void open(int slot, const LookPoint& p, Real measure, Vec3 d) {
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
                openings_[static_cast<std::size_t>(slot)].push_back(o);
            }

            World& world_;
            const Face face_;
            const std::vector<Port>& in_;
            const GazeCounts& counts_;
            const bool want_openings_;
            const UnifiedCell& cell_;
            const CellEntries& entries_;
            const FaceGeometry& geometry_;
            const Frame frame_;
            FaceRaster raster_;
            // The entries of each direction square: the piece and the place in the list.
            std::map<int, std::vector<std::pair<int, int>>> by_square_;
            std::vector<char> asked_;
            std::vector<int> slot_, count_;  // by piece
            std::vector<Met> met_;
            std::vector<Found> found_;
            std::vector<Relation> relations_;
            std::vector<std::vector<Opening>> openings_;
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
        std::optional<Drawing> settle(World& world, std::size_t entry, Real demand, const GazeCounts& counts,
                                      Relation* r, LookCounts* done) {
            const Real nu = world.asset(r->in.cell).entries.in_measure[static_cast<std::size_t>(r->in.entry)];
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
        check(counts);
        const bool matched =
            std::all_of(looks.begin(), looks.end(), [](const Looking& l) { return l.demand.size() == l.in.size(); });
        if (counts.max_tries < 1 || counts.line_steps < 1 || !(counts.line_price > 0) || !matched) {
            throw std::invalid_argument("gaze: a look needs a demand an entry, tries and answers of a line of 1 or "
                                        "more, and a line price above 0");
        }
        std::vector<Seeing> seeing(looks.size());
        world.in_parallel(looks.size(), [&](std::size_t n) {
            Seeing s;
            FaceLook look(world, looks[n].face, looks[n].in, counts, true);
            look.look(&s.face);
            s.relations = std::move(look.relations());
            s.entries.resize(s.relations.size());
            for (std::size_t k = 0; k < s.relations.size(); ++k) {
                if (const auto lines = settle(world, k, looks[n].demand[k], counts, &s.relations[k], &s.entries[k])) {
                    s.drawings.push_back(*lines);
                    s.openings.push_back(std::move(look.openings()[k]));
                }
            }
            seeing[n] = std::move(s);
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

    std::vector<Relation> look_out(World& world, Face face, const std::vector<Port>& in,
                                   const std::vector<Real>& demand, const GazeCounts& counts, LookCounts* done) {
        return std::move(look_out(world, {{face, in, demand}}, counts, done).front());
    }

    std::vector<Relation> look_seen(World& world, Face face, const std::vector<Port>& in, const GazeCounts& counts,
                                    LookCounts* done) {
        check(counts);
        LookCounts here;
        FaceLook look(world, face, in, counts, false);
        look.look(&here);
        if (done != nullptr) {
            done->add(here);
        }
        return std::move(look.relations());
    }

}  // namespace bolt::gaze
