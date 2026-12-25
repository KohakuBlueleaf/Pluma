#include "narrow_lines.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>

#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/sum.hpp"
#include "../demand/entry_groups.hpp"
#include "../in_parallel.hpp"
#include "pencil_sheet.hpp"

namespace bolt::gaze {

    namespace {

        // The lines a thread takes at once.
        constexpr std::size_t BLOCK = 4;
        // What a sharp surface sends on of one line is to be at most one part in so many of what a line may carry where
        // the tile lies. Below 4 a tile there need not be finer than those around it (docs/gaze.md 7).
        constexpr Real TURNED = 6;
        // The tiles a thread decides on at once.
        constexpr std::size_t DECIDED = 256;
        // The pieces a sheet is divided into before each is a task of its own.
        constexpr std::size_t PIECES = 512;

        // What the numbers of a line decide, with the source's cell, its part and the line's place.
        enum Draw : std::uint64_t { DRAW_PLACE_U = 1, DRAW_PLACE_V, DRAW_TURN_U, DRAW_TURN_V, DRAW_KEY };

        Real sum(Colour c) {
            return c.x + c.y + c.z;
        }

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // What the light laid by a line changes the measurement by.
        Real value_of(const Region& region, const LightLine& line) {
            Real value = 0;
            for (const Laid& laid : line.laid) {
                const auto found = region.demand.find(laid.cell);
                if (laid.as != Laid::As::LAID || found == region.demand.end()) {
                    continue;
                }
                const CellDemand& w = found->second;
                const auto k = static_cast<std::size_t>(laid.unknown.index);
                const std::vector<Colour>& of = laid.unknown.set.kind == SetKind::IN ? w.in
                                                : laid.unknown.set.kind == SetKind::OUT
                                                    ? w.out
                                                    : w.sets.at(static_cast<std::size_t>(laid.unknown.set.index));
                value += k < of.size() ? sum(of[k] * laid.flux) : Real(0);
            }
            return value;
        }

        // The faces through which light reaches the cells in the solve, and those of the cells an asked
        // entry sees through: each with the lines its demand asks for.
        class WantedFaces {
        public:
            WantedFaces(World& world, const Region& region, Real line_price) : world_(world) {
                for (const int cell : region.cells) {
                    const auto found = region.demand.find(cell);
                    if (found != region.demand.end()) {
                        add_cell(cell, found->second.in, line_price);
                    }
                }
                add_seen_through(region, line_price);
                hold_all();
            }

            const std::vector<Wanted>& faces() const { return faces_; }
            // The lines a source inside the region of a wanted cell is asked for; 0 for another cell.
            Real inside(int cell) const {
                const auto found = by_cell_.find(cell);
                return found == by_cell_.end() ? Real(0) : found->second;
            }

            // The boxes of the wanted cells, and the sphere that holds them all.
            struct Box {
                Vec3 lo{}, hi{};
            };
            const std::map<int, Box>& boxes() const { return boxes_; }
            Vec3 centre() const { return centre_; }
            Real radius() const { return radius_; }

        private:
            static void widen(Box* box, Vec3 p) {
                box->lo = {std::min(box->lo.x, p.x), std::min(box->lo.y, p.y), std::min(box->lo.z, p.z)};
                box->hi = {std::max(box->hi.x, p.x), std::max(box->hi.y, p.y), std::max(box->hi.z, p.z)};
            }
            void hold_all() {
                if (boxes_.empty()) {
                    return;
                }
                Box all = boxes_.begin()->second;
                for (const auto& [cell, box] : boxes_) {
                    widen(&all, box.lo);
                    widen(&all, box.hi);
                }
                centre_ = Real(0.5) * (all.lo + all.hi);
                radius_ = Real(0.5) * length(all.hi - all.lo);
            }

            // The largest share of the light entering by the face that a sharp surface of the cell sends on
            // (docs/gaze.md 2: R): said by the cell and by no line of the frame.
            Real turns(int cell, int face) const {
                const Asset& asset = world_.asset(cell);
                Real most = 0;
                for (const int i : asset.face_in.at(static_cast<std::size_t>(face))) {
                    most = asset.broad.first_rays
                               ? std::max(most, largest((*asset.broad.first_rays)[static_cast<std::size_t>(i)]))
                               : most;
                }
                return most;
            }

            void add_face(int cell, int face, Real lines) {
                const UnifiedCell& c = world_.cell(cell);
                const FaceGeometry& g = c.geometry.faces[static_cast<std::size_t>(face)];
                Wanted w;
                for (const Vec2& st : g.polygon) {
                    w.corners.push_back(c.placement.to_world(g.point(st)));
                }
                for (const Vec3& p : w.corners) {
                    widen(&boxes_.try_emplace(cell, Box{p, p}).first->second, p);
                }
                w.normal = c.placement.to_world_direction(g.normal());
                w.lines = lines;
                w.turns = turns(cell, face);
                faces_.push_back(std::move(w));
                by_cell_[cell] += lines;
            }

            void add_cell(int cell, const std::vector<Colour>& demand, Real line_price) {
                const Asset& asset = world_.asset(cell);
                for (std::size_t f = 0; f < asset.face_in.size(); ++f) {
                    Colour d{};
                    for (const int i : asset.face_in[f]) {
                        const auto k = static_cast<std::size_t>(i);
                        d = d + asset.entries.in_measure[k] * demand.at(k);
                    }
                    if (largest(d) > 0) {
                        add_face(cell, static_cast<int>(f), std::ceil(largest(d) / line_price));
                    }
                }
            }

            // The light that comes through a cell reaches the entry by whatever face it came in by.
            void add_seen_through(const Region& region, Real line_price) {
                std::map<int, Real> through;
                int grouped = -1;  // the cell of `groups`
                EntryGroups groups;
                for (const auto& [in, relation] : region.relations) {
                    const auto found = region.demand.find(in.cell);
                    if (relation.by == Through::NONE || found == region.demand.end()) {
                        continue;
                    }
                    if (in.cell != grouped) {
                        grouped = in.cell;
                        groups = groups_of(region, in.cell, world_.asset(in.cell).entries);
                    }
                    Colour w{};
                    groups.over(in.entry, [&](int entry, Real share) {
                        w = w + share * found->second.in.at(static_cast<std::size_t>(entry));
                    });
                    for (const Seen& seen : relation.seen) {
                        const Real phi =
                            world_.asset(seen.out.cell).through_share[static_cast<std::size_t>(seen.out.entry)];
                        const Real d = seen.measure * phi * largest(w);
                        if (d > 0) {
                            through[seen.out.cell] += d;
                        }
                    }
                }
                for (const auto& [cell, d] : through) {
                    const auto count = world_.cell(cell).geometry.faces.size();
                    for (std::size_t f = 0; f < count; ++f) {
                        add_face(cell, static_cast<int>(f), std::ceil(d / line_price));
                    }
                }
            }

            World& world_;
            std::vector<Wanted> faces_;
            std::map<int, Real> by_cell_;
            std::map<int, Box> boxes_;
            Vec3 centre_{};
            Real radius_ = 0;
        };

        // One part of a source: the sheet of a pencil, or the lines a cell emits itself.
        struct Part {
            int source = -1, number = 0;
            std::optional<PencilSheet> sheet;
            const std::function<Line(int, int, Vec2, Vec2)>* emit = nullptr;
        };

        // A line's share of its part: a tile of the sheet, or a box of the unit square of places by the
        // unit square of directions.
        struct Tile {
            SheetTile place, turn;
            Real share(const Part& part) const {
                const Real s = place.side * place.side;
                return part.sheet ? s : s * turn.side * turn.side;
            }
            // Makes it the tile that `split` made it of; false: it is the whole.
            bool widen(const Part& part) {
                SheetTile& of = part.sheet || place.side < turn.side ? place : turn;
                if (!(of.side < 1)) {
                    return false;
                }
                const Real side = 2 * of.side;
                of = {{side * std::floor(of.corner.x / side), side * std::floor(of.corner.y / side)}, side};
                return true;
            }
            // Whether another tile of the same division lies in it.
            bool holds(const Tile& other) const {
                const auto in = [](const SheetTile& t, const SheetTile& o) {
                    return o.side <= t.side && o.corner.x >= t.corner.x && o.corner.x < t.corner.x + t.side &&
                           o.corner.y >= t.corner.y && o.corner.y < t.corner.y + t.side;
                };
                return in(place, other.place) && in(turn, other.turn);
            }
        };

        std::vector<Tile> split(const Part& part, const Tile& tile) {
            const auto quarters = [](const SheetTile& t) {
                const Real half = t.side / 2;
                std::vector<SheetTile> out;
                for (int k = 0; k < 4; ++k) {
                    out.push_back({t.at({Real(k % 2) / 2, Real(k / 2) / 2}), half});
                }
                return out;
            };
            // With no sheet the places and the directions are divided in turn, the larger share first.
            std::vector<Tile> out;
            if (part.sheet || tile.place.side >= tile.turn.side) {
                for (const SheetTile& place : quarters(tile.place)) {
                    out.push_back({place, tile.turn});
                }
            } else {
                for (const SheetTile& turn : quarters(tile.turn)) {
                    out.push_back({tile.place, turn});
                }
            }
            return out;
        }

        // A wanted face as one sheet sees it: the largest measure that a line of the sheet may stand for
        // where it can meet the face.
        struct SeenFace {
            int face = -1;
            Real a_line = 0;
        };

        // The tiles of a sheet that can meet a wanted face: one is divided while it stands for more than a
        // line there should. What lies outside them is no line's (docs/gaze.md 7: light that would come from
        // there by a mirror is not looked for). `inside` 0: the source stands in no wanted cell, else the
        // most any tile may stand for.
        class Divided {
        public:
            Divided(const Part& part, const std::vector<Wanted>& faces, std::vector<SeenFace> near, Real inside)
                : part_(part), faces_(faces), inside_(inside), open_{{Tile{}, std::move(near), false}} {}

            // Divides until there are `wanted` pieces, or all are tiles. The pieces keep the order of their tiles.
            void open(std::size_t wanted) {
                for (bool divided = true; divided && open_.size() < wanted;) {
                    divided = false;
                    std::vector<Piece> next;
                    for (Piece& piece : open_) {
                        if (piece.is_tile) {
                            next.push_back(std::move(piece));
                        } else {
                            divided = step(piece, &next) || divided;
                        }
                    }
                    open_ = std::move(next);
                }
            }
            std::size_t pieces() const { return open_.size(); }
            std::vector<Tile> tiles_of(std::size_t piece) const {
                std::vector<Tile> out;
                gather(open_[piece], &out);
                return out;
            }

        private:
            struct Piece {
                Tile tile;
                std::vector<SeenFace> near;  // the faces its parent meets
                bool is_tile = false;        // it is fine enough
            };

            // What becomes of a piece: nothing, itself as a tile, or its quarters (then true).
            bool step(const Piece& piece, std::vector<Piece>* out) const {
                const Real measure = part_.sheet->measure() * piece.tile.share(part_);
                std::vector<SeenFace> here;
                // What a line may stand for here, by the faces it can meet, and the largest share that one of them
                // turns.
                Real a_line = inside_ > 0 ? inside_ : std::numeric_limits<Real>::infinity(), turns = 0;
                for (const SeenFace& seen : piece.near) {
                    if (part_.sheet->meets(piece.tile.place, faces_[static_cast<std::size_t>(seen.face)])) {
                        here.push_back(seen);
                        a_line = std::min(a_line, seen.a_line);
                        turns = std::max(turns, faces_[static_cast<std::size_t>(seen.face)].turns);
                    }
                }
                if (here.empty() && !(inside_ > 0)) {
                    return false;
                }
                if (!(std::max(TURNED * turns, Real(1)) * measure > a_line)) {
                    out->push_back({piece.tile, {}, true});
                    return false;
                }
                for (const Tile& quarter : split(part_, piece.tile)) {
                    out->push_back({quarter, here, false});
                }
                return true;
            }
            void gather(const Piece& piece, std::vector<Tile>* out) const {
                if (piece.is_tile) {
                    out->push_back(piece.tile);
                    return;
                }
                std::vector<Piece> next;
                step(piece, &next);
                for (const Piece& p : next) {
                    gather(p, out);
                }
            }

            const Part& part_;
            const std::vector<Wanted>& faces_;
            const Real inside_;
            std::vector<Piece> open_;
        };

        class Lines {
        public:
            Lines(World& world, const Region& region, const MetCellOf& met, const GazeCounts& counts,
                  const WantedFaces& wanted)
                : world_(world), region_(region), met_(met), counts_(counts), wanted_(wanted) {}

            // The rounds of docs/gaze.md 7: the lines of one say which tiles are divided for the next.
            void run(const std::vector<Part>& parts, const TakeLines& take, NarrowLight* out) {
                std::vector<std::vector<Tile>> tiles = first_tiles(parts);
                // By tile: the share its estimate has in that of the first tile it lies in.
                std::vector<std::vector<Real>> weights(parts.size());
                for (std::size_t p = 0; p < parts.size(); ++p) {
                    weights[p].assign(tiles[p].size(), 1);
                }
                EvenShare even;
                for (std::uint64_t round = 0;; ++round) {
                    std::vector<std::vector<LightLine>> lines(parts.size());
                    std::vector<std::vector<Found>> found(parts.size());
                    std::size_t count = 0;
                    for (std::size_t p = 0; p < parts.size(); ++p) {
                        count += tiles[p].size();
                        lines[p].resize(tiles[p].size());
                        found[p].resize(tiles[p].size());
                        follow(parts[p], tiles[p], weights[p], round, out, [&](std::size_t k, LightLine&& line) {
                            found[p][k] = {value_of(region_, line), line.laid_after_turn};
                            lines[p][k] = std::move(line);
                        });
                    }
                    if (count == 0) {
                        return;
                    }
                    if (round == 0) {
                        even = EvenShare(found);
                    }
                    for (std::size_t p = 0; p < parts.size(); ++p) {
                        out->lines += static_cast<long>(tiles[p].size());
                        const std::vector<char> divided = divides(parts[p], tiles[p], found[p], even, round == 0);
                        std::vector<Tile> next;
                        std::vector<Real> next_weights;
                        for (std::size_t k = 0; k < tiles[p].size(); ++k) {
                            if (divided[k] == 0) {
                                weigh(&lines[p][k], weights[p][k]);
                                continue;
                            }
                            ++out->divided;
                            const std::vector<Tile> quarters = split(parts[p], tiles[p][k]);
                            const Real own = 1 / static_cast<Real>(quarters.size() + 1);
                            weigh(&lines[p][k], own * weights[p][k]);
                            next.insert(next.end(), quarters.begin(), quarters.end());
                            next_weights.insert(next_weights.end(), quarters.size(), (1 - own) * weights[p][k]);
                        }
                        if (!lines[p].empty()) {
                            take(parts[p].source, lines[p]);
                        }
                        if (counts_.unfound_directions > 0 && parts[p].sheet) {
                            keep_unfound(parts[p], tiles[p], lines[p], out);
                        }
                        lines[p] = {};
                        tiles[p] = std::move(next);
                        weights[p] = std::move(next_weights);
                    }
                }
            }

        private:
            // The lines say what of this light is laid, and with how much; the corners of a tile only over what.
            void keep_unfound(const Part& part, const std::vector<Tile>& tiles, const std::vector<LightLine>& lines,
                              NarrowLight* out) const {
                // By line that has any: its landings, and where the first of them stands among all.
                struct OfLine {
                    std::size_t line = 0, first = 0;
                    std::vector<const Landing*> landings;
                };
                std::vector<OfLine> of_lines;
                std::size_t count = out->unfound.size();
                for (std::size_t k = 0; k < lines.size(); ++k) {
                    OfLine of{k, count, {}};
                    for (const Landing& landing : lines[k].landings) {
                        if (seen(landing.at.cell)) {
                            of.landings.push_back(&landing);
                        }
                    }
                    count += of.landings.size();
                    if (!of.landings.empty()) {
                        of_lines.push_back(std::move(of));
                    }
                    for (const auto& [port, flux] : lines[k].unfound_entered) {
                        if (seen(port.cell)) {
                            out->unfound_entered.push_back({port, flux});
                        }
                    }
                }
                out->unfound.resize(count);
                in_parallel(of_lines.size(), [&](std::size_t n) {
                    const OfLine& of = of_lines[n];
                    std::vector<UnfoundLanding> landed = spread(part, tiles[of.line], of.landings);
                    std::move(landed.begin(), landed.end(),
                              out->unfound.begin() + static_cast<std::ptrdiff_t>(of.first));
                });
            }
            bool seen(int cell) const { return region_.seen.count(cell) > 0; }
            // The landings of a line, each between the corners of its tile where all four come to it.
            std::vector<UnfoundLanding> spread(const Part& part, const Tile& tile,
                                               const std::vector<const Landing*>& landings) const {
                std::vector<UnfoundLanding> out(landings.size());
                // Those that a line beside it can come to, and their places among all.
                std::vector<const Landing*> repeats;
                std::vector<std::size_t> at;
                for (std::size_t n = 0; n < landings.size(); ++n) {
                    out[n].at[0] = landings[n]->at;
                    out[n].power = landings[n]->power;
                    if (landings[n]->repeats) {
                        repeats.push_back(landings[n]);
                        at.push_back(n);
                    }
                }
                std::array<std::vector<std::optional<LightAt>>, 4> corners;
                constexpr std::array<Vec2, 4> ROUND{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}, Vec2{0, 1}};
                for (std::size_t c = 0; c < corners.size(); ++c) {
                    LightStart start;
                    std::tie(start.point, start.direction) = part.sheet->at(tile.place.at(ROUND[c]));
                    start.cell = world_.cell(part.source).geometry.has_region() ? part.source : -1;
                    start.place = place_of(*part.sheet, start);
                    corners[c] = follow_ways(world_.carrier(), met_, start, repeats, counts_.line_steps);
                }
                for (std::size_t n = 0; n < repeats.size(); ++n) {
                    std::array<LightAt, 4> beam;
                    bool all = true;
                    for (std::size_t c = 0; c < corners.size(); ++c) {
                        all = all && corners[c][n].has_value();
                        beam[c] = all ? *corners[c][n] : LightAt{};
                    }
                    if (all && one_surface(world_.carrier(), beam)) {
                        out[at[n]].at = beam;
                        out[at[n]].lines = 4;
                    }
                }
                return out;
            }
            static ArrivalPlace place_of(const PencilSheet& sheet, const LightStart& start) {
                return sheet.from_point() ? ArrivalPlace{start.point, false, false, {}, {}}
                                          : ArrivalPlace{Real(-1) * start.direction, true, false, {}, {}};
            }

            Real uniform(const Part& part, std::uint64_t round, std::size_t k, Draw what) const {
                const std::uint64_t of = mix64((static_cast<std::uint64_t>(part.source) << 32) ^
                                               (static_cast<std::uint64_t>(part.number) << 16) ^ round);
                return keyed_uniform(counts_.stream, of, k, what);
            }

            // The most flux a part can bring to a wanted face with nothing in the way.
            Real could_bring(const Part& part, std::size_t face) const {
                const Wanted& wanted = wanted_.faces()[face];
                const Real measure = part.sheet->measure_of(wanted);
                return measure > 0 && part.sheet->meets(SheetTile{}, wanted) ? measure * part.sheet->strength()
                                                                             : Real(0);
            }

            // The lines a face asks for are divided among the parts by what each could bring there, so that
            // each of its lines carries about the same flux and a far lamp gets few.
            std::vector<std::vector<Tile>> first_tiles(const std::vector<Part>& parts) const {
                const std::vector<Wanted>& faces = wanted_.faces();
                std::vector<std::vector<Real>> brings(parts.size());
                std::vector<Real> at_face(faces.size());
                Real asked = 0, power = 0;
                for (const Wanted& face : faces) {
                    asked += face.lines;
                }
                for (std::size_t p = 0; p < parts.size(); ++p) {
                    power += parts[p].sheet ? Real(0) : largest(whole_flux(parts[p]));
                    for (std::size_t f = 0; parts[p].sheet && f < faces.size(); ++f) {
                        brings[p].push_back(could_bring(parts[p], f));
                        at_face[f] += brings[p].back();
                    }
                }
                std::vector<std::vector<Tile>> tiles(parts.size());
                std::vector<std::optional<Divided>> sheets(parts.size());
                in_parallel(parts.size(), [&](std::size_t p) {
                    if (!parts[p].sheet) {
                        // Nothing says where such lines go: as many as the faces ask for, evenly.
                        const Real lines = power > 0 ? asked * largest(whole_flux(parts[p])) / power : Real(1);
                        tiles[p].push_back({});
                        while (static_cast<Real>(tiles[p].size()) < lines) {
                            tiles[p] = split_all(parts[p], tiles[p]);
                        }
                        return;
                    }
                    const PencilSheet& sheet = *parts[p].sheet;
                    std::vector<SeenFace> near;
                    for (std::size_t f = 0; f < faces.size(); ++f) {
                        if (brings[p][f] > 0) {
                            const Real lines = faces[f].lines * brings[p][f] / at_face[f];
                            // A face seen almost edge on is long and thin: its lines stand along it.
                            const Real along = lines > 1 ? sheet.longest_square(faces[f]) / (lines * lines) : Real(0);
                            const Real a_line = std::max(sheet.measure_of(faces[f]) / lines, along);
                            near.push_back({static_cast<int>(f), a_line});
                        }
                    }
                    const Real home = sheet.from_point() ? wanted_.inside(world_.carrier().inside(sheet.origin())) : 0;
                    const Real inside = home > 0 ? sheet.measure() / home : Real(0);
                    sheets[p].emplace(parts[p], faces, std::move(near), inside);
                    sheets[p]->open(PIECES);
                });
                // One sheet can hold most of the tiles: a task is a piece of one.
                std::vector<std::pair<std::size_t, std::size_t>> pieces;
                for (std::size_t p = 0; p < parts.size(); ++p) {
                    for (std::size_t k = 0; sheets[p] && k < sheets[p]->pieces(); ++k) {
                        pieces.push_back({p, k});
                    }
                }
                std::vector<std::vector<Tile>> found(pieces.size());
                in_parallel(pieces.size(),
                            [&](std::size_t n) { found[n] = sheets[pieces[n].first]->tiles_of(pieces[n].second); });
                for (std::size_t n = 0; n < pieces.size(); ++n) {
                    std::vector<Tile>& to = tiles[pieces[n].first];
                    to.insert(to.end(), found[n].begin(), found[n].end());
                }
                return tiles;
            }

            // The power of the lines of a part with no sheet.
            Colour whole_flux(const Part& part) const { return world_.cell(part.source).source.bounds.power; }

            static std::vector<Tile> split_all(const Part& part, const std::vector<Tile>& tiles) {
                std::vector<Tile> out;
                for (const Tile& tile : tiles) {
                    const std::vector<Tile> parts = split(part, tile);
                    out.insert(out.end(), parts.begin(), parts.end());
                }
                return out;
            }

            // What a line found: what its light is worth, and whether some of it lies after a turn.
            struct Found {
                Real value = 0;
                bool turned = false;
            };

            // What a line of the first round finds in the mean, of all sources together.
            class EvenShare {
            public:
                EvenShare() = default;
                explicit EvenShare(const std::vector<std::vector<Found>>& found) {
                    CompensatedSum all;
                    for (const std::vector<Found>& of : found) {
                        for (const Found& f : of) {
                            all.add(f.value);
                            ++count_;
                        }
                    }
                    all_ = all.value();
                }
                Real of_all() const { return all_ / static_cast<Real>(count_); }
                // Without the one of that value; infinite where it is alone.
                Real of_others(Real value) const {
                    return count_ > 1 ? (all_ - value) / static_cast<Real>(count_ - 1)
                                      : std::numeric_limits<Real>::infinity();
                }

            private:
                Real all_ = 0;
                std::size_t count_ = 0;
            };

            // By tile, whether it is divided, from what the lines of the others found (docs/gaze.md 7). The tiles stand
            // in the order of their division, so those of one square of it stand together.
            std::vector<char> divides(const Part& part, const std::vector<Tile>& tiles, const std::vector<Found>& found,
                                      const EvenShare& even, bool first_round) const {
                std::vector<char> out(tiles.size());
                if (part.sheet && std::none_of(found.begin(), found.end(), [](const Found& f) { return f.turned; })) {
                    return out;
                }
                in_parallel((tiles.size() + DECIDED - 1) / DECIDED, [&](std::size_t block) {
                    for (std::size_t k = block * DECIDED; k < std::min(tiles.size(), (block + 1) * DECIDED); ++k) {
                        const Real share = first_round ? even.of_others(found[k].value) : even.of_all();
                        const Found expected = beside(part, tiles, found, k);
                        out[k] = share > 0 && expected.value > share && (expected.turned || !part.sheet) ? 1 : 0;
                    }
                });
                return out;
            }

            // What a tile is expected to hold by the lines of the others in the smallest square of the division that
            // holds any.
            static Found beside(const Part& part, const std::vector<Tile>& tiles, const std::vector<Found>& found,
                                std::size_t k) {
                Found out;
                Real share = 0;
                std::size_t begin = k, end = k + 1;
                const auto take = [&](std::size_t of) {
                    out.value += found[of].value;
                    out.turned = out.turned || found[of].turned;
                    share += tiles[of].share(part);
                };
                for (Tile square = tiles[k]; !(share > 0) && square.widen(part);) {
                    while (begin > 0 && square.holds(tiles[begin - 1])) {
                        take(--begin);
                    }
                    while (end < tiles.size() && square.holds(tiles[end])) {
                        take(end++);
                    }
                }
                out.value = share > 0 ? out.value * (tiles[k].share(part) / share) : Real(0);
                return out;
            }

            LightStart start_of(const Part& part, const Tile& tile, std::uint64_t round, std::size_t k) const {
                const Vec2 place{uniform(part, round, k, DRAW_PLACE_U), uniform(part, round, k, DRAW_PLACE_V)};
                const Vec2 turn{uniform(part, round, k, DRAW_TURN_U), uniform(part, round, k, DRAW_TURN_V)};
                const UnifiedCell& cell = world_.cell(part.source);
                const std::uint64_t key =
                    mix64(counts_.stream ^ mix64((static_cast<std::uint64_t>(part.source) << 32) ^
                                                 (static_cast<std::uint64_t>(part.number) << 16) ^ round)) ^
                    mix64(k);
                if (part.sheet) {
                    const PencilSheet::SheetLine line = part.sheet->line(tile.place, place, turn);
                    LightStart start;
                    start.cell = cell.geometry.has_region() ? part.source : -1;
                    start.key = key;
                    start.point = line.origin;
                    start.direction = line.direction;
                    start.weight = line.flux;
                    start.extent = part.sheet->can_be_met();
                    if (counts_.unfound_directions > 0) {
                        start.place = place_of(*part.sheet, start);
                    }
                    return start;
                }
                LightStart start =
                    emitted_line(cell, part.source, (*part.emit)(0, 1, tile.place.at(place), tile.turn.at(turn)));
                start.key = key;
                start.keeps_home = !start.extent;
                start.weight = tile.share(part) * start.weight;
                return start;
            }

            // The lines of the tiles, whose light is to count by `weights`: each(k, line) by the thread that followed
            // it, with its whole light.
            template <typename Each>
            void follow(const Part& part, const std::vector<Tile>& tiles, const std::vector<Real>& weights,
                        std::uint64_t round, NarrowLight* out, const Each& each) const {
                std::vector<Colour> emitted(tiles.size());
                std::vector<long> segments(tiles.size());
                in_parallel((tiles.size() + BLOCK - 1) / BLOCK, [&](std::size_t block) {
                    for (std::size_t k = block * BLOCK; k < std::min(tiles.size(), (block + 1) * BLOCK); ++k) {
                        const LightStart start = start_of(part, tiles[k], round, k);
                        LightLine line =
                            follow_light(world_.carrier(), met_, start, counts_.line_steps, counts_.branch_target);
                        emitted[k] = start.weight;
                        segments[k] = line.segments;
                        each(k, std::move(line));
                    }
                });
                for (std::size_t k = 0; k < tiles.size(); ++k) {
                    out->segments += segments[k];
                    // (What is aimed is the light of the first round's tiles; the later ones estimate it again.)
                    out->emitted = round == 0 ? out->emitted + weights[k] * emitted[k] : out->emitted;
                }
            }

            World& world_;
            const Region& region_;
            const MetCellOf& met_;
            const GazeCounts& counts_;
            const WantedFaces& wanted_;
        };

    }  // namespace

    std::map<int, LinesToTurn> lines_to_turn(World& world, const Region& region, Real line_price) {
        std::map<int, LinesToTurn> out;
        for (const int cell : region.cells) {
            const auto found = region.demand.find(cell);
            const Asset& asset = world.asset(cell);
            if (found == region.demand.end() || !asset.broad.first_rays) {
                continue;
            }
            Colour all{}, by_rays{};
            for (std::size_t k = 0; k < found->second.in.size(); ++k) {
                const Colour d = asset.entries.in_measure[k] * found->second.in[k];
                all = all + d;
                by_rays = by_rays + d * (*asset.broad.first_rays)[k];
            }
            out[cell] = {largest(all) / line_price, largest(by_rays) / line_price};
        }
        return out;
    }

    NarrowLight narrow_lines(World& world, const Region& region, const MetCellOf& met, const std::set<int>& by_lines,
                             const GazeCounts& counts, const TakeLines& take) {
        if (!(counts.line_price > 0)) {
            throw std::invalid_argument("gaze: a line needs a price above 0");
        }
        const WantedFaces wanted(world, region, counts.line_price);
        std::set<std::pair<int, int>> items;
        for (const int lamp : by_lines) {
            items.insert({lamp, -1});
        }
        for (const auto& [cell, box] : wanted.boxes()) {
            std::vector<World::SourceItem> near;
            world.narrow_toward(box.lo, box.hi, &near);
            for (const World::SourceItem& item : near) {
                items.insert({item.cell, item.pencil});
            }
        }
        NarrowLight out;
        Lines lines(world, region, met, counts, wanted);
        std::vector<Part> parts;
        for (const auto& [source, pencil] : items) {
            const UnifiedCell& cell = world.cell(source);
            // Two sheets at most a pencil; the numbers of the parts name their lines' numbers.
            int number = 2 * (pencil + 1);
            if (pencil < 0) {
                if (cell.source.emit) {
                    parts.push_back({source, number, std::nullopt, &cell.source.emit});
                }
                continue;
            }
            const auto k = static_cast<std::size_t>(pencil), mapped = cell.source.pencils.size();
            const SourcePencil& narrow = k < mapped ? cell.source.pencils[k] : cell.source.unmapped.at(k - mapped);
            for (PencilSheet& sheet : PencilSheet::of(narrow, cell.placement, wanted.centre(), wanted.radius())) {
                parts.push_back({source, number++, std::move(sheet), nullptr});
            }
        }
        if (!wanted.faces().empty()) {
            lines.run(parts, take, &out);
        }
        return out;
    }

}  // namespace bolt::gaze
