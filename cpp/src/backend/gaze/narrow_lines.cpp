#include "narrow_lines.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>

#include "bolt/core/keyed.hpp"
#include "bolt/core/sum.hpp"
#include "in_parallel.hpp"
#include "pencil_sheet.hpp"

namespace bolt::gaze {

    namespace {

        // The lines a thread takes at once.
        constexpr std::size_t BLOCK = 4;
        // The lines handed on at once.
        constexpr std::size_t HELD = 1 << 16;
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
                for (const auto& [in, relation] : region.relations) {
                    const auto found = region.demand.find(in.cell);
                    if (relation.by == Through::NONE || found == region.demand.end()) {
                        continue;
                    }
                    const Colour w = found->second.in.at(static_cast<std::size_t>(in.entry));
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
                bool coarse = inside_ > 0 && measure > inside_;
                for (const SeenFace& seen : piece.near) {
                    if (part_.sheet->meets(piece.tile.place, faces_[static_cast<std::size_t>(seen.face)])) {
                        here.push_back(seen);
                        coarse = coarse || measure > seen.a_line;
                    }
                }
                if (here.empty() && !(inside_ > 0)) {
                    return false;
                }
                if (!coarse) {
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

            void run(const std::vector<Part>& parts, const TakeLines& take, NarrowLight* out) {
                std::vector<std::vector<Tile>> tiles = first_tiles(parts);
                refine(parts, &tiles, out);
                for (std::size_t p = 0; p < parts.size(); ++p) {
                    out->lines += static_cast<long>(tiles[p].size());
                    for (std::size_t first = 0; first < tiles[p].size(); first += HELD) {
                        std::vector<LightLine> lines(std::min(HELD, tiles[p].size() - first));
                        follow(parts[p], tiles[p], first, lines.size(), 0, out,
                               [&](std::size_t k, LightLine&& line) { lines[k] = std::move(line); });
                        take(parts[p].source, lines);
                        if (counts_.unfound_directions > 0 && parts[p].sheet) {
                            keep_unfound(parts[p], tiles[p], first, lines, out);
                        }
                    }
                }
            }

        private:
            // The lines say what of this light is laid, and with how much; the corners of a tile only over what.
            void keep_unfound(const Part& part, const std::vector<Tile>& tiles, std::size_t first,
                              const std::vector<LightLine>& lines, NarrowLight* out) const {
                std::vector<std::pair<std::size_t, const Landing*>> landings;
                for (std::size_t k = 0; k < lines.size(); ++k) {
                    for (const Landing& landing : lines[k].landings) {
                        if (seen(landing.at.cell)) {
                            landings.push_back({first + k, &landing});
                        }
                    }
                    for (const auto& [port, flux] : lines[k].unfound_entered) {
                        if (seen(port.cell)) {
                            out->unfound_entered.push_back({port, flux});
                        }
                    }
                }
                const std::size_t before = out->unfound.size();
                out->unfound.resize(before + landings.size());
                in_parallel(landings.size(), [&](std::size_t n) {
                    out->unfound[before + n] = spread(part, tiles[landings[n].first], *landings[n].second);
                });
            }
            bool seen(int cell) const { return region_.seen.count(cell) > 0; }
            UnfoundLanding spread(const Part& part, const Tile& tile, const Landing& landing) const {
                UnfoundLanding out;
                out.at[0] = landing.at;
                out.power = landing.power;
                if (!landing.repeats) {
                    return out;
                }
                std::array<LightAt, 4> corners;
                constexpr std::array<Vec2, 4> ROUND{Vec2{0, 0}, Vec2{1, 0}, Vec2{1, 1}, Vec2{0, 1}};
                for (std::size_t c = 0; c < corners.size(); ++c) {
                    LightStart start;
                    std::tie(start.point, start.direction) = part.sheet->at(tile.place.at(ROUND[c]));
                    start.cell = world_.cell(part.source).geometry.has_region() ? part.source : -1;
                    start.place = place_of(*part.sheet, start);
                    const std::optional<LightAt> at =
                        follow_way(world_.carrier(), met_, start, landing, counts_.line_steps);
                    if (!at) {
                        return out;
                    }
                    corners[c] = *at;
                }
                if (one_surface(world_.carrier(), corners)) {
                    out.at = corners;
                    out.lines = 4;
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
                            near.push_back({static_cast<int>(f), std::max(sheet.measure_of(faces[f]) / lines, along)});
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

            // Pilot lines find the light that turns on its way, which no face says where to look for: a
            // tile whose line lays more than an even share after a sharp turn (with no sheet, any light) is
            // divided. The even share is of all sources together. The pilots only divide; the light is that
            // of new lines.
            void refine(const std::vector<Part>& parts, std::vector<std::vector<Tile>>* tiles, NarrowLight* out) const {
                std::vector<std::vector<Tile>> open = *tiles, still(parts.size());
                Real even = 0;
                for (std::uint64_t round = 1;; ++round) {
                    // Of each pilot what its light is worth, and whether it lies after a turn.
                    std::vector<std::vector<std::pair<Real, bool>>> pilots(parts.size());
                    CompensatedSum all;
                    std::size_t count = 0;
                    for (std::size_t p = 0; p < parts.size(); ++p) {
                        pilots[p].resize(open[p].size());
                        follow(parts[p], open[p], 0, open[p].size(), round, out, [&](std::size_t k, LightLine&& line) {
                            pilots[p][k] = {value_of(region_, line), line.laid_after_turn};
                        });
                        for (const auto& [value, turned] : pilots[p]) {
                            all.add(value);
                        }
                        count += pilots[p].size();
                    }
                    if (count == 0) {
                        break;
                    }
                    out->pilots += static_cast<long>(count);
                    even = round == 1 ? all.value() / static_cast<Real>(count) : even;
                    for (std::size_t p = 0; p < parts.size(); ++p) {
                        std::vector<Tile> next;
                        for (std::size_t k = 0; k < open[p].size(); ++k) {
                            const auto& [value, turned] = pilots[p][k];
                            if (even > 0 && value > even && (turned || !parts[p].sheet)) {
                                const std::vector<Tile> quarters = split(parts[p], open[p][k]);
                                next.insert(next.end(), quarters.begin(), quarters.end());
                            } else {
                                still[p].push_back(open[p][k]);
                            }
                        }
                        open[p] = std::move(next);
                    }
                }
                *tiles = std::move(still);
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
                    if (round == 0 && counts_.unfound_directions > 0) {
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

            // The lines of `count` tiles from `first` on: each(k, line) by the thread that followed it, k from 0.
            template <typename Each>
            void follow(const Part& part, const std::vector<Tile>& tiles, std::size_t first, std::size_t count,
                        std::uint64_t round, NarrowLight* out, const Each& each) const {
                std::vector<Colour> emitted(count);
                std::vector<long> segments(count);
                in_parallel((count + BLOCK - 1) / BLOCK, [&](std::size_t block) {
                    for (std::size_t k = block * BLOCK; k < std::min(count, (block + 1) * BLOCK); ++k) {
                        const LightStart start = start_of(part, tiles[first + k], round, first + k);
                        LightLine line =
                            follow_light(world_.carrier(), met_, start, counts_.line_steps, counts_.branch_target);
                        emitted[k] = start.weight;
                        segments[k] = line.segments;
                        each(k, std::move(line));
                    }
                });
                for (std::size_t k = 0; k < count; ++k) {
                    out->segments += segments[k];
                    out->emitted = round == 0 ? out->emitted + emitted[k] : out->emitted;
                }
            }

            World& world_;
            const Region& region_;
            const MetCellOf& met_;
            const GazeCounts& counts_;
            const WantedFaces& wanted_;
        };

    }  // namespace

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
