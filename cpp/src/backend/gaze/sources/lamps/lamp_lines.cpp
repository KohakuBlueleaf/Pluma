#include "lamp_lines.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <unordered_map>

#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "lamp_cover.hpp"
#include "met_lamps.hpp"
#include "shining_sides.hpp"
#include "../points/seen_polygon.hpp"
#include "../points/shares.hpp"
#include "../../in_parallel.hpp"
#include "../../world/space/world_pieces.hpp"

namespace bolt::gaze {

    namespace {

        // The pieces of a face that are one task, and the most lines of a piece that are: one beside a lamp can have a
        // hundred thousand.
        constexpr std::size_t PIECES = 16;
        constexpr long LINES = 1 << 10;

        // Kept apart from the other numbers of the frame.
        constexpr std::uint64_t STREAM_LINES = 0x8c3e91b7d0a5264fULL;

        using Sides = std::unordered_map<int, std::vector<ShiningSide>>;  // by lamp

        // The k-th point of a lattice of the unit cube of 5 sides turned by `shift`: k steps of 1/g, 1/g^2, ..., 1/g^5
        // with g^6 = g + 1, in whole numbers modulo 2^32. The first n points lie evenly for every n.
        constexpr std::size_t SIDES = 5;
        using LinePoint = std::array<Real, SIDES>;
        LinePoint lattice_point(long k, const LinePoint& shift) {
            constexpr std::array<std::uint32_t, SIDES> STEP{3785032107u, 3335640777u, 2939605023u, 2590590015u,
                                                            2283013049u};
            constexpr Real SCALE = Real(1) / Real(4294967296);
            LinePoint p;
            for (std::size_t d = 0; d < SIDES; ++d) {
                const Real x = static_cast<Real>(static_cast<std::uint32_t>(k) * STEP[d]) * SCALE + shift[d];
                p[d] = x - std::floor(x);
            }
            return p;
        }

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // The share of a flux that a part is of the whole, a channel each.
        Colour part_of(Colour flux, Colour part, Colour whole) {
            const auto one = [](Real f, Real p, Real w) { return p > 0 ? f * (p / w) : Real(0); };
            return {one(flux.x, part.x, whole.x), one(flux.y, part.y, whole.y), one(flux.z, part.z, whole.z)};
        }

        // A piece as the lamps see it.
        struct FromPiece {
            const LitPiece* lit = nullptr;
            LitPlace place;
            // What a unit of light that arrives evenly on it is worth to the measurement, over its area too.
            Real worth = 0;
            Unserved none;
        };

        LitPlace place_of(const UnifiedCell& cell, const EntryPiece& piece, Vec3 outward) {
            const FaceGeometry& g = cell.geometry.faces[static_cast<std::size_t>(piece.face)];
            Vec2 sum{};
            Real whole = 0;
            for (const Polygon& p : piece.polygons) {
                for (std::size_t k = 1; k + 1 < p.size(); ++k) {
                    const Real twice = std::abs(cross(p[k] - p[0], p[k + 1] - p[0]));
                    sum = sum + (twice / 3) * (p[0] + p[k] + p[k + 1]);
                    whole += twice;
                }
            }
            return {cell.placement.to_world(g.point((1 / whole) * sum)), piece.area, outward};
        }

        std::vector<FromPiece> pieces_of(const Region& region, const StartFace& face) {
            const std::vector<Colour>& demand = region.demand.at(face.lit->face.cell).in;
            std::vector<FromPiece> pieces;
            pieces.reserve(face.lit->pieces.size());
            for (const LitPiece& lit : face.lit->pieces) {
                const auto p = static_cast<std::size_t>(lit.piece);
                const EntryPiece& piece = face.asset->entries.pieces[p];
                const EntryGroup& group = face.asset->entries.in_group[p];
                FromPiece& own = pieces.emplace_back();
                own.lit = &lit;
                own.place = place_of(*face.cell, piece, face.outward.m);
                own.none = {face.lit->face.cell, nullptr};
                bool field = false;
                for (int i = group.first; i < group.first + group.count; ++i) {
                    const Colour& w = demand.at(static_cast<std::size_t>(i));
                    own.worth += (w.x + w.y + w.z) / 3;
                    field = field || (!lit.near.empty() && in_the_field(region, *face.lit, {face.lit->face.cell, i}));
                }
                own.worth *= piece.area / static_cast<Real>(group.count);
                // The table of section 7: what an asked entry has of a near lamp is from its look and its own lines.
                if (face.lit->asked && !field) {
                    own.none.near = &lit.near;
                }
            }
            return pieces;
        }

        // The key of the numbers of a piece.
        std::uint64_t key_of(const StartFace& face, const FromPiece& piece) {
            return mix64((static_cast<std::uint64_t>(face.lit->face.cell) << 32) ^
                         static_cast<std::uint64_t>(piece.lit->piece));
        }

        // What the lamps met are worth at all pieces together (COVER). The middle piece stands for its face, but for
        // the lamps that are nearer to it than the face reaches from it: these every piece is asked about.
        Real worth_of_all(const std::vector<std::vector<FromPiece>>& faces, const MetTree& lamps, long* tested) {
            struct OfFace {
                Real worth = 0;
                long tested = 0;
            };
            std::vector<OfFace> of_face(faces.size());
            in_parallel(faces.size(), [&](std::size_t n) {
                const std::vector<FromPiece>& pieces = faces[n];
                OfFace& own = of_face[n];
                if (pieces.empty()) {
                    return;
                }
                const FromPiece& middle = pieces[pieces.size() / 2];
                Real all = 0, reach = 0;
                for (const FromPiece& p : pieces) {
                    all += p.worth;
                    reach = std::max(reach, length(p.place.x - middle.place.x));
                }
                const auto add = [&](const FromPiece& at, Real worth, const SourceIndex::Branch& lamp) {
                    if (!at.none.has(lamp.cell)) {
                        ++own.tested;
                        own.worth += worth * LampCover::size_of(lamp, at.place);
                    }
                };
                for (const int id : lamps.lamps()) {
                    const SourceIndex::Branch& lamp = lamps.branch(id);
                    if (LampCover::distance(lamp, middle.place.x) > reach) {
                        add(middle, all, lamp);
                        continue;
                    }
                    for (const FromPiece& p : pieces) {
                        add(p, p.worth, lamp);
                    }
                }
            });
            CompensatedSum sum;
            for (const OfFace& f : of_face) {
                sum.add(f.worth);
                *tested += f.tested;
            }
            return sum.value();
        }

        Real demand_of_all(const std::vector<StartFace>& faces) {
            CompensatedSum sum;
            for (const StartFace& f : faces) {
                sum.add(f.lit->demand);
            }
            return sum.value();
        }

        // The pieces of one face from `first` to `end`, and their lines, those of each up to `up_to`.
        struct Block {
            std::size_t face = 0, first = 0, end = 0;
            std::vector<LampLines> lines;
            std::vector<std::size_t> up_to;
            LampLedger lamps;
        };

        // Of the pieces of a block from `first` to `end` one of `parts` parts of the lines to every lamp, and what
        // these found.
        struct Task {
            const Block* block = nullptr;
            std::size_t first = 0, end = 0;
            long part = 0, parts = 1;
            std::vector<Connections::Laid> laid;
            long tested = 0, lines = 0, near_lines = 0;
        };

        // A block is one task; where a piece in it has more than LINES, each piece is by itself, in as many parts as it
        // takes.
        std::vector<Task> tasks_of(const std::vector<Block>& blocks) {
            std::vector<Task> tasks;
            const auto add = [&](const Block& b, std::size_t first, std::size_t end, long parts) {
                for (long part = 0; part < parts; ++part) {
                    Task& t = tasks.emplace_back();
                    t.block = &b;
                    t.first = first;
                    t.end = end;
                    t.part = part;
                    t.parts = parts;
                }
            };
            for (const Block& b : blocks) {
                std::vector<long> parts;
                for (std::size_t k = 0, line = 0; k < b.up_to.size(); ++k) {
                    long count = 0;
                    for (; line < b.up_to[k]; ++line) {
                        count += b.lines[line].count;
                    }
                    parts.push_back(1 + count / LINES);
                }
                if (std::all_of(parts.begin(), parts.end(), [](long n) { return n == 1; })) {
                    add(b, b.first, b.end, 1);
                    continue;
                }
                for (std::size_t k = 0; k < parts.size(); ++k) {
                    add(b, b.first + k, b.first + k + 1, parts[k]);
                }
            }
            return tasks;
        }

        // Cells marked from several threads.
        class Marks {
        public:
            explicit Marks(int cells) : marked_(static_cast<std::size_t>(cells)) {}
            void set(int cell) { marked_[static_cast<std::size_t>(cell)].store(1, std::memory_order_relaxed); }
            std::vector<int> cells() const {
                std::vector<int> all;
                for (std::size_t c = 0; c < marked_.size(); ++c) {
                    if (marked_[c].load(std::memory_order_relaxed) != 0) {
                        all.push_back(static_cast<int>(c));
                    }
                }
                return all;
            }

        private:
            std::vector<std::atomic<char>> marked_;
        };

        // The sides of these lamps.
        Sides sides_of(World& world, const std::vector<int>& lamps) {
            world.make_assets(lamps);
            std::vector<std::vector<ShiningSide>> found(lamps.size());
            in_parallel(lamps.size(),
                        [&](std::size_t k) { found[k] = shining_sides(world.cell(lamps[k]), world.asset(lamps[k])); });
            Sides sides;
            for (std::size_t k = 0; k < lamps.size(); ++k) {
                sides.emplace(lamps[k], std::move(found[k]));
            }
            return sides;
        }

        class LineMaker {
        public:
            LineMaker(World& world, const Region& region, const Sides& sides, const GazeCounts& counts)
                : world_(world), region_(region), sides_(sides), stream_(counts.stream), history_(counts.history),
                  taken_(world.carrier().count()), by_lines_(world.carrier().count()) {}

            // Follows the task's part of the lines of a piece and lays what they bring.
            void follow(const StartFace& face, const FromPiece& piece, const LampLines* first, const LampLines* end,
                        Task* out) {
                const EntryGroup& group = face.asset->entries.in_group[static_cast<std::size_t>(piece.lit->piece)];
                std::vector<OfEntry> found(static_cast<std::size_t>(group.count));
                const std::uint64_t own = key_of(face, piece);
                Aim aim;
                for (const LampLines* to = first; to != end; ++to) {
                    const long from = to->count * out->part / out->parts,
                               until = to->count * (out->part + 1) / out->parts;
                    if (from == until) {
                        continue;
                    }
                    const std::uint64_t pair = mix64(own ^ static_cast<std::uint64_t>(to->lamp));
                    LinePoint shift;
                    for (std::size_t d = 0; d < SIDES; ++d) {
                        shift[d] = keyed_uniform(stream_, STREAM_LINES, pair, d);
                    }
                    const Lamp lamp{to->lamp,
                                    world_.cell(to->lamp),
                                    world_.asset(to->lamp),
                                    sides_.at(to->lamp),
                                    piece.lit->near.count(to->lamp) > 0,
                                    static_cast<Real>(to->count) * to->chance};
                    out->lines += until - from;
                    out->near_lines += lamp.near ? until - from : 0;
                    for (long k = from; k < until; ++k) {
                        const Line line{LampCover::even_after(to->u, k), lattice_point(k, shift),
                                        mix64(pair) ^ static_cast<std::uint64_t>(k)};
                        follow(face, piece, lamp, line, &aim, group.first, &found, &out->tested);
                    }
                }
                for (int i = 0; i < group.count; ++i) {
                    const OfEntry& sums = found[static_cast<std::size_t>(i)];
                    if (sums.any) {
                        Connections::Laid& laid = out->laid.emplace_back();
                        laid.in = {face.lit->face.cell, group.first + i};
                        laid.flux = sums.flux.value();
                        for (std::size_t h = 0; history_ && h < SOLVED; ++h) {
                            laid.apart[h] = sums.apart[h].value();
                        }
                    }
                }
            }

            std::vector<int> taken() const { return taken_.cells(); }
            std::vector<int> by_lines() const { return by_lines_.cells(); }

        private:
            struct OfEntry {
                bool any = false;
                ColourSum flux;
                std::array<ColourSum, SOLVED> apart;
            };
            struct Lamp {
                int number;
                const UnifiedCell& cell;
                const Asset& asset;
                const std::vector<ShiningSide>& sides;
                bool near;
                Real divided;  // by what each of its lines is
            };
            // `on` chooses the side of the lamp's region and the triangle there, `at` the points on the piece and in
            // that triangle.
            struct Line {
                Real on;
                LinePoint at;
                std::uint64_t key;
            };
            // The sides of a lamp as the point of one line sees them; the memory is kept from line to line.
            struct Aim {
                Shares shares;
                std::vector<SeenPolygon> seen;
            };
            // The way to a point of a lamp: the flux a unit of area at x receives under radiance 1, over the density of
            // the point, which is on this face of its region.
            struct Way {
                Vec3 direction{};
                Real length = 0, light = 0;
                int face = -1;
                Vec2 st;
            };

            void follow(const StartFace& face, const FromPiece& piece, const Lamp& lamp, const Line& line, Aim* aim,
                        int first_entry, std::vector<OfEntry>* found, long* tested) {
                const StartPoint start = start_point(face, *piece.lit, line.at[0], {line.at[1], line.at[2]});
                const Way way = to_side(lamp, face.outward.m, start.x, line.on, {line.at[3], line.at[4]}, aim);
                if (!(way.light > 0)) {
                    return;
                }
                // Along a dark way only a lamp whose own lines bring its light is looked for: it has to be found.
                const int from = entry_of(lamp, way);
                const auto j = static_cast<std::size_t>(from);
                const bool dark = from < 0 || !(largest(lamp.asset.emitted_out[j]) > 0);
                if (dark && !lamp.asset.emits_by_lines) {
                    return;
                }
                Port in;
                const LineSegment segment = leaving(face, start, way.direction, way.length, &in);
                if (lamp.near && !brings_near(face, in, start.x, way.direction, lamp.number, line.key)) {
                    return;
                }
                ++*tested;
                const Colour passes = segment_transmittance(
                    world_.carrier(), in.cell, segment, start.x + way.length * way.direction, lamp.number, line.key);
                if (!(largest(passes) > 0)) {
                    return;
                }
                // (What such a lamp's cell scatters is in its emission all the same.)
                if (lamp.asset.emits_by_lines) {
                    by_lines_.set(lamp.number);
                }
                if (dark) {
                    return;
                }
                const Colour radiance = (1 / lamp.asset.entries.out_measure[j]) * lamp.asset.emitted_out[j];
                const Colour flux = (start.area * way.light / lamp.divided) * (passes * radiance);
                if (!(largest(flux) > 0)) {
                    return;
                }
                taken_.set(lamp.number);
                OfEntry& to = (*found)[static_cast<std::size_t>(in.entry - first_entry)];
                to.any = true;
                to.flux.add(flux);
                for (std::size_t h = 0; history_ && h < SOLVED; ++h) {
                    const std::vector<Colour>& parts = lamp.asset.emitted_apart[h];
                    if (!parts.empty()) {
                        to.apart[h].add(part_of(flux, parts[j], lamp.asset.emitted_out[j]));
                    }
                }
            }

            // A side by its solid angle from x times its radiance, and there evenly by solid angle. So one line brings
            // no more than the lamp can send, however near it is.
            static Way to_side(const Lamp& lamp, Vec3 outward, Vec3 x, Real on, Vec2 u, Aim* aim) {
                const Vec3 at = lamp.cell.placement.to_local(x);
                aim->shares.clear();
                aim->seen.resize(std::max(aim->seen.size(), lamp.sides.size()));
                for (std::size_t k = 0; k < lamp.sides.size(); ++k) {
                    const ShiningSide& side = lamp.sides[k];
                    aim->seen[k].look_at(lamp.cell.geometry.faces[static_cast<std::size_t>(side.face)], side.polygon,
                                         at);
                    aim->shares.add(static_cast<int>(k), side.radiance * aim->seen[k].solid_angle());
                }
                Way way;
                if (!(aim->shares.whole() > 0)) {
                    return way;
                }
                Real of_this = 0, within = 0;
                const auto k = static_cast<std::size_t>(aim->shares.at(on, &of_this, &within));
                way.face = lamp.sides[k].face;
                way.st = aim->seen[k].at(within, u);
                const FaceGeometry& face = lamp.cell.geometry.faces[static_cast<std::size_t>(way.face)];
                const Vec3 to = lamp.cell.placement.to_world(face.point(way.st)) - x;
                way.length = length(to);
                way.direction = (1 / way.length) * to;
                way.light = std::max<Real>(0, dot(way.direction, outward)) * aim->seen[k].solid_angle() / of_this;
                return way;
            }

            // The out-entry of the lamp that sends along the way; -1 where no piece holds the point.
            int entry_of(const Lamp& lamp, const Way& way) const {
                const int piece = world_.pieces_by_place(lamp.number).at(way.face, way.st);
                if (piece < 0) {
                    return -1;
                }
                const FaceGeometry& g = lamp.cell.geometry.faces[static_cast<std::size_t>(way.face)];
                const int square = face_square_of(g.frame(), lamp.cell.placement.to_local_direction(-way.direction),
                                                  lamp.cell.geometry.K);
                return lamp.asset.entries.out_group[static_cast<std::size_t>(piece)].first + square;
            }

            // Whether a connection brings the light of a near lamp along this way (the table of section 7): where
            // another region is met before it.
            bool brings_near(const StartFace& face, Port in, Vec3 x, Vec3 d, int lamp, std::uint64_t key) const {
                const int met = first_met(world_, face, x, d, key);
                // (What a cell passes on in the field is without the straight light of lamps: CellSource::onward.)
                return met >= 0 && met != lamp && (!face.lit->asked || in_the_field(region_, *face.lit, in));
            }

            World& world_;
            const Region& region_;
            const Sides& sides_;
            const std::uint64_t stream_;
            const bool history_;
            Marks taken_, by_lines_;
        };

    }  // namespace

    Connections connect_lamps(World& world, const Region& region, const std::vector<StartFace>& faces,
                              const std::set<int>& met, const GazeCounts& counts, Real line_worth) {
        Connections out;
        const MetTree lamps(world.source_index(), met);
        if (lamps.root() < 0) {
            out.lamps.line_worth = line_worth;
            return out;
        }
        std::vector<std::vector<FromPiece>> pieces(faces.size());
        in_parallel(faces.size(), [&](std::size_t n) { pieces[n] = pieces_of(region, faces[n]); });
        const LampCover cover(lamps);
        Real worth = line_worth;
        if (!(worth > 0)) {
            const Real all = worth_of_all(pieces, lamps, &out.lamps.tested);
            worth = all > 0 ? all * counts.source_price / demand_of_all(faces) : Real(0);
        }
        out.lamps.line_worth = worth;
        if (!(worth > 0)) {
            return out;
        }
        std::vector<Block> blocks;
        for (std::size_t n = 0; n < faces.size(); ++n) {
            for (std::size_t k = 0; k < pieces[n].size(); k += PIECES) {
                Block& b = blocks.emplace_back();
                b.face = n;
                b.first = k;
                b.end = std::min(k + PIECES, pieces[n].size());
            }
        }
        Marks reached(world.carrier().count());
        in_parallel(blocks.size(), [&](std::size_t n) {
            Block& b = blocks[n];
            for (std::size_t k = b.first; k < b.end; ++k) {
                const FromPiece& p = pieces[b.face][k];
                cover.lines(p.place, p.none, p.worth, worth, counts.stream, key_of(faces[b.face], p), &b.lines,
                            &b.lamps);
                b.up_to.push_back(b.lines.size());
            }
            for (const LampLines& to : b.lines) {
                reached.set(to.lamp);
            }
        });
        const Sides sides = sides_of(world, reached.cells());
        LineMaker maker(world, region, sides, counts);
        std::vector<Task> tasks = tasks_of(blocks);
        in_parallel(tasks.size(), [&](std::size_t n) {
            Task& t = tasks[n];
            const Block& b = *t.block;
            for (std::size_t k = t.first; k < t.end; ++k) {
                const std::size_t at = k - b.first;
                maker.follow(faces[b.face], pieces[b.face][k], b.lines.data() + (at > 0 ? b.up_to[at - 1] : 0),
                             b.lines.data() + b.up_to[at], &t);
            }
        });
        for (const Block& b : blocks) {
            out.lamps.add(b.lamps);
        }
        std::size_t count = 0;
        for (const Task& t : tasks) {
            count += t.laid.size();
        }
        out.laid.reserve(count);
        for (const Task& t : tasks) {
            out.laid.insert(out.laid.end(), t.laid.begin(), t.laid.end());
            out.tested += t.tested;
            out.lamps.lines += t.lines;
            out.lamps.near_lines += t.near_lines;
        }
        for (const int c : maker.taken()) {
            out.taken.insert(c);
        }
        for (const int c : maker.by_lines()) {
            out.by_lines.insert(c);
        }
        return out;
    }

}  // namespace bolt::gaze
