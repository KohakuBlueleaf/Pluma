#include "connections.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/core/sum.hpp"
#include "bolt/geometry/polygon.hpp"
#include "../in_parallel.hpp"
#include "seen_polygon.hpp"

namespace bolt::gaze {

    namespace {

        enum Draw : std::uint64_t {
            DRAW_TRIANGLE = 1,
            DRAW_PLACE_U,
            DRAW_PLACE_V,
            DRAW_SOURCE,
            DRAW_LAMP_SIDE,
            DRAW_LAMP_TRIANGLE,
            DRAW_LAMP_U,
            DRAW_LAMP_V
        };
        // The most draws of a face that are summed apart, by one thread.
        constexpr long BLOCK = 1 << 10;
        // Kept apart from the other numbers of the frame.
        constexpr std::uint64_t STREAM_CONNECTIONS = 0x5bf03635d1e2f7a9ULL;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // Parts with a share each, one of them drawn by a number.
        class Shares {
        public:
            void add(int part, Real share) {
                if (share > 0) {
                    parts_.push_back(part);
                    up_to_.push_back(whole() + share);
                }
            }
            Real whole() const { return up_to_.empty() ? Real(0) : up_to_.back(); }
            // The part that holds the share u of the whole, and its probability.
            int at(Real u, Real* probability) const {
                const auto found = std::upper_bound(up_to_.begin(), up_to_.end(), u * whole());
                const auto k = std::min(static_cast<std::size_t>(found - up_to_.begin()), up_to_.size() - 1);
                *probability = (up_to_[k] - (k > 0 ? up_to_[k - 1] : Real(0))) / whole();
                return parts_[k];
            }

        private:
            std::vector<int> parts_;
            std::vector<Real> up_to_;
        };

        // The fraction of k times the golden ratio, from a start given by its bits: in whole numbers, for the product
        // has no fraction left in a Real where k is large.
        Real golden_fraction(std::uint64_t k, std::uint64_t start) {
            constexpr std::uint64_t GOLDEN = 0x9e3779b97f4a7c15ULL;
            constexpr int DIGITS = std::numeric_limits<Real>::digits;
            return std::ldexp(static_cast<Real>((k * GOLDEN + start) >> (64 - DIGITS)), -DIGITS);
        }

        // The flux one connection found, on the in-entry that holds its point and direction.
        struct Connected {
            Port in;
            int source = -1;
            Colour flux{};
            std::array<Colour, SOLVED> apart{};  // with GazeCounts::history
            bool tested = false;                 // a segment was followed
            bool by_lines = false;               // the source drawn is one whose own lines bring what it sends
            bool sky = false;
        };

        // The share of a flux that a part is of the whole, a channel each.
        Colour part_of(Colour flux, Colour part, Colour whole) {
            const auto one = [](Real f, Real p, Real w) { return p > 0 ? f * (p / w) : Real(0); };
            return {one(flux.x, part.x, whole.x), one(flux.y, part.y, whole.y), one(flux.z, part.z, whole.z)};
        }

        // A sum of many colours, without loss.
        struct ColourSum {
            CompensatedSum x, y, z;
            void add(Colour c) {
                x.add(c.x);
                y.add(c.y);
                z.add(c.z);
            }
            void add(const ColourSum& s) {
                x.add(s.x);
                y.add(s.y);
                z.add(s.z);
            }
            Colour value() const { return {x.value(), y.value(), z.value()}; }
        };

        // The draws of one face from `first` to `end`, and what they found.
        struct Block {
            std::size_t face = 0;
            long first = 0, end = 0;
            // By in-entry: the flux, and with GazeCounts::history the same by its history.
            std::map<int, ColourSum> flux;
            std::map<int, std::array<ColourSum, SOLVED>> apart;
            std::map<int, ColourSum> sky;
            std::set<int> taken, by_lines;
            long tested = 0;
        };

        // A point of a piece, uniform in its area: a triangle of its polygons by the number t.
        Vec2 point_of(const EntryPiece& piece, Real t, Vec2 u) {
            Real whole = 0;
            for (const Polygon& p : piece.polygons) {
                whole += area(p);
            }
            Real left = t * whole;
            Vec2 a, b, c;
            for (const Polygon& p : piece.polygons) {
                for (std::size_t k = 1; k + 1 < p.size(); ++k) {
                    a = p[0];
                    b = p[k];
                    c = p[k + 1];
                    const Real size = std::abs(cross(b - a, c - a)) / 2;
                    if (left < size) {
                        const Real s = std::sqrt(u.x);
                        return (1 - s) * a + (s * (1 - u.y)) * b + (s * u.y) * c;
                    }
                    left -= size;
                }
            }
            return (Real(1) / 3) * (a + b + c);
        }

        // A piece of a lamp's cell that sends its emission, with its mean radiance (the largest channel).
        struct LampPiece {
            int piece = -1;
            Real radiance = 0;
        };

        std::vector<LampPiece> lamp_of(const Asset& asset) {
            std::vector<LampPiece> pieces;
            for (std::size_t p = 0; p < asset.entries.pieces.size(); ++p) {
                const EntryGroup& group = asset.entries.out_group[p];
                Colour flux{};
                Real measure = 0;
                for (int j = group.first; j < group.first + group.count; ++j) {
                    flux = flux + asset.emitted_out[static_cast<std::size_t>(j)];
                    measure += asset.entries.out_measure[static_cast<std::size_t>(j)];
                }
                if (largest(flux) > 0) {
                    pieces.push_back({static_cast<int>(p), largest(flux) / measure});
                }
            }
            return pieces;
        }

        // The face the draws start from.
        struct From {
            const LitFace* lit = nullptr;
            const Asset* asset = nullptr;
            Vec3 centre{};
            Real reach = 0;
            Frame outward;  // world
            Shares pieces;
            // The lamps that the face sees and that connections can bring to it, by bound and by the demand
            // of the pieces they are not near to; and by lamp the whole probability of a draw, by either half.
            Shares seen;
            std::map<int, Real> chance;
        };

        From from_face(World& world, const LitFace& lit) {
            From from;
            from.lit = &lit;
            from.asset = &world.asset(lit.face.cell);
            const UnifiedCell& cell = world.cell(lit.face.cell);
            const FaceGeometry& g = cell.geometry.faces[static_cast<std::size_t>(lit.face.face)];
            const Frame f = g.frame();
            from.outward = {cell.placement.to_world_direction(f.t1), cell.placement.to_world_direction(f.t2),
                            cell.placement.to_world_direction(f.m)};
            const Real part = 1 / static_cast<Real>(g.polygon.size());
            for (const Vec2& st : g.polygon) {
                from.centre = from.centre + part * cell.placement.to_world(g.point(st));
            }
            for (const Vec2& st : g.polygon) {
                from.reach = std::max(from.reach, length(cell.placement.to_world(g.point(st)) - from.centre));
            }
            // Half by demand and half by area: the demand is what a few beams found, and a piece that they
            // hardly met must not leave its light to one draw.
            Real demand = 0, all = 0;
            const auto area_of = [&](const LitPiece& piece) {
                return from.asset->entries.pieces[static_cast<std::size_t>(piece.piece)].area;
            };
            for (const LitPiece& piece : lit.pieces) {
                demand += piece.demand;
                all += area_of(piece);
            }
            for (std::size_t k = 0; k < lit.pieces.size(); ++k) {
                from.pieces.add(static_cast<int>(k), lit.pieces[k].demand / demand + area_of(lit.pieces[k]) / all);
            }
            std::map<int, Real> shares;
            for (const int lamp : lit.seen) {
                Real demand = 0;
                for (const LitPiece& piece : lit.pieces) {
                    demand += lit.asked && piece.near.count(lamp) > 0 ? Real(0) : piece.demand;
                }
                const World::SourceDrawn at = world.chance_of(from.centre, from.reach, from.outward.m, lamp);
                const Real share = demand * at.bound;
                if (lamp != lit.face.cell && share > 0) {
                    from.seen.add(lamp, share);
                    from.chance[lamp] = at.probability;
                    shares[lamp] = share;
                }
            }
            for (auto& [lamp, chance] : from.chance) {
                chance = (chance + shares[lamp] / from.seen.whole()) / 2;
            }
            return from;
        }

        class Connector {
        public:
            Connector(World& world, const Region& region, const std::vector<From>& faces, const GazeCounts& counts)
                : world_(world), region_(region), stream_(counts.stream), history_(counts.history) {
                for (const From& from : faces) {
                    for (const auto& [lamp, chance] : from.chance) {
                        if (world.cell(lamp).geometry.has_region() && lamps_.count(lamp) == 0) {
                            lamps_.emplace(lamp, lamp_of(world.asset(lamp)));
                        }
                    }
                }
            }

            // The k-th of `draws` draws of a face.
            Connected draw(const From& from, std::uint64_t face, long k, long draws) const {
                const std::uint64_t key = mix64(face) ^ static_cast<std::uint64_t>(k);
                const auto number = [&](Draw what) { return keyed_uniform(stream_, STREAM_CONNECTIONS, key, what); };
                Connected out;
                const Real in_order = (static_cast<Real>(k) + number(DRAW_SOURCE)) / static_cast<Real>(draws);
                Real probability = 0;
                const int lamp = draw_lamp(from, in_order, &probability);
                if (lamp < 0) {
                    return out;
                }
                const UnifiedCell& source = world_.cell(lamp);
                const bool sky = !source.geometry.has_region();
                if (lamp == from.lit->face.cell) {
                    return out;
                }
                // A lamp that the face sees is drawn by its emission; of any other nothing is made before the
                // way to it is known to be free.
                const bool seen = from.chance.count(lamp) > 0;
                // (What such a lamp's cell scatters is in its emission all the same.)
                out.by_lines = seen && world_.asset(lamp).emits_by_lines;
                out.source = lamp;
                out.sky = sky;
                // The sources by a regular lattice of the draws; the pieces by the additive recurrence of the
                // golden ratio, which spreads any stretch of the draws evenly, from one offset a face.
                const Real place = golden_fraction(static_cast<std::uint64_t>(k),
                                                   mix64(mix64(face) ^ mix64(stream_ ^ STREAM_CONNECTIONS)));
                Real of_piece = 0;
                const LitPiece& lit = from.lit->pieces[static_cast<std::size_t>(from.pieces.at(place, &of_piece))];
                const int p = lit.piece;
                const UnifiedCell& cell = world_.cell(from.lit->face.cell);
                const EntryPiece& piece = from.asset->entries.pieces[static_cast<std::size_t>(p)];
                const FaceGeometry& g = cell.geometry.faces[static_cast<std::size_t>(piece.face)];
                const Vec2 st = point_of(piece, number(DRAW_TRIANGLE), {number(DRAW_PLACE_U), number(DRAW_PLACE_V)});
                const Vec3 x = cell.placement.to_world(g.point(st));

                Way way = sky    ? to_sky(source, x, from.outward, number)
                          : seen ? to_pieces(source, lamp, from, x, number)
                                 : to_faces(source, from, x, number);
                if (!(largest(way.light) > 0)) {
                    return out;
                }
                LineSegment leaving;
                leaving.origin = g.point(st);
                leaving.direction = cell.placement.to_local_direction(way.direction);
                leaving.length = way.length;
                leaving.face = piece.face;
                leaving.st = st;
                const int square = face_square_of(g.frame(), -leaving.direction, cell.geometry.K);
                out.in = {from.lit->face.cell,
                          from.asset->entries.in_group[static_cast<std::size_t>(p)].first + square};
                if (sky ? !brings_sky(*from.lit, out.in, x, way.direction, key)
                        : !brings(*from.lit, lit, out.in, x, way.direction, lamp, key)) {
                    return out;
                }
                out.tested = true;
                const Colour passes = segment_transmittance(world_.carrier(), out.in.cell, leaving,
                                                            x + way.length * way.direction, lamp, key);
                if (!(largest(passes) > 0)) {
                    return out;
                }
                if (!sky && !seen) {
                    const Asset& asset = world_.asset(lamp);
                    out.by_lines = asset.emits_by_lines;
                    way.out = entry_at(source, asset, way.face, way.st, -way.direction);
                    way.light = way.light * radiance_of(asset, way.out);
                }
                out.flux = (piece.area / (of_piece * probability * static_cast<Real>(draws))) * (passes * way.light);
                if (history_ && sky) {
                    out.apart[DIRECT] = out.flux;
                } else if (history_ && way.out >= 0) {
                    const Asset& asset = world_.asset(lamp);
                    const Colour whole = asset.emitted_out[static_cast<std::size_t>(way.out)];
                    for (std::size_t h = 0; h < SOLVED; ++h) {
                        const std::vector<Colour>& parts = asset.emitted_apart[h];
                        out.apart[h] = parts.empty()
                                           ? Colour{}
                                           : part_of(out.flux, parts[static_cast<std::size_t>(way.out)], whole);
                    }
                }
                return out;
            }

        private:
            // The way to a point of a source: the flux a unit of area at x receives, over the density of
            // the draw.
            struct Way {
                Vec3 direction{};
                Real length = 0;
                Colour light{};
                // Of a lamp: the point is on this face of its region. The radiance is in `light` where the piece is
                // known, not where it is -1.
                int face = -1, piece = -1;
                Vec2 st;
                // The out-entry whose radiance is in `light`.
                int out = -1;
            };

            // Half of the draws go to the lamps the face sees, half to the index, which can draw every lamp but
            // knows nothing of walls (docs/gaze.md 7). `probability`: of the lamp, by either way; -1: none.
            int draw_lamp(const From& from, Real u, Real* probability) const {
                const Real half = from.seen.whole() > 0 ? Real(0.5) : Real(0);
                int lamp = -1;
                if (u < half) {
                    lamp = from.seen.at(u / half, probability);
                } else {
                    World::SourceDrawn drawn;
                    const Real rest = std::min<Real>((u - half) / (1 - half), 1);
                    if (!world_.draw_source(from.centre, from.reach, from.outward.m, rest, &drawn)) {
                        return -1;
                    }
                    lamp = drawn.source.cell;
                    *probability = (1 - half) * drawn.probability;
                }
                const auto seen = from.chance.find(lamp);
                *probability = seen != from.chance.end() ? seen->second : *probability;
                return *probability > 0 ? lamp : -1;
            }

            // A polygon of a lamp's region that may be drawn, and the piece it is of (-1: a whole face).
            struct Shown {
                const FaceGeometry* face;
                const Polygon* polygon;
                int piece;
            };

            // The way to a point of the faces of a lamp's region that look at x, evenly by the solid angle they have
            // from x.
            template <typename Number>
            Way to_faces(const UnifiedCell& lamp, const From& from, Vec3 x, const Number& number) const {
                const Vec3 at = lamp.placement.to_local(x);
                std::vector<Shown> shown;
                Shares shares;
                for (const FaceGeometry& face : lamp.geometry.faces) {
                    shares.add(static_cast<int>(shown.size()), solid_angle_of(face, face.polygon, at));
                    shown.push_back({&face, &face.polygon, -1});
                }
                return to_shown(lamp, shown, shares, from, x, number);
            }

            // The way to a point of the pieces that send a lamp's emission, by their solid angle from x times their
            // radiance: so one draw brings no more than the lamp can send, however near it is.
            template <typename Number>
            Way to_pieces(const UnifiedCell& lamp, int source, const From& from, Vec3 x, const Number& number) const {
                const Asset& asset = world_.asset(source);
                const Vec3 at = lamp.placement.to_local(x);
                std::vector<Shown> shown;
                Shares shares;
                for (const LampPiece& lit : lamps_.at(source)) {
                    const EntryPiece& piece = asset.entries.pieces[static_cast<std::size_t>(lit.piece)];
                    const FaceGeometry& face = lamp.geometry.faces[static_cast<std::size_t>(piece.face)];
                    for (const Polygon& polygon : piece.polygons) {
                        shares.add(static_cast<int>(shown.size()), lit.radiance * solid_angle_of(face, polygon, at));
                        shown.push_back({&face, &polygon, lit.piece});
                    }
                }
                Way way = to_shown(lamp, shown, shares, from, x, number);
                if (way.face >= 0) {
                    way.out = entry_of(lamp, asset, way.face, way.piece, -way.direction);
                    way.light = way.light * radiance_of(asset, way.out);
                }
                return way;
            }

            template <typename Number>
            Way to_shown(const UnifiedCell& lamp, const std::vector<Shown>& shown, const Shares& shares,
                         const From& from, Vec3 x, const Number& number) const {
                Way way;
                if (!(shares.whole() > 0)) {
                    return way;
                }
                Real of_this = 0;
                const Shown& drawn = shown[static_cast<std::size_t>(shares.at(number(DRAW_LAMP_SIDE), &of_this))];
                const SeenPolygon polygon(*drawn.face, *drawn.polygon, lamp.placement.to_local(x));
                way.face = static_cast<int>(drawn.face - lamp.geometry.faces.data());
                way.piece = drawn.piece;
                way.st = polygon.at(number(DRAW_LAMP_TRIANGLE), {number(DRAW_LAMP_U), number(DRAW_LAMP_V)});
                const Vec3 to = lamp.placement.to_world(drawn.face->point(way.st)) - x;
                way.length = length(to);
                way.direction = (1 / way.length) * to;
                const Real light =
                    std::max<Real>(0, dot(way.direction, from.outward.m)) * polygon.solid_angle() / of_this;
                way.light = {light, light, light};
                return way;
            }

            // The out-entry that holds a point of a face and a direction of the world; -1 where no piece does.
            static int entry_at(const UnifiedCell& cell, const Asset& asset, int face, Vec2 st, Vec3 d) {
                for (std::size_t p = 0; p < asset.entries.pieces.size(); ++p) {
                    const EntryPiece& piece = asset.entries.pieces[p];
                    if (piece.face == face &&
                        std::any_of(piece.polygons.begin(), piece.polygons.end(),
                                    [&](const Polygon& polygon) { return holds_half_open(polygon, st); })) {
                        return entry_of(cell, asset, face, static_cast<int>(p), d);
                    }
                }
                return -1;
            }

            template <typename Number>
            Way to_sky(const UnifiedCell& source, Vec3 x, const Frame& outward, const Number& number) const {
                const SourceBounds& b = source.source.bounds;
                Way way;
                way.length = length(b.box_hi - b.box_lo) + length(source.placement.to_local(x) - b.box_lo);
                const Vec2 u{number(DRAW_LAMP_U), number(DRAW_LAMP_V)};
                if (source.source.toward_broad) {
                    const SourceToward t = source.source.toward_broad(source.placement.to_local(x), u);
                    const Vec3 to = source.placement.to_world(t.point) - x;
                    way.direction = (1 / length(to)) * to;
                    const Real cosine = dot(way.direction, outward.m);
                    if (t.density > 0 && cosine > 0) {
                        way.light = (cosine / t.density) * t.radiance;
                    }
                    return way;
                }
                // By the cosine: the radiance times pi.
                way.direction = square_direction(outward, u);
                way.light = PI * world_.sky(way.direction);
                return way;
            }

            static int entry_of(const UnifiedCell& cell, const Asset& asset, int face, int piece, Vec3 d) {
                const FaceGeometry& g = cell.geometry.faces[static_cast<std::size_t>(face)];
                const int square = face_square_of(g.frame(), cell.placement.to_local_direction(d), cell.geometry.K);
                return asset.entries.out_group[static_cast<std::size_t>(piece)].first + square;
            }

            // The radiance of a lamp's emission that leaves by an out-entry: the mean of the entry.
            static Colour radiance_of(const Asset& asset, int out) {
                if (out < 0) {
                    return {};
                }
                const auto j = static_cast<std::size_t>(out);
                return (1 / asset.entries.out_measure[j]) * asset.emitted_out[j];
            }

            // Whether a connection brings the light of a lamp to the entry along this way (the table of
            // section 7), by whether the lamp is near the piece and another region is met before it.
            bool brings(const LitFace& face, const LitPiece& piece, Port in, Vec3 x, Vec3 d, int lamp,
                        std::uint64_t key) const {
                const int met = first_met(face, in, x, d, key), first = met >= 0 ? met : lamp;
                const bool near = piece.near.count(lamp) > 0;
                if (first == lamp) {
                    return !near;
                }
                // (What a cell passes on in the field is without the straight light of lamps: CellSource::onward.)
                if (in_the_field(face, in)) {
                    return true;
                }
                return !face.asked || !near;
            }
            // The same of the sky: an asked entry has what it sees of it by its look, and what comes through a cell by
            // its lines, or in the field from a cell that is in the solve.
            bool brings_sky(const LitFace& face, Port in, Vec3 x, Vec3 d, std::uint64_t key) const {
                if (!in_the_field(face, in)) {
                    return !face.asked;
                }
                const int first = first_met(face, in, x, d, key);
                return first >= 0 && region_.joined.count(first) == 0;
            }
            // Whether the entry was asked and takes what comes through a cell in the field.
            bool in_the_field(const LitFace& face, Port in) const {
                const Relation* const relation = face.asked ? region_.relation_of(in) : nullptr;
                return relation != nullptr && relation->by == Through::FIELD;
            }
            // The cell whose region the way meets first; -1: none.
            int first_met(const LitFace& face, Port in, Vec3 x, Vec3 d, std::uint64_t key) const {
                const Across across = world_.carrier().across(in.cell, face.face.face, x, key);
                CarrierHit hit;
                return across.cell >= 0                                          ? across.cell
                       : world_.carrier().first_region(x, d, in.cell, key, &hit) ? hit.cell
                                                                                 : -1;
            }

            World& world_;
            const Region& region_;
            const std::uint64_t stream_;
            const bool history_;
            // The lamps that a face sees.
            std::map<int, std::vector<LampPiece>> lamps_;
        };

    }  // namespace

    Connections connect(World& world, const Region& region, const NearLamps& lamps, const GazeCounts& counts) {
        if (!(counts.source_price > 0)) {
            throw std::invalid_argument("gaze: a connection needs a price above 0");
        }
        std::vector<From> from;
        std::vector<long> draws;
        std::vector<Block> blocks;
        for (const LitFace& lit : lamps.faces()) {
            from.push_back(from_face(world, lit));
            draws.push_back(static_cast<long>(std::ceil(lit.demand / counts.source_price)));
            for (long k = 0; k < draws.back(); k += BLOCK) {
                blocks.push_back({from.size() - 1, k, std::min(k + BLOCK, draws.back()), {}, {}, {}, {}, {}, 0});
            }
        }
        const Connector connector(world, region, from, counts);
        world.in_parallel(blocks.size(), [&](std::size_t n) {
            Block b = blocks[n];
            const Face face = from[b.face].lit->face;
            const std::uint64_t name =
                (static_cast<std::uint64_t>(face.cell) << 32) ^ static_cast<std::uint64_t>(face.face);
            for (long k = b.first; k < b.end; ++k) {
                const Connected c = connector.draw(from[b.face], name, k, draws[b.face]);
                b.tested += c.tested ? 1 : 0;
                if (c.by_lines) {
                    b.by_lines.insert(c.source);
                }
                if (largest(c.flux) > 0) {
                    b.flux[c.in.entry].add(c.flux);
                    if (c.sky) {
                        b.sky[c.in.entry].add(c.flux);
                    }
                    for (std::size_t h = 0; counts.history && h < SOLVED; ++h) {
                        b.apart[c.in.entry][h].add(c.apart[h]);
                    }
                    b.taken.insert(c.source);
                }
            }
            blocks[n] = std::move(b);
        });
        // The blocks of a face come one after the other: a task adds up those of one face, in their order.
        std::vector<std::size_t> first(from.size() + 1, blocks.size());
        for (std::size_t n = blocks.size(); n-- > 0;) {
            first[blocks[n].face] = n;
        }
        for (std::size_t face = from.size(); face-- > 0;) {
            first[face] = std::min(first[face], first[face + 1]);
        }
        std::vector<Connections> of_face(from.size());
        in_parallel(from.size(), [&](std::size_t face) {
            Connections& out = of_face[face];
            std::map<int, ColourSum> flux, sky;
            std::map<int, std::array<ColourSum, SOLVED>> apart;
            for (std::size_t n = first[face]; n < first[face + 1]; ++n) {
                for (const auto& [entry, sum] : blocks[n].flux) {
                    flux[entry].add(sum);
                }
                for (const auto& [entry, sum] : blocks[n].sky) {
                    sky[entry].add(sum);
                }
                for (const auto& [entry, sums] : blocks[n].apart) {
                    for (std::size_t h = 0; h < SOLVED; ++h) {
                        apart[entry][h].add(sums[h]);
                    }
                }
                out.taken.insert(blocks[n].taken.begin(), blocks[n].taken.end());
                out.by_lines.insert(blocks[n].by_lines.begin(), blocks[n].by_lines.end());
                out.tested += blocks[n].tested;
            }
            for (const auto& [entry, sum] : flux) {
                const auto of_sky = sky.find(entry);
                out.laid.push_back({{from[face].lit->face.cell, entry},
                                    sum.value(),
                                    {},
                                    of_sky == sky.end() ? Colour{} : of_sky->second.value()});
                for (std::size_t h = 0; counts.history && h < SOLVED; ++h) {
                    out.laid.back().apart[h] = apart[entry][h].value();
                }
            }
        });
        Connections out;
        for (const Connections& found : of_face) {
            out.laid.insert(out.laid.end(), found.laid.begin(), found.laid.end());
            out.taken.insert(found.taken.begin(), found.taken.end());
            out.by_lines.insert(found.by_lines.begin(), found.by_lines.end());
            out.tested += found.tested;
        }
        return out;
    }

}  // namespace bolt::gaze
