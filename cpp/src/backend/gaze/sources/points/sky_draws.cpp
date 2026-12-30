#include "sky_draws.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "shares.hpp"
#include "../../in_parallel.hpp"
#include "../../../read/line_keys.hpp"

namespace bolt::gaze {

    namespace {

        // What a number of a draw decides.
        enum Draw : std::uint64_t {
            DRAW_TRIANGLE = 1,
            DRAW_PLACE_U,
            DRAW_PLACE_V,
            DRAW_SHIFT_PIECE = 5,  // of a face: where its sequence of pieces begins
            DRAW_SKY_U = 8,
            DRAW_SKY_V
        };
        // The most draws of a face that are summed apart, by one thread.
        constexpr long BLOCK = 1 << 10;
        // Kept apart from the other numbers of the frame.
        constexpr std::uint64_t STREAM_CONNECTIONS = 0x5bf03635d1e2f7a9ULL;

        // The way to a place of the sky: the flux a unit of area at x receives, over the density of the direction.
        struct Way {
            Vec3 direction{};
            Real length = 0;
            Colour light{};
        };

        Way to_sky(const World& world, const UnifiedCell& source, Vec3 x, const Frame& outward, Vec2 u) {
            const SourceBounds& b = source.source.bounds;
            Way way;
            way.length = length(b.box_hi - b.box_lo) + length(source.placement.to_local(x) - b.box_lo);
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
            way.light = PI * world.sky(way.direction);
            return way;
        }

        // Whether connections bring the sky to the entry along this way: an asked entry has what it sees of it by its
        // look, and what comes through a cell by its lines, or in the field from a cell that is in the solve.
        bool brings_sky(const World& world, const Region& region, const StartFace& face, Port in, Vec3 x, Vec3 d,
                        std::uint64_t key) {
            if (!in_the_field(region, *face.lit, in)) {
                return !face.lit->asked;
            }
            const int first = first_met(world, face, x, d, key);
            return first >= 0 && region.joined.count(first) == 0;
        }

        // The draws of one face from `first` to `end`, and the flux they found by in-entry.
        struct Block {
            std::size_t face = 0;
            long first = 0, end = 0;
            std::map<int, ColourSum> flux;
            long tested = 0;
            bool found = false;
        };

    }  // namespace

    Connections connect_sky(World& world, const Region& region, const std::vector<StartFace>& faces,
                            const GazeCounts& counts) {
        Connections out;
        for (const int sky : world.skies()) {
            const UnifiedCell& source = world.cell(sky);
            std::vector<Shares> pieces(faces.size());
            std::vector<long> draws;
            std::vector<Block> blocks;
            for (std::size_t n = 0; n < faces.size(); ++n) {
                // By area and never by the demand: it moves with the camera, and would move draws from piece to piece
                // with it.
                const LitFace& lit = *faces[n].lit;
                for (std::size_t k = 0; k < lit.pieces.size(); ++k) {
                    pieces[n].add(static_cast<int>(k),
                                  faces[n].asset->entries.pieces[static_cast<std::size_t>(lit.pieces[k].piece)].area);
                }
                draws.push_back(static_cast<long>(std::ceil(lit.demand / counts.source_price)));
                for (long k = 0; k < draws.back(); k += BLOCK) {
                    blocks.push_back({n, k, std::min(k + BLOCK, draws.back()), {}, 0, false});
                }
            }
            world.in_parallel(blocks.size(), [&](std::size_t n) {
                Block b{blocks[n].face, blocks[n].first, blocks[n].end, {}, 0, false};
                const StartFace& face = faces[b.face];
                const std::uint64_t name = mix64((static_cast<std::uint64_t>(face.lit->face.cell) << 32) ^
                                                 static_cast<std::uint64_t>(face.lit->face.face));
                // The piece by a sequence every beginning of which is even: more draws of a face are added after those
                // it had.
                const Real shift = keyed_uniform(counts.stream, STREAM_CONNECTIONS, name, DRAW_SHIFT_PIECE);
                for (long k = b.first; k < b.end; ++k) {
                    const std::uint64_t key = name ^ static_cast<std::uint64_t>(k);
                    const auto number = [&](Draw what) {
                        return keyed_uniform(counts.stream, STREAM_CONNECTIONS, key, what);
                    };
                    Real of_piece = 0, within = 0;
                    const int drawn = pieces[b.face].at(line_keys::lattice_point(static_cast<int>(k), {0, shift}).y,
                                                        &of_piece, &within);
                    const StartPoint start =
                        start_point(face, face.lit->pieces[static_cast<std::size_t>(drawn)], number(DRAW_TRIANGLE),
                                    {number(DRAW_PLACE_U), number(DRAW_PLACE_V)});
                    const Way way =
                        to_sky(world, source, start.x, face.outward, {number(DRAW_SKY_U), number(DRAW_SKY_V)});
                    if (!(std::max({way.light.x, way.light.y, way.light.z}) > 0)) {
                        continue;
                    }
                    Port in;
                    const LineSegment segment = leaving(face, start, way.direction, way.length, &in);
                    if (!brings_sky(world, region, face, in, start.x, way.direction, key)) {
                        continue;
                    }
                    ++b.tested;
                    const Colour passes = segment_transmittance(world.carrier(), in.cell, segment,
                                                                start.x + way.length * way.direction, sky, key);
                    if (std::max({passes.x, passes.y, passes.z}) > 0) {
                        b.flux[in.entry].add((start.area / (of_piece * static_cast<Real>(draws[b.face]))) *
                                             (passes * way.light));
                        b.found = true;
                    }
                }
                blocks[n] = std::move(b);
            });
            // The blocks of a face come one after the other.
            for (std::size_t n = 0; n < blocks.size();) {
                std::map<int, ColourSum> flux;
                const std::size_t face = blocks[n].face;
                for (; n < blocks.size() && blocks[n].face == face; ++n) {
                    for (const auto& [entry, sum] : blocks[n].flux) {
                        flux[entry].add(sum);
                    }
                    out.tested += blocks[n].tested;
                    if (blocks[n].found) {
                        out.taken.insert(sky);
                    }
                }
                for (const auto& [entry, sum] : flux) {
                    Connections::Laid& laid = out.laid.emplace_back();
                    laid.in = {faces[face].lit->face.cell, entry};
                    laid.flux = laid.sky = sum.value();
                    if (counts.history) {
                        laid.apart[DIRECT] = laid.flux;
                    }
                }
            }
        }
        return out;
    }

}  // namespace bolt::gaze
