// The pieces that a place of the Quill read may name (docs/read_halves.md 4d), by the light the solve found on them.
#include <algorithm>
#include <cmath>
#include <iterator>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/core/squares.hpp"
#include "../in_parallel.hpp"
#include "../sources/seen_polygon.hpp"

namespace bolt::gaze {

    namespace {

        using Piece = front::NamedPieces::Piece;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // By out-entry of a cell the largest channel of its scattered radiance: what the cell reflects and the glow of
        // its shade. (The light may stand on blocks of entries: light_on lays it on each.)
        std::vector<Real> radiances(const Asset& asset, const Frame& frame, int cell) {
            const CellLight light = light_on(asset, frame.light, cell);
            const std::vector<Colour>& glow = asset.emitted_apart[SCATTERED];
            std::vector<Real> out(asset.entries.out_measure.size());
            for (std::size_t k = 0; k < out.size(); ++k) {
                const Colour flux = (light.out.empty() ? Colour{} : light.out[k]) + (glow.empty() ? Colour{} : glow[k]);
                out[k] = largest(flux) / asset.entries.out_measure[k];
            }
            return out;
        }

    }  // namespace

    front::NamedPieces bright_pieces(World& world, const Frame& frame, bool turned) {
        std::vector<std::vector<Piece>> found(frame.region.cells.size());
        // By place of the cell in the region.
        const auto radiance = std::make_shared<std::vector<std::vector<Real>>>(found.size());
        in_parallel(found.size(), [&](std::size_t n) {
            const int c = frame.region.cells[n];
            const Asset& asset = world.asset(c);
            std::vector<Real>& of = (*radiance)[n];
            of = radiances(asset, frame, c);
            for (std::size_t p = 0; p < asset.entries.pieces.size(); ++p) {
                const EntryGroup& group = asset.entries.out_group[p];
                Piece b;
                for (int j = group.first; j < group.first + group.count; ++j) {
                    b.brightest = std::max(b.brightest, of[static_cast<std::size_t>(j)]);
                }
                if (!(b.brightest > 0 || turned)) {
                    continue;
                }
                b.cell = c;
                b.piece = static_cast<int>(p);
                found[n].push_back(b);
            }
        });
        std::map<int, std::size_t> place;
        for (std::size_t n = 0; n < found.size(); ++n) {
            place[frame.region.cells[n]] = n;
        }
        const auto all = std::make_shared<std::vector<Piece>>();
        for (std::vector<Piece>& some : found) {
            std::move(some.begin(), some.end(), std::back_inserter(*all));
        }
        std::stable_sort(all->begin(), all->end(),
                         [](const Piece& a, const Piece& b) { return a.brightest > b.brightest; });
        // By piece the radiances of its cell.
        std::vector<const std::vector<Real>*> of_piece;
        for (const Piece& b : *all) {
            of_piece.push_back(&(*radiance)[place.at(b.cell)]);
        }
        front::NamedPieces out;
        out.pieces = *all;
        const auto piece_of = [&world](const Piece& b) -> const EntryPiece& {
            return world.asset(b.cell).entries.pieces[static_cast<std::size_t>(b.piece)];
        };
        const auto face_of = [&world, piece_of](const Piece& b) -> const FaceGeometry& {
            return world.cell(b.cell).geometry.faces[static_cast<std::size_t>(piece_of(b).face)];
        };
        out.toward = [&world, radiance, of_piece = std::move(of_piece), all, piece_of, face_of](std::size_t k, Vec3 x) {
            const Piece& b = (*all)[k];
            const UnifiedCell& cell = world.cell(b.cell);
            const FaceGeometry& face = face_of(b);
            Vec2 sum{};
            int corners = 0;
            for (const Polygon& polygon : piece_of(b).polygons) {
                for (const Vec2 st : polygon) {
                    sum = sum + st;
                    ++corners;
                }
            }
            const Vec3 to = cell.placement.to_local(x) - face.point((Real(1) / static_cast<Real>(corners)) * sum);
            if (!(dot(to, face.normal()) > 0)) {
                return Real(-1);
            }
            const int square = face_square_of(face.frame(), normalize(to), cell.geometry.K);
            const Asset& asset = world.asset(b.cell);
            const int first = asset.entries.out_group[static_cast<std::size_t>(b.piece)].first;
            return (*of_piece[k])[static_cast<std::size_t>(first + square)];
        };
        out.join = [&world, all, piece_of](std::size_t k, Vec3 x, int n, Vec3 turn, std::vector<Vec3>* directions) {
            const Piece& b = (*all)[k];
            return directions_to(world.cell(b.cell), piece_of(b), x, n, turn, directions);
        };
        return out;
    }

}  // namespace bolt::gaze
