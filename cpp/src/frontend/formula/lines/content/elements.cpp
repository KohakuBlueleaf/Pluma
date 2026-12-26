#include "elements.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "../../geometry/formula_geometry.hpp"
#include "bolt/core/for_all.hpp"

namespace bolt::detail::tables {

    namespace {

        int lattice_side(Real share, int l_p) {
            const Real count = std::max<Real>(1.0, std::round(static_cast<Real>(l_p) * l_p * share));
            return std::max(1, static_cast<int>(std::ceil(std::sqrt(count))));
        }

        // The lattice of a piece of a face: each polygon fanned into triangles, each triangle
        // its own lattice by the area-preserving map, its count in proportion to its share of
        // the piece's area and never less than one.
        std::vector<Position2> piece_positions(const ConvexSet& polygons, const FaceGeometry& face, int l_p) {
            Real total = 0.0;
            for (const Polygon& poly : polygons) {
                total += area(poly);
            }
            std::vector<Position2> out;
            for (const Polygon& poly : polygons) {
                for (std::size_t i = 1; i + 1 < poly.size(); ++i) {
                    const Real at = 0.5 * std::abs(cross(poly[i] - poly[0], poly[i + 1] - poly[0]));
                    if (!(at > 0.0)) {
                        continue;
                    }
                    const int a = lattice_side(at / total, l_p);
                    for (int v = 0; v < a; ++v) {
                        for (int u = 0; u < a; ++u) {
                            out.push_back({triangle_map(poly[0], poly[i], poly[i + 1], (u + POSITION_SHIFT.x) / a,
                                                        (v + POSITION_SHIFT.y) / a),
                                           at * face.scale() / (static_cast<Real>(a) * a)});
                        }
                    }
                }
            }
            return out;
        }

    }  // namespace

    bool makes_own_lines(const Patch& P) {
        return !P.box && (P.face < 0 || P.side < 0);
    }

    bool fragment_counts(const Patch& P, const Fragment& fr) {
        return (P.face >= 0 ? fr.entry_piece >= 0 : fr.entry_piece < 0) && fr.area > 0.0;
    }

    Elements::Elements(const TabledCell& cell, KeptLines::Lines* kept)
        : cell_(cell), kept_(kept), later_(kept != nullptr && !kept->again.empty()) {
        if (kept_ != nullptr && !later_) {
            kept_->of_entry.resize(static_cast<std::size_t>(cell_.nin));
            kept_->of_state.resize(static_cast<std::size_t>(cell_.nA));
            kept_->places.assign(static_cast<std::size_t>(cell_.nin + cell_.nL), 1);
            kept_->directions.assign(static_cast<std::size_t>(cell_.nin + cell_.nL), 1);
        }
        make_lattices();
        make_densities();
    }

    std::vector<Position2> Elements::lattice_of(std::size_t p, int side) const {
        const EntryPiece& pc = cell_.entries.pieces[static_cast<std::size_t>(p)];
        // The piece's integral is taken over the parts the content cuts it into: every
        // surface lying in the face is a part of its own (its polygon in the piece) and
        // the rest of the piece is the others, each its own lattice (the integrand
        // changes at their borders), so that every patch of the piece has lines.
        ConvexSet parts = pc.polygons;
        std::vector<Polygon> holes;
        cell_.patches.in_face_polygons(static_cast<int>(p), &holes);
        if (!holes.empty()) {
            parts.clear();
            for (const Polygon& poly : pc.polygons) {
                for (Polygon& rest : minus_polygons(poly, holes)) {
                    parts.push_back(std::move(rest));
                }
            }
            for (Polygon& hole : holes) {
                parts.push_back(std::move(hole));
            }
        }
        return piece_positions(parts, cell_.geometry.faces[static_cast<std::size_t>(pc.face)], side);
    }

    void Elements::make_lattices() {
        std::map<int, std::vector<char>> wanted;
        for (int i = 0; i < cell_.nin; ++i) {
            std::vector<char>& of = wanted[places_of(i)];
            of.resize(cell_.entries.pieces.size(), 0);
            of[static_cast<std::size_t>(cell_.entries.in_ref[static_cast<std::size_t>(i)].piece)] = 1;
        }
        for (const auto& [times, pieces_of] : wanted) {
            std::vector<std::vector<Position2>>& lattice = lattices_[times];
            lattice.resize(cell_.entries.pieces.size());
            for_all(cell_.entries.pieces.size(), 4, [&](std::size_t p) {
                if (pieces_of[p] != 0) {
                    lattice[p] = lattice_of(p, cell_.counts.l_p * times);
                }
            });
        }
    }

    const std::vector<Position2>& Elements::positions_of(int i) const {
        return lattices_.at(
            places_of(i))[static_cast<std::size_t>(cell_.entries.in_ref[static_cast<std::size_t>(i)].piece)];
    }

    void Elements::make_densities() {
        densities_.assign(static_cast<std::size_t>(cell_.elements()), 0.0);
        own_points_.assign(static_cast<std::size_t>(cell_.nL), 0);
        const auto own_count = [&](int l) {
            const int side = cell_.counts.l_p * places_of(cell_.nin + l);
            return std::max(1, side * side);
        };
        for (int i = 0; i < cell_.nin; ++i) {
            densities_[static_cast<std::size_t>(i)] = static_cast<Real>(positions_of(i).size()) * directions_of(i) *
                                                      directions_of(i) /
                                                      cell_.entries.in_measure[static_cast<std::size_t>(i)];
        }
        for (int a = 0; a < cell_.nA; ++a) {
            const int patch_index = cell_.patches.patch_of_arriving(a);
            const Patch& P = cell_.patches.patch(patch_index);
            if (!makes_own_lines(P)) {
                continue;
            }
            Real area = 0.0;
            for (const int fi : P.fragments) {
                const Fragment& fr = cell_.patches.fragments()[static_cast<std::size_t>(fi)];
                area += fragment_counts(P, fr) ? fr.area : Real(0.0);
            }
            const int l = cell_.patches.leaving_of(a);
            if (!(area > 0.0) || !(cell_.patches.state_measure(l) > 0.0)) {
                continue;
            }
            own_points_[static_cast<std::size_t>(l)] = own_count(l);
            densities_[static_cast<std::size_t>(cell_.nin + l)] =
                static_cast<Real>(own_count(l)) * (P.uniform ? cell_.K * cell_.K : 1) * directions_of(cell_.nin + l) *
                directions_of(cell_.nin + l) / cell_.patches.state_measure(l);
        }
    }

    int Elements::element_of(const End& e) const {
        switch (e.kind) {
            case Kind::IN:
                return e.index;
            case Kind::LEAVE:
                return cell_.nin + e.index;
            case Kind::ARRIVE:
                return cell_.nin + cell_.patches.leaving_of(e.index);
            case Kind::OUT:
                return cell_.reverse_in(e.index);
            default:
                return -1;
        }
    }

}  // namespace bolt::detail::tables
