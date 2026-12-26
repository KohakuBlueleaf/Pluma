#include "../formula_patches.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include "shape/shape_keys.hpp"

namespace bolt::detail {

    int PatchSet::box_at(Vec3 point) const {
        const PatchShape& S = *shape_;
        if (S.box_signs.empty()) {
            return -1;
        }
        std::string key;
        key.reserve(S.planes.size());
        for (const Plane3& pl : S.planes) {
            key.push_back(pl.value(point) >= 0.0 ? 1 : 0);
        }
        const auto it = S.box_by_signs.find(key);
        if (it != S.box_by_signs.end()) {
            return it->second;
        }
        // The point's lattice cell holds no point of the regular sample (it is thinner than the
        // sample's spacing): it belongs to the box whose cell differs from it by the fewest
        // planes, the nearest by centroid among those, so that no part of the medium's free
        // space is without a box and no collision of it goes to the sink.
        int best = -1;
        std::size_t best_planes = std::numeric_limits<std::size_t>::max();
        Real best_distance = std::numeric_limits<Real>::infinity();
        for (std::size_t b = 0; b < S.box_signs.size(); ++b) {
            std::size_t differ = 0;
            for (std::size_t k = 0; k < key.size(); ++k) {
                differ += S.box_signs[b][k] != key[k] ? 1 : 0;
            }
            const int index = S.first_box + static_cast<int>(b);
            const Real distance = length(patches_[static_cast<std::size_t>(index)].centroid - point);
            if (differ < best_planes || (differ == best_planes && distance < best_distance)) {
                best = index;
                best_planes = differ;
                best_distance = distance;
            }
        }
        return best;
    }

    void PatchSet::segment_boxes(Vec3 o, Vec3 d, Real length, std::vector<BoxPiece>* out) const {
        out->clear();
        std::vector<Real> cuts = {0.0, length};
        for (const Plane3& pl : shape_->planes) {
            const Real denom = dot(pl.n, d);
            if (denom != 0.0) {
                const Real t = (pl.d - dot(pl.n, o)) / denom;
                if (t > 0.0 && t < length) {
                    cuts.push_back(t);
                }
            }
        }
        std::sort(cuts.begin(), cuts.end());
        for (std::size_t k = 0; k + 1 < cuts.size(); ++k) {
            if (!(cuts[k + 1] > cuts[k])) {
                continue;
            }
            out->push_back({box_at(o + (0.5 * (cuts[k] + cuts[k + 1])) * d), cuts[k], cuts[k + 1]});
        }
    }

    int PatchSet::in_face_patch(int entry_piece, Vec2 st) const {
        const auto it = shape_->by_piece.find(entry_piece);
        if (it == shape_->by_piece.end()) {
            return -1;
        }
        for (const int f : it->second) {
            if (holds_half_open(shape_->fragments[static_cast<std::size_t>(f)].st, st)) {
                return shape_->fragments[static_cast<std::size_t>(f)].patch[0];
            }
        }
        return -1;
    }

    void PatchSet::in_face_polygons(int entry_piece, std::vector<Polygon>* out) const {
        out->clear();
        const auto it = shape_->by_piece.find(entry_piece);
        if (it == shape_->by_piece.end()) {
            return;
        }
        for (const int f : it->second) {
            out->push_back(shape_->fragments[static_cast<std::size_t>(f)].st);
        }
    }

    int PatchSet::in_face_piece(int entry_piece, Vec2 st) const {
        const auto it = shape_->by_piece.find(entry_piece);
        if (it == shape_->by_piece.end()) {
            return -1;
        }
        for (const int f : it->second) {
            if (holds_half_open(shape_->fragments[static_cast<std::size_t>(f)].st, st)) {
                return shape_->fragments[static_cast<std::size_t>(f)].piece;
            }
        }
        return -1;
    }

    int PatchSet::find(int piece, int side, Vec3 point, int entry_piece) const {
        const PatchShape& S = *shape_;
        const Piece& pc = (*pieces_)[static_cast<std::size_t>(piece)];
        int fragment = -1;
        if (pc.face >= 0) {
            const Vec2 st = geometry_->faces[static_cast<std::size_t>(pc.face)].coords(point);
            const auto it = S.by_entry.find(entry_key(piece, entry_piece));
            if (it == S.by_entry.end() || it->second.empty()) {
                // The entry piece looked up holds no fragment of this piece: a point on the border of two entry
                // pieces that the lookup settled into the one that holds only a dropped sliver of the piece (or no
                // entry piece was found). The surface has patches there: the point is held by the fragment of the
                // piece, over every entry piece, that holds its face coordinates, else the nearest by centroid. A
                // side that has no patch by construction (the back of a surface lying in a face is a piece of its
                // own) stays -1 below.
                for (const int f : S.piece_fragments[static_cast<std::size_t>(piece)]) {
                    if (holds_half_open(S.fragments[static_cast<std::size_t>(f)].st, st)) {
                        fragment = f;
                        break;
                    }
                }
                if (fragment < 0) {
                    Real best = std::numeric_limits<Real>::infinity();
                    for (const int f : S.piece_fragments[static_cast<std::size_t>(piece)]) {
                        const Real d = length(S.fragments[static_cast<std::size_t>(f)].centroid - point);
                        if (d < best) {
                            best = d;
                            fragment = f;
                        }
                    }
                }
                if (fragment < 0) {
                    return -1;
                }
            } else {
                fragment = it->second.front();
                for (const int f : it->second) {
                    if (holds_half_open(S.fragments[static_cast<std::size_t>(f)].st, st)) {
                        fragment = f;
                        break;
                    }
                }
            }
        } else {
            std::vector<char> signs;
            for (const int k : S.crossing[static_cast<std::size_t>(piece)]) {
                signs.push_back(S.planes[static_cast<std::size_t>(k)].value(point) >= 0.0 ? 1 : -1);
            }
            const auto it = S.by_signs.find(key_of(piece, signs));
            if (it != S.by_signs.end()) {
                fragment = it->second;
            } else {
                // No fragment has these signs (a sliver of the piece was left with its larger
                // part): the fragment of the piece whose signs differ in the fewest planes,
                // the nearest by centroid among those.
                std::size_t best_planes = std::numeric_limits<std::size_t>::max();
                Real best_distance = std::numeric_limits<Real>::infinity();
                for (const int f : S.piece_fragments[static_cast<std::size_t>(piece)]) {
                    std::size_t differ = 0;
                    for (std::size_t k = 0; k < signs.size(); ++k) {
                        differ += S.signs[static_cast<std::size_t>(f)][k] != signs[k] ? 1 : 0;
                    }
                    const Real distance = length(S.fragments[static_cast<std::size_t>(f)].centroid - point);
                    if (differ < best_planes || (differ == best_planes && distance < best_distance)) {
                        fragment = f;
                        best_planes = differ;
                        best_distance = distance;
                    }
                }
                if (fragment < 0) {
                    return -1;
                }
            }
        }
        return S.fragments[static_cast<std::size_t>(fragment)].patch[side > 0 ? 0 : 1];
    }

}  // namespace bolt::detail
