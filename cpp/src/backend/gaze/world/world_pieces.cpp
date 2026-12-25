#include "world_pieces.hpp"

#include <algorithm>
#include <limits>
#include <utility>

#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::gaze {

    PieceGrid::PieceGrid(const CellGeometry& geometry, const CellEntries& entries, std::vector<char> shared)
        : shared_(std::move(shared)) {
        std::vector<std::vector<int>> of;
        for (const FaceGeometry& f : geometry.faces) {
            faces_.push_back({f.grid.nu, f.grid.nv, of.size()});
            of.resize(of.size() + static_cast<std::size_t>(f.grid.nu * f.grid.nv));
        }
        for (std::size_t p = 0; p < entries.pieces.size(); ++p) {
            const EntryPiece& piece = entries.pieces[p];
            const FaceGrid& f = faces_[static_cast<std::size_t>(piece.face)];
            of[f.first + static_cast<std::size_t>(piece.iu + f.nu * piece.iv)].push_back(static_cast<int>(p));
            polygons_.push_back(piece.polygons);
        }
        for (const FaceGrid& f : faces_) {
            for (int k = 0; k < f.nu * f.nv; ++k) {
                const std::vector<int>& here = of[f.first + static_cast<std::size_t>(k)];
                Square s{static_cast<int>(pieces_.size()), static_cast<int>(here.size()), false};
                s.whole = here.size() == 1 &&
                          area(polygons_[static_cast<std::size_t>(here[0])]) * static_cast<Real>(f.nu * f.nv) >=
                              1 - numerics().piece_sliver;
                squares_.push_back(s);
                pieces_.insert(pieces_.end(), here.begin(), here.end());
            }
        }
    }

    int PieceGrid::whole(int face, int iu, int iv) const {
        const Square& s = square(faces_[static_cast<std::size_t>(face)], iu, iv);
        return s.whole ? pieces_[static_cast<std::size_t>(s.first)] : -1;
    }

    int PieceGrid::at(int face, Vec2 st) const {
        const FaceGrid& f = faces_[static_cast<std::size_t>(face)];
        // (interval_of, without the call to floor: below 0 both give 0.)
        const auto interval = [](Real t, int n) {
            return std::clamp(static_cast<int>(t * static_cast<Real>(n)), 0, n - 1);
        };
        const Square& s = square(f, interval(st.x, f.nu), interval(st.y, f.nv));
        if (s.whole) {
            return pieces_[static_cast<std::size_t>(s.first)];
        }
        Real best = -std::numeric_limits<Real>::infinity();
        int found = -1;
        for (int k = s.first; k < s.first + s.count; ++k) {
            const int p = pieces_[static_cast<std::size_t>(k)];
            for (const Polygon& polygon : polygons_[static_cast<std::size_t>(p)]) {
                const Real margin = inside_margin(polygon, st);
                if (margin > best) {
                    best = margin;
                    found = p;
                }
            }
        }
        return best >= -numerics().entry_settle / static_cast<Real>(std::max(f.nu, f.nv)) ? found : -1;
    }

}  // namespace bolt::gaze
