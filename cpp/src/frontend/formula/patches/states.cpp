#include "../formula_patches.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "bolt/core/squares.hpp"

namespace bolt::detail {

    int PatchSet::state_of(int p, Vec3 away, const std::vector<int>& first) const {
        const Patch& patch = patches_[static_cast<std::size_t>(p)];
        if (patch.uniform) {
            return first[static_cast<std::size_t>(p)];
        }
        if (patch.box) {
            // The sphere: the two hemispheres about +z and -z of the cell's frame.
            static const Frame up{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
            static const Frame down{{1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, -1.0}};
            return first[static_cast<std::size_t>(p)] +
                   (away.z >= 0.0 ? face_square_of(up, away, K_) : K_ * K_ + face_square_of(down, away, K_));
        }
        if (!(dot(away, patch.frame.m) > 0.0)) {
            // The squares are the hemisphere of the patch's MEAN frame; a fragment of a curved patch
            // is tilted from it, and a direction above the fragment's own plane may lie below the
            // mean plane. The surface does send light there: it is given to the square at the edge
            // of the hemisphere nearest to it (the direction's part across the mean normal is
            // dropped, its tangential direction kept). A direction straight along the normal's
            // reverse has no tangential part and no square.
            const Vec3 tangential = away - dot(away, patch.frame.m) * patch.frame.m;
            if (!(dot(tangential, tangential) > 0.0)) {
                return -1;
            }
            return first[static_cast<std::size_t>(p)] + face_square_of(patch.frame, normalize(tangential), K_);
        }
        return first[static_cast<std::size_t>(p)] + face_square_of(patch.frame, away, K_);
    }

    void PatchSet::tent(int p, Vec3 away, bool leaving, std::vector<std::pair<int, Real>>* out) const {
        out->clear();
        const Patch& patch = patches_[static_cast<std::size_t>(p)];
        const int first =
            leaving ? leaving_first_[static_cast<std::size_t>(p)] : arriving_first_[static_cast<std::size_t>(p)];
        if (patch.uniform) {
            out->push_back({first, 1.0});
            return;
        }
        if (patch.box) {
            const int s = state_of(p, away, leaving ? leaving_first_ : arriving_first_);
            if (s >= 0) {
                out->push_back({s, 1.0});
            }
            return;
        }
        if (!(dot(away, patch.frame.m) > 0.0)) {
            // Below the mean plane of a curved patch (a fragment is tilted from it): the square at the edge of
            // the hemisphere nearest to the direction, its tangential direction kept, weight 1 (as
            // `state_of` gives it); a direction straight along the normal's reverse has none.
            const int s = state_of(p, away, leaving ? leaving_first_ : arriving_first_);
            if (s >= 0) {
                out->push_back({s, 1.0});
            }
            return;
        }
        const Vec2 sq = disc_to_square({dot(away, patch.frame.t1), dot(away, patch.frame.t2)});
        const auto axis = [&](Real s, int* index, Real* weight) {
            const Real x = s * K_ - 0.5;
            const int i0 = static_cast<int>(std::floor(x));
            const Real f = x - i0;
            index[0] = std::clamp(i0, 0, K_ - 1);
            index[1] = std::clamp(i0 + 1, 0, K_ - 1);
            if (i0 < 0) {
                weight[0] = 0.0;
                weight[1] = 1.0;
            } else if (i0 + 1 > K_ - 1) {
                weight[0] = 1.0;
                weight[1] = 0.0;
            } else {
                weight[0] = 1.0 - f;
                weight[1] = f;
            }
        };
        int iu[2], iv[2];
        Real wu[2], wv[2];
        axis(sq.x, iu, wu);
        axis(sq.y, iv, wv);
        for (int b = 0; b < 2; ++b) {
            for (int a = 0; a < 2; ++a) {
                const Real w = wu[a] * wv[b];
                if (w > 0.0) {
                    out->push_back({first + iu[a] + K_ * iv[b], w});
                }
            }
        }
    }

    namespace {
        int owner_of(const std::vector<int>& first, int index) {
            return static_cast<int>(std::upper_bound(first.begin(), first.end(), index) - first.begin()) - 1;
        }
    }  // namespace

    int PatchSet::patch_of_leaving(int l) const {
        return owner_of(leaving_first_, l);
    }
    int PatchSet::patch_of_arriving(int a) const {
        return owner_of(arriving_first_, a);
    }
    int PatchSet::arriving_of(int l) const {
        const int p = patch_of_leaving(l);
        return arriving_first_[static_cast<std::size_t>(p)] + (l - leaving_first_[static_cast<std::size_t>(p)]);
    }
    int PatchSet::leaving_of(int a) const {
        const int p = patch_of_arriving(a);
        return leaving_first_[static_cast<std::size_t>(p)] + (a - arriving_first_[static_cast<std::size_t>(p)]);
    }

    Real PatchSet::state_measure(int l) const {
        const Patch& P = patches_[static_cast<std::size_t>(patch_of_leaving(l))];
        if (P.box) {
            return P.uniform ? P.area : P.area / static_cast<Real>(2 * K_ * K_);
        }
        // The tables' basis is the patch's indicator function: every line lands on the patch it
        // hits, so the measure of a state is pi times its AREA whatever the deposit's setting (the
        // weights' measure `Patch::measure` is the second basis of the comparison; a target of it
        // is not one the lines can meet: the entries whose lines all end on one state fix its row
        // to their sum, so the balance of the tables to it has no solution).
        return PI * (P.uniform ? P.area : P.area / static_cast<Real>(K_ * K_));
    }

    int PatchSet::neighbour_state(int p, int s, int r) const {
        const Patch& P = patches_[static_cast<std::size_t>(p)];
        if (patches_[static_cast<std::size_t>(r)].uniform) {
            return leaving_first_[static_cast<std::size_t>(r)];
        }
        // The direction the state is of (a uniform side: the normal).
        Vec3 toward = P.box ? Vec3{0.0, 0.0, 1.0} : P.frame.m;
        if (!P.uniform) {
            const Real inv = 1.0 / static_cast<Real>(K_);
            const int local = s % (K_ * K_);
            const Vec2 centre{Real((static_cast<Real>(local % K_) + 0.5) * inv),
                              Real((static_cast<Real>(local / K_) + 0.5) * inv)};
            const Frame up{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
            const Frame down{{1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, -1.0}};
            toward = square_direction(P.box ? (s < K_ * K_ ? up : down) : P.frame, centre);
        }
        return leaving_state(r, toward);
    }

}  // namespace bolt::detail
