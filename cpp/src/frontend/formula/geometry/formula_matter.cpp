#include "formula_matter.hpp"

#include <algorithm>
#include <iterator>
#include <limits>
#include <numeric>
#include <tuple>
#include <utility>

namespace bolt {

    namespace detail {

        namespace {

            // The directions of the rays, and their reverses.
            constexpr Vec3 AHEAD[3] = {{1.0, 0.41421356237309503, 0.2360679774997897},
                                       {0.2360679774997897, 1.0, 0.41421356237309503},
                                       {0.41421356237309503, 0.2360679774997897, 1.0}};

            std::vector<std::array<Vec3, 3>> triangles_of(const std::vector<Piece>& pieces) {
                std::vector<std::array<Vec3, 3>> triangles;
                triangles.reserve(pieces.size());
                for (const Piece& piece : pieces) {
                    triangles.push_back(piece.p);
                }
                return triangles;
            }

            std::vector<int> planes_of(const std::vector<Piece>& pieces) {
                std::vector<int> planes;
                planes.reserve(pieces.size());
                for (const Piece& piece : pieces) {
                    planes.push_back(piece.plane);
                }
                return planes;
            }

            std::vector<int> solids_of(const std::vector<Piece>& pieces) {
                std::vector<int> solids;
                for (std::size_t j = 0; j < pieces.size(); ++j) {
                    if (pieces[j].face < 0 && pieces[j].mesh >= 0) {
                        solids.push_back(static_cast<int>(j));
                    }
                }
                return solids;
            }

            void grow(const Piece& piece, Vec3* lo, Vec3* hi) {
                for (const Vec3& v : piece.p) {
                    *lo = {std::min(lo->x, v.x), std::min(lo->y, v.y), std::min(lo->z, v.z)};
                    *hi = {std::max(hi->x, v.x), std::max(hi->y, v.y), std::max(hi->z, v.z)};
                }
            }

            // Whether two boxes have a point in common.
            bool meet(Vec3 lo, Vec3 hi, Vec3 other_lo, Vec3 other_hi) {
                return lo.x <= other_hi.x && hi.x >= other_lo.x && lo.y <= other_hi.y && hi.y >= other_lo.y &&
                       lo.z <= other_hi.z && hi.z >= other_lo.z;
            }

        }  // namespace

        Matter::Matter(const Scene& scene, const std::vector<Piece>& pieces)
            : pieces_(pieces), triangles_(triangles_of(pieces)), plane_(planes_of(pieces)), members_(solids_of(pieces)),
              shell_of_(pieces.size(), -1) {
            // Two pieces are of one shell where their triangles, of one mesh, have a corner in common.
            struct Corner {
                std::tuple<int, Real, Real, Real> at;
                int member;
            };
            std::vector<Corner> corners;
            corners.reserve(3 * members_.size());
            for (std::size_t m = 0; m < members_.size(); ++m) {
                const Piece& piece = pieces[static_cast<std::size_t>(members_[m])];
                for (const Vec3& v : scene.triangles[static_cast<std::size_t>(piece.triangle)].p) {
                    corners.push_back({{piece.mesh, v.x, v.y, v.z}, static_cast<int>(m)});
                }
            }
            std::sort(corners.begin(), corners.end(), [](const Corner& a, const Corner& b) { return a.at < b.at; });
            std::vector<int> joined(members_.size());
            std::iota(joined.begin(), joined.end(), 0);
            const auto root = [&](int m) {
                while (joined[static_cast<std::size_t>(m)] != m) {
                    int& up = joined[static_cast<std::size_t>(m)];
                    up = joined[static_cast<std::size_t>(up)];
                    m = up;
                }
                return m;
            };
            for (std::size_t k = 1; k < corners.size(); ++k) {
                if (corners[k].at == corners[k - 1].at) {
                    joined[static_cast<std::size_t>(root(corners[k].member))] = root(corners[k - 1].member);
                }
            }
            std::vector<int> number(members_.size(), -1);
            for (std::size_t m = 0; m < members_.size(); ++m) {
                const int j = members_[m];
                const Piece& piece = pieces[static_cast<std::size_t>(j)];
                int& shell = number[static_cast<std::size_t>(root(static_cast<int>(m)))];
                if (shell < 0) {
                    shell = static_cast<int>(shells_.size());
                    shells_.push_back({piece.p[0], piece.p[0], {}});
                }
                Shell& of = shells_[static_cast<std::size_t>(shell)];
                of.pieces.push_back(j);
                grow(piece, &of.lo, &of.hi);
                shell_of_[static_cast<std::size_t>(j)] = shell;
            }
        }

        const TriangleTree& Matter::tree() const {
            if (!tree_) {
                tree_.emplace(triangles_, plane_, members_);
            }
            return *tree_;
        }

        bool Matter::holds(Vec3 x) const {
            if (members_.empty()) {
                return false;
            }
            bool behind = false;
            for (const Vec3& ahead : AHEAD) {
                for (const Real sign : {Real(1.0), Real(-1.0)}) {
                    const Vec3 d = sign * ahead;
                    Real t = std::numeric_limits<Real>::infinity();
                    ++probes_;
                    const int j = tree().nearest(x, d, -1, &t);
                    if (j >= 0) {
                        if (enters(d, j)) {
                            return false;
                        }
                        behind = true;
                    }
                }
            }
            return behind;
        }

        bool Matter::covers(Vec3 x, Vec3 out, int plane, Real gap) const {
            const Vec3 above = x + gap * out;
            if (std::none_of(shells_.begin(), shells_.end(),
                             [&](const Shell& s) { return meet(above, above, s.lo, s.hi); })) {
                return false;
            }
            std::vector<std::pair<Real, int>> met;
            return std::any_of(std::begin(AHEAD), std::end(AHEAD), [&](const Vec3& ahead) {
                const Vec3 d = dot(ahead, out) > 0.0 ? ahead : -1.0 * ahead;
                ++probes_;
                tree().all_hits(above, d, std::numeric_limits<Real>::infinity(), &met);
                int left = 0;
                for (const auto& [t, j] : met) {
                    left += plane_[static_cast<std::size_t>(j)] == plane ? 0 : enters(d, j) ? -1 : 1;
                }
                return left > 0;
            });
        }

        bool Matter::enters(Vec3 d, int piece) const {
            return dot(d, pieces_[static_cast<std::size_t>(piece)].frame.m) < 0.0;
        }

        bool Matter::ends_within(Vec3 lo, Vec3 hi, int of) const {
            const int own = shell_of_[static_cast<std::size_t>(of)];
            for (std::size_t k = 0; k < shells_.size(); ++k) {
                const Shell& shell = shells_[k];
                if (static_cast<int>(k) == own || !meet(lo, hi, shell.lo, shell.hi)) {
                    continue;
                }
                for (const int j : shell.pieces) {
                    const Piece& piece = pieces_[static_cast<std::size_t>(j)];
                    Vec3 a = piece.p[0], b = a;
                    grow(piece, &a, &b);
                    if (meet(lo, hi, a, b)) {
                        return true;
                    }
                }
            }
            return false;
        }

    }  // namespace detail

}  // namespace bolt
