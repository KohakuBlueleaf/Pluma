// The map BY RASTER (docs/implementation/read.md 7.2). A line from the origin O (or along
// the direction f from a point of the lattice's rectangle) meets the triangle (p0, p1,
// p2) when the three edge functions
//     E_k = (direction) . ((p_k - O) x (p_(k+1) - O))
// have the sign of the triangle's own orientation V = n . (p0 - O), n = (p1 - p0) x (p2
// - p0) (perspective), or of S = n . f (parallel); E_k / S is then the barycentric
// coordinate of the vertex opposite the edge, so the signs also say that the hit lies
// ahead of the origin. Each E_k is affine in the lattice coordinates (a, b), and E of
// the edge (q, p) is exactly -E of the edge (p, q): of two triangles that share an edge
// a lattice point on it is given to exactly one by the tie rule below. The distance is
// the plane's: the line's own length to the plane of the triangle, exact. Nothing is
// clipped: a triangle that crosses the plane through the origin across the axis is
// tested on the whole lattice (the edge functions alone decide).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/query_counts.hpp"
#include "realisations.hpp"
#include "surfaces.hpp"
#include "triangle_setup.hpp"

namespace bolt {

    namespace {

        // The lattice in tiles, each drawn by one thread with the triangles that reach it: a band of rows, whose
        // records are made together, is cut across, for a fine mesh may lie in a few of them alone.
        struct Tiles {
            static constexpr int ROWS = PENCIL_BAND_ROWS, COLUMNS = 32;
            int width, height;
            int bands() const { return (height + ROWS - 1) / ROWS; }
            int across() const { return (width + COLUMNS - 1) / COLUMNS; }
            int count() const { return bands() * across(); }
            template <class Take> void reached(const TriangleSetup& s, const Take& take) const {
                for (int b = s.j0 / ROWS; b <= s.j1 / ROWS; ++b) {
                    for (int c = s.i0 / COLUMNS; c <= s.i1 / COLUMNS; ++c) {
                        take(static_cast<std::size_t>(b * across() + c));
                    }
                }
            }
        };

        // The nearest kept: nearer wins. Of two at one distance (a line through an
        // edge, or two surfaces in contact in one plane) the back side wins, because
        // the line reaches it from inside the cell it travels in, before the cell
        // behind it; then the lower cell and key, so that the result does not depend on
        // the order the triangles come in.
        bool nearer(Real distance, bool back, const TriangleSetup& s, const PencilHit& best) {
            if (distance != best.distance) {
                return distance < best.distance;
            }
            if (best.kind == PencilHit::Kind::NONE) {
                return true;
            }
            const bool best_back = best.side < 0;
            if (back != best_back) {
                return back;
            }
            return s.cell < best.cell || (s.cell == best.cell && s.key < best.key);
        }

        // Whether the triangle lies in the plane (either way up).
        bool coplanar(const PencilCell::Plane& c, const TriangleSetup& s, Real round) {
            Vec3 n = s.unit;
            Real off = s.off;
            if (dot(n, c.normal) < 0.0) {
                n = -n;
                off = -off;
            }
            return length(n - c.normal) <= round &&
                   std::abs(off - c.offset) <= round * std::max(s.scale, std::abs(off));
        }

        // Puts the triangle, which overlaps the cell, among the cell's planes.
        void put_in_cell(PencilCell* cell, const TriangleSetup& s, bool covers, Real round) {
            const bool partial = s.cover < 1.0 || s.varies;
            cell->partial = cell->partial || partial;
            for (int k = 0; k < cell->count; ++k) {
                // Triangles of one plane share an entry only when they are covered alike: an opaque
                // one is not hidden behind a partly covered one, nor the reverse.
                if (coplanar(cell->plane[k], s, round) && cell->plane[k].cover == s.cover &&
                    cell->plane[k].varies == s.varies) {
                    cell->plane[k].covered = cell->plane[k].covered || covers;
                    return;
                }
            }
            if (cell->count >= PENCIL_CELL_PLANES) {
                cell->overflow = true;
                return;
            }
            PencilCell::Plane& p = cell->plane[cell->count++];
            p.normal = s.unit;
            p.offset = s.off;
            p.covered = covers;
            p.cover = s.cover;
            p.varies = s.varies;
        }

        // Bounds on the distance along the lines through the cell (a +- half_a, b +-
        // half_b) at which they meet the triangle's plane: never narrower than the
        // truth. Where the plane is not met ahead by every corner line, (0, infinity).
        void cell_bounds(const PencilView& v, const TriangleSetup& s, Real a, Real b, Real half_a, Real half_b,
                         Real* nearest, Real* farthest) {
            constexpr Real inf = std::numeric_limits<Real>::infinity();
            *nearest = 0.0;
            *farthest = inf;
            const Real as[4] = {a - half_a, a + half_a, a + half_a, a - half_a};
            const Real bs[4] = {b - half_b, b - half_b, b + half_b, b + half_b};
            if (v.kind == PencilKind::PARALLEL) {
                Real lo = inf, hi = -inf;
                for (int c = 0; c < 4; ++c) {
                    const Real t = (s.n0 - as[c] * s.nx - bs[c] * s.ny) / s.s0;
                    if (!(t > 0.0)) {
                        return;
                    }
                    lo = std::min(lo, t);
                    hi = std::max(hi, t);
                }
                *nearest = lo;
                *farthest = hi;
                return;
            }
            // The meeting points as vectors from the origin: (n0 / S) D.
            Vec3 x[4];
            Real hi = 0.0;
            for (int c = 0; c < 4; ++c) {
                const Real denominator = s.s0 + as[c] * s.sx + bs[c] * s.sy;
                if (!(s.sign * denominator > 0.0)) {
                    return;
                }
                x[c] = (s.n0 / denominator) * (v.forward + as[c] * v.ax + bs[c] * v.ay);
                hi = std::max(hi, length(x[c]));
            }
            // The nearest point of the quadrangle to the origin: the foot of the plane
            // if its direction lies in the cell, else the nearest point of its sides.
            const Real h = std::abs(s.n0) / length(s.normal);
            const Vec3 u = (s.n0 > 0.0 ? 1.0 : -1.0) * s.unit;
            const Real along = dot(u, v.forward);
            Real lo = inf;
            if (along > 0.0) {
                const Real fa = dot(u, v.ax) / (along * dot(v.ax, v.ax));
                const Real fb = dot(u, v.ay) / (along * dot(v.ay, v.ay));
                if (std::abs(fa - a) <= half_a && std::abs(fb - b) <= half_b) {
                    lo = h;
                }
            }
            for (int c = 0; c < 4 && !(lo == h); ++c) {
                const Vec3& p = x[c];
                const Vec3 d = x[(c + 1) % 4] - p;
                const Real dd = dot(d, d);
                const Real t = dd > 0.0 ? std::clamp<Real>(-dot(p, d) / dd, 0.0, 1.0) : 0.0;
                lo = std::min(lo, length(p + t * d));
            }
            *nearest = lo;
            *farthest = hi;
        }

        // The cell's group of the component (made if there is room).
        PencilCell::Group* group_for(PencilCell* cell, int comp) {
            for (int k = 0; k < cell->groups; ++k) {
                if (cell->group[k].component == comp) {
                    return &cell->group[k];
                }
            }
            if (cell->groups >= PENCIL_CELL_GROUPS) {
                cell->group_overflow = true;
                return nullptr;
            }
            PencilCell::Group* g = &cell->group[cell->groups++];
            g->component = comp;
            return g;
        }

        // The valid triangles of a run of the lent ones, and by tile the places among them of those that reach it.
        struct Portion {
            std::vector<TriangleSetup> setups;
            // By triangle a distance from the origin that no point of it is nearer than.
            std::vector<Real> nearest;
            std::vector<int> begin, list;
        };
        constexpr std::size_t PORTION = 2048;
        // After so many triangles of a tile it is asked anew how far its points see (a structural count).
        constexpr std::size_t LOOK_AGAIN = 16;

        // The distance to the box about the triangle, less what rounding may add to a distance.
        Real nearest_of(Vec3 o, const std::array<Vec3, 3>& p) {
            Real square = 0;
            for (int a = 0; a < 3; ++a) {
                const Real lo = std::min({p[0][a], p[1][a], p[2][a]}), hi = std::max({p[0][a], p[1][a], p[2][a]});
                const Real out = std::max({lo - o[a], o[a] - hi, Real(0)});
                square += out * out;
            }
            return std::sqrt(square) * (1 - numerics().pencil_distance_round);
        }

        // Makes the lent triangles of the cells ready for the view, in portions whose order is that of the cells and of
        // their triangles.
        std::vector<Portion> portions_of(const PencilView& v, const LentCells& lent, const SeenSurfaces& seen,
                                         const std::vector<int>& cells, const Tiles& tiles, PencilCounts* counts) {
            std::vector<std::size_t> before{0};
            for (const int c : cells) {
                before.push_back(before.back() + lent.triangles(c).size());
            }
            const std::size_t all = before.back();
            std::vector<Portion> out((all + PORTION - 1) / PORTION);
            long valid = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : valid)
            for (std::size_t q = 0; q < out.size(); ++q) {
                Portion& to = out[q];
                const std::size_t begin = q * PORTION, end = std::min(all, begin + PORTION);
                auto k =
                    static_cast<std::size_t>(std::upper_bound(before.begin(), before.end(), begin) - before.begin()) -
                    1;
                for (std::size_t n = begin; n < end; ++n) {
                    while (n >= before[k + 1]) {
                        ++k;
                    }
                    const int c = cells[k];
                    const auto t = static_cast<int>(n - before[k]);
                    if (seen.facing(c, t) == 0) {
                        continue;
                    }
                    const LentTriangle& triangle = lent.triangles(c)[static_cast<std::size_t>(t)];
                    const std::array<Vec3, 3> corners = in_world(lent.carrier().cell(c).placement, triangle);
                    TriangleSetup s = make_setup(v, corners);
                    if (!s.valid) {
                        continue;
                    }
                    s.cell = c;
                    s.key = triangle.key;
                    s.two_sided = triangle.two_sided;
                    s.cover = triangle.cover;
                    s.varies = triangle.cover_varies;
                    s.comp = seen.component(c, t);
                    s.cut = seen.cut(c, t);
                    to.setups.push_back(s);
                    to.nearest.push_back(nearest_of(v.origin, corners));
                }
                valid += static_cast<long>(to.setups.size());
                const auto count = static_cast<std::size_t>(tiles.count());
                to.begin.assign(count + 1, 0);
                for (const TriangleSetup& s : to.setups) {
                    tiles.reached(s, [&](std::size_t tile) { ++to.begin[tile + 1]; });
                }
                for (std::size_t tile = 0; tile < count; ++tile) {
                    to.begin[tile + 1] += to.begin[tile];
                }
                to.list.resize(static_cast<std::size_t>(to.begin.back()));
                std::vector<int> next(to.begin.begin(), to.begin.end() - 1);
                for (std::size_t n = 0; n < to.setups.size(); ++n) {
                    tiles.reached(to.setups[n], [&](std::size_t tile) {
                        to.list[static_cast<std::size_t>(next[tile]++)] = static_cast<int>(n);
                    });
                }
            }
            counts->triangles_submitted += static_cast<long>(all);
            counts->triangles_set_aside += static_cast<long>(all) - valid;
            return out;
        }

        // Draws the triangles of the cells into the view, a tile a thread. In a tile they come in the order of the
        // portions, so nothing depends on the threads. Without `cells` only what is met first is kept.
        void rasterise_view(const PencilView& v, const LentCells& lent, const SeenSurfaces& seen,
                            const std::vector<int>& lending, std::vector<PencilHit>* hits, PencilCells* cells,
                            PencilCounts* counts) {
            const bool perspective = v.kind == PencilKind::PERSPECTIVE;
            const Tiles tiles{v.width, v.height};
            const std::vector<Portion> portions = portions_of(v, lent, seen, lending, tiles, counts);
            // A band has records only when a triangle reaches it.
#pragma omp parallel for schedule(dynamic, 1)
            for (int band = 0; band < tiles.bands(); ++band) {
                const auto first = static_cast<std::size_t>(band * tiles.across()),
                           last = first + static_cast<std::size_t>(tiles.across());
                if (cells != nullptr && std::any_of(portions.begin(), portions.end(),
                                                    [&](const Portion& p) { return p.begin[first] < p.begin[last]; })) {
                    cells->allocate(band);
                }
            }
            std::vector<Real> A(static_cast<std::size_t>(v.width)), B(static_cast<std::size_t>(v.height));
            for (int i = 0; i < v.width; ++i) {
                A[static_cast<std::size_t>(i)] = v.coord_a(i);
            }
            for (int j = 0; j < v.height; ++j) {
                B[static_cast<std::size_t>(j)] = v.coord_b(j);
            }
            const Real xx = dot(v.ax, v.ax), yy = dot(v.ay, v.ay);
            const Real round = numerics().pencil_distance_round;
            // A cell reaches half a lattice step either way along each coordinate.
            const Real half_a = v.half_a(), half_b = v.half_b();
            long tested = 0, covered = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : tested, covered)
            for (int tile = 0; tile < tiles.count(); ++tile) {
                const int row_lo = tile / tiles.across() * Tiles::ROWS,
                          row_hi = std::min(v.height, row_lo + Tiles::ROWS) - 1;
                const int column_lo = tile % tiles.across() * Tiles::COLUMNS,
                          column_hi = std::min(v.width, column_lo + Tiles::COLUMNS) - 1;
                const auto draw = [&](const TriangleSetup& s) {
                    const int j_lo = std::max(s.j0, row_lo), j_hi = std::min(s.j1, row_hi);
                    const int i_lo = std::max(s.i0, column_lo), i_hi = std::min(s.i1, column_hi);
                    for (int j = j_lo; j <= j_hi; ++j) {
                        const Real b = B[static_cast<std::size_t>(j)];
                        for (int i = i_lo; i <= i_hi; ++i) {
                            tested += 1;
                            const Real a = A[static_cast<std::size_t>(i)];
                            Real e[3], reach[3], slack[3];
                            // The cell: does the triangle overlap it (some line through
                            // the cell meets the triangle: a bound that never misses),
                            // and does it cover its four corners.
                            bool overlaps = true, covers = true;
                            for (int k = 0; k < 3; ++k) {
                                e[k] = s.e0[k] + a * s.ex[k] + b * s.ey[k];
                                if (cells == nullptr) {
                                    continue;
                                }
                                reach[k] = std::abs(s.ex[k]) * half_a + std::abs(s.ey[k]) * half_b;
                                slack[k] = round * (std::abs(s.e0[k]) + std::abs(s.ex[k]) + std::abs(s.ey[k]));
                                overlaps = overlaps && s.sign * e[k] + reach[k] + slack[k] >= 0.0;
                                covers = covers && s.sign * e[k] - reach[k] > slack[k];
                            }
                            PencilCell::Group* group = nullptr;
                            if (overlaps && cells != nullptr) {
                                PencilCell& cell = cells->make(i, j);
                                put_in_cell(&cell, s, covers, round);
                                group = group_for(&cell, s.comp);
                                if (group != nullptr) {
                                    // An edge of the surface that is a boundary or a
                                    // silhouette crosses the cell: the line of its
                                    // plane through the origin passes within the cell's
                                    // reach.
                                    for (int k = 0; k < 3; ++k) {
                                        if (((s.cut >> k) & 1u) != 0 && std::abs(e[k]) <= reach[k] + slack[k]) {
                                            group->open = true;
                                        }
                                    }
                                    Real nearest, farthest;
                                    cell_bounds(v, s, a, b, half_a, half_b, &nearest, &farthest);
                                    group->nearest = std::min(group->nearest, nearest);
                                    group->farthest = std::max(group->farthest, farthest);
                                }
                            }
                            bool inside = true;
                            for (int k = 0; k < 3 && inside; ++k) {
                                inside = e[k] == 0.0 ? s.owned[k] : s.sign * e[k] > 0.0;
                            }
                            if (!inside) {
                                continue;
                            }
                            Real distance, denominator;
                            if (perspective) {
                                denominator = s.s0 + a * s.sx + b * s.sy;
                                if (!(s.sign * denominator > 0.0)) {
                                    continue;
                                }
                                distance = std::sqrt(1.0 + a * a * xx + b * b * yy) * (s.n0 / denominator);
                            } else {
                                denominator = s.s0;
                                const Real t = (s.n0 - a * s.nx - b * s.ny) / denominator;
                                if (!(t > 0.0)) {
                                    continue;
                                }
                                distance = t;
                            }
                            covered += 1;
                            if (group != nullptr && group->sheets < 2) {
                                group->sheets += 1;
                            }
                            PencilHit& best = (*hits)[static_cast<std::size_t>(j) * static_cast<std::size_t>(v.width) +
                                                      static_cast<std::size_t>(i)];
                            // The line runs against the normal (denominator below 0):
                            // the front side is met.
                            const bool front = denominator < 0.0;
                            if (!nearer(distance, !front, s, best)) {
                                continue;
                            }
                            const Vec3 n = (1.0 / length(s.normal)) * s.normal;
                            best.kind = front || s.two_sided ? PencilHit::Kind::SURFACE : PencilHit::Kind::ABSORBED;
                            best.cell = s.cell;
                            best.key_known = true;
                            best.key = s.key;
                            best.distance = distance;
                            best.side = front ? 1 : -1;
                            best.normal = front ? n : -n;
                        }
                    }
                };
                const auto at = static_cast<std::size_t>(tile);
                if (cells == nullptr && perspective) {
                    // The nearest first: what lies behind all that the tile's points have met is not drawn.
                    std::vector<std::pair<Real, const TriangleSetup*>> order;
                    for (const Portion& portion : portions) {
                        for (int k = portion.begin[at]; k < portion.begin[at + 1]; ++k) {
                            const auto n = static_cast<std::size_t>(portion.list[static_cast<std::size_t>(k)]);
                            order.push_back({portion.nearest[n], &portion.setups[n]});
                        }
                    }
                    std::stable_sort(order.begin(), order.end(),
                                     [](const auto& p, const auto& q) { return p.first < q.first; });
                    Real farthest = std::numeric_limits<Real>::infinity();
                    std::size_t drawn = 0;
                    for (const auto& [nearest, s] : order) {
                        if (nearest > farthest) {
                            break;
                        }
                        draw(*s);
                        if (++drawn % LOOK_AGAIN == 0) {
                            farthest = 0;
                            for (int j = row_lo; j <= row_hi; ++j) {
                                const PencilHit* const row =
                                    hits->data() + static_cast<std::size_t>(j) * static_cast<std::size_t>(v.width);
                                for (int i = column_lo; i <= column_hi; ++i) {
                                    farthest = std::max(farthest, row[i].distance);
                                }
                            }
                        }
                    }
                    continue;
                }
                for (const Portion& portion : portions) {
                    for (int k = portion.begin[at]; k < portion.begin[at + 1]; ++k) {
                        draw(portion.setups[static_cast<std::size_t>(portion.list[static_cast<std::size_t>(k)])]);
                    }
                }
            }
            counts->points_tested += tested;
            counts->points_covered += covered;
        }

    }  // namespace

    struct PencilWork::Impl {
        // By whether the map is the lamp end's (0: not, 1: yes).
        std::shared_ptr<const LentCells> lent[2];
    };

    PencilWork::PencilWork() : impl(std::make_unique<Impl>()) {
    }
    PencilWork::~PencilWork() = default;

    void PencilWork::prepare(const Carrier& carrier, bool lamp_end, PencilCounts* counts) {
        std::shared_ptr<const LentCells>& lent = impl->lent[lamp_end ? 1 : 0];
        if (!lent) {
            PencilCounts made;
            lent = std::make_shared<const LentCells>(carrier, lamp_end, nullptr, &made);
            if (counts != nullptr) {
                counts->add(made);
            }
        }
    }

    PencilMap map_by_raster(const Carrier& carrier, const Pencil& pencil, PencilCounts* counts, bool lamp_end,
                            const PencilClip* clip, PencilWork* work, CameraRegions* camera) {
        PencilMap map;
        map.pencil = pencil;
        map.mode = PencilMode::RASTER;
        PencilCounts total;

        // What the carrier alone makes is made once for a PencilWork, and for the map alone without one or with a clip.
        std::shared_ptr<const LentCells> lent;
        if (work != nullptr && clip == nullptr) {
            work->prepare(carrier, lamp_end, &total);
            lent = work->impl->lent[lamp_end ? 1 : 0];
        } else {
            lent = std::make_shared<const LentCells>(carrier, lamp_end, clip, &total);
        }
        const std::vector<int>& unlent = lent->unlent();
        std::unique_ptr<SeenSurfaces> seen;
        for (std::size_t w = 0; w < pencil.views.size(); ++w) {
            const PencilView& v = pencil.views[w];
            map.origin_cell.push_back(v.kind == PencilKind::PERSPECTIVE ? carrier.inside(v.origin) : -1);
            map.hits.emplace_back(static_cast<std::size_t>(v.width) * static_cast<std::size_t>(v.height));
            const bool groups = camera == nullptr || camera->groups;
            if (groups) {
                map.cells.emplace_back();
                map.cells.back().init(v.width, v.height);
            }
            // Of a cell whose region the view does not meet nothing is touched.
            std::vector<int> met, lending;
            for (int c = 0; c < carrier.count(); ++c) {
                if (carrier.cell(c).geometry.has_region() && region_meets_view(carrier.cell(c), v)) {
                    met.push_back(c);
                    if (!lent->triangles(c).empty()) {
                        lending.push_back(c);
                    }
                }
            }
            if (!seen || !seen->same_for(v)) {
                seen = std::make_unique<SeenSurfaces>(*lent, v);
            }
            seen->add(lending);
            for (const int c : lending) {
                total.components += seen->count(c);
            }
            map.components.push_back(seen->numbers());
            rasterise_view(v, *lent, *seen, lending, &map.hits[w], groups ? &map.cells[w] : nullptr, &total);
            if (lamp_end && camera == nullptr) {
                map.crossings.push_back(cross_faces(carrier, v, met, &total));
            }

            // The cells that hold content and do not lend: answered by lines for the
            // lattice lines that cross their regions, merged by distance.
            const int n = v.width * v.height;
            total.lattice_points += n;
            if (camera) {
                map.unlent_cells = unlent;
                raster_regions(carrier, v, met, *camera, map.hits[w], total);
                // Where a line enters is asked of the cell that it meets, and of no other.
                std::vector<char> first(static_cast<std::size_t>(carrier.count()));
                for (const PencilHit& hit : map.hits[w]) {
                    if (hit.kind != PencilHit::Kind::NONE && hit.cell >= 0) {
                        first[static_cast<std::size_t>(hit.cell)] = 1;
                    }
                }
                std::erase_if(met, [&](int c) { return first[static_cast<std::size_t>(c)] == 0; });
                map.crossings.push_back(cross_faces(carrier, v, met, &total));
                continue;
            }
            if (unlent.empty()) {
                continue;
            }
#pragma omp parallel
            {
                PencilCounts local;
#pragma omp for schedule(dynamic, 64)
                for (int p = 0; p < n; ++p) {
                    const int i = p % v.width, j = p / v.width;
                    const Vec3 o = v.start(i, j), d = v.direction(i, j);
                    const int holder = v.kind == PencilKind::PERSPECTIVE ? map.origin_cell[w] : carrier.inside(o);
                    // Even a miss through all unlent cells was dispatched.
                    ++local.merged_lines;
                    PencilHit& best = map.hits[w][static_cast<std::size_t>(p)];
                    for (const int c : unlent) {
                        const PencilHit h = meet_in_cell(carrier, c, o, d, c == holder, &local, lamp_end,
                                                         mix64(static_cast<std::uint64_t>(p) ^ mix64(w + 1)));
                        if (h.kind != PencilHit::Kind::NONE && h.distance < best.distance) {
                            best = h;
                        }
                    }
                    if (best.kind == PencilHit::Kind::UNRESOLVED) {
                        local.unresolved_lines += 1;
                    }
                }
#pragma omp critical
                total.add(local);
            }
        }
        if (auto* q = query_counts()) {
            q->views += static_cast<long long>(pencil.views.size());
            q->points += total.lattice_points;
            q->triangles += total.triangles_submitted;
            q->tested += total.points_tested;
            q->covered += total.points_covered;
            q->face_triangles += total.face_triangles;
            q->face_tested += total.face_points_tested;
            q->face_covered += total.face_points_covered;
            q->merged_lines += total.merged_lines;
            q->merged_answers += total.merged_answers;
        }
        if (counts != nullptr) {
            counts->add(total);
        }
        return map;
    }

    PencilMap raster_camera(const Carrier& carrier, const CarryCamera& camera, PencilCounts* counts,
                            std::vector<RegionEntry>* entries, bool groups) {
        CameraRegions regions{camera, *entries, groups};
        return map_by_raster(carrier, camera_pencil(camera), counts, true, nullptr, nullptr, &regions);
    }

}  // namespace bolt
