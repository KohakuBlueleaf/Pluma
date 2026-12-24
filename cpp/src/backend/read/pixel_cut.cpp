#include "bolt/backend/read/pixel_cut.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/squares.hpp"

namespace bolt {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();
        // The pixels a side of a tile.
        constexpr int TILE = 16;

        class Discard : public Receiver {
        public:
            void add(const Unknown&, Colour) override {}
        };

        Real area_of(const std::vector<Vec2>& p) {
            Real sum = 0;
            for (std::size_t k = 1; k + 1 < p.size(); ++k) {
                sum += cross(p[k] - p[0], p[k + 1] - p[0]);
            }
            return std::abs(sum) / 2;
        }

        Vec2 centroid(const std::vector<Vec2>& p) {
            Vec2 sum{};
            for (const Vec2 v : p) {
                sum = sum + v;
            }
            return (Real(1) / static_cast<Real>(p.size())) * sum;
        }

        // A linear function of the place in the pixel.
        struct Linear {
            Real at = 0, x = 0, y = 0;
            Real operator()(Vec2 p) const { return at + x * p.x + y * p.y; }
        };

        // p cut into where f >= 0 and where f <= 0; the corners on the line are the same numbers in both.
        void cut_by(const std::vector<Vec2>& p, const Linear& f, std::vector<Vec2>* above, std::vector<Vec2>* below) {
            above->clear();
            below->clear();
            bool any_above = false, any_below = false;
            for (const Vec2 v : p) {
                any_above = any_above || f(v) > 0;
                any_below = any_below || f(v) < 0;
            }
            if (!any_below || !any_above) {
                *(any_above ? above : below) = p;
                return;
            }
            for (std::size_t k = 0; k < p.size(); ++k) {
                const Vec2 u = p[k], v = p[(k + 1) % p.size()];
                const Real a = f(u), b = f(v);
                if (a >= 0) {
                    above->push_back(u);
                }
                if (a <= 0) {
                    below->push_back(u);
                }
                if ((a > 0 && b < 0) || (a < 0 && b > 0)) {
                    const Vec2 q = u + (a / (a - b)) * (v - u);
                    above->push_back(q);
                    below->push_back(q);
                }
            }
        }

    }  // namespace

    PixelCutter::PixelCutter(const Carrier& carrier, const CarryCamera& camera)
        : carrier_(carrier), width_(camera.width), height_(camera.height) {
        const Vec3 forward = normalize(camera.forward), right = normalize(cross(forward, camera.up)),
                   above = cross(right, forward);
        const Real tan_x = std::tan(camera.fov_x_degrees * PI / 360), step = 2 * tan_x / static_cast<Real>(width_);
        frame_.eye = camera.position;
        frame_.forward = forward;
        frame_.right = step * right;
        frame_.down = Real(-1) * step * above;
        frame_.ahead =
            forward - (static_cast<Real>(width_) / 2) * frame_.right - (static_cast<Real>(height_) / 2) * frame_.down;
        is_open_.resize(static_cast<std::size_t>(carrier.count()));
        for (int c = 0; c < carrier.count(); ++c) {
            is_open_[static_cast<std::size_t>(c)] = carrier.cell(c).rays.area ? 1 : 0;
        }
        if (std::none_of(is_open_.begin(), is_open_.end(), [](char o) { return o != 0; })) {
            return;
        }
        frame_.inside = carrier.inside(camera.position);
        across_ = (width_ + TILE - 1) / TILE;
        const int up = (height_ + TILE - 1) / TILE;
        tiles_.resize(static_cast<std::size_t>(across_ * up));
        for (int c = 0; c < carrier.count(); ++c) {
            if (is_open_[static_cast<std::size_t>(c)] == 0 || c == frame_.inside) {
                continue;
            }
            const UnifiedCell& cell = carrier.cell(c);
            Open open;
            open.cell = c;
            open.nearest = INF;
            Vec2 lo{INF, INF}, hi{-INF, -INF};
            bool ahead = true;
            Real farthest = -INF;
            for (std::size_t f = 0; f < cell.geometry.faces.size(); ++f) {
                const FaceGeometry& face = cell.geometry.faces[f];
                Side side;
                side.face = static_cast<int>(f);
                side.normal = cell.placement.to_world_direction(face.normal());
                for (const Vec2 st : face.polygon) {
                    const Vec3 p = cell.placement.to_world(face.point(st)) - frame_.eye;
                    side.corners.push_back(p);
                    const Real depth = dot(p, forward);
                    open.nearest = std::min(open.nearest, depth);
                    farthest = std::max(farthest, depth);
                    ahead = ahead && depth > 0;
                    const Vec2 at{dot(p, right) / (depth * step) + static_cast<Real>(width_) / 2,
                                  -dot(p, above) / (depth * step) + static_cast<Real>(height_) / 2};
                    lo = {std::min(lo.x, at.x), std::min(lo.y, at.y)};
                    hi = {std::max(hi.x, at.x), std::max(hi.y, at.y)};
                }
                side.point = side.corners.front();
                if (dot(side.point, side.normal) < 0) {
                    open.sides.push_back(std::move(side));
                }
            }
            if (!(farthest > 0) || open.sides.empty()) {
                continue;
            }
            if (!ahead) {
                lo = {0, 0};
                hi = {static_cast<Real>(width_), static_cast<Real>(height_)};
            }
            if (hi.x < 0 || hi.y < 0 || lo.x > static_cast<Real>(width_) || lo.y > static_cast<Real>(height_)) {
                continue;
            }
            const auto tile = [](Real x, int n) {
                return std::clamp(static_cast<int>(std::floor(x)) / TILE, 0, n - 1);
            };
            const int place = static_cast<int>(cells_.size());
            cells_.push_back(std::move(open));
            // (A pixel more on every side for rounding.)
            for (int t = tile(std::max(Real(0), lo.y - 1), up);
                 t <= tile(std::min(static_cast<Real>(height_), hi.y + 1), up); ++t) {
                for (int s = tile(std::max(Real(0), lo.x - 1), across_);
                     s <= tile(std::min(static_cast<Real>(width_), hi.x + 1), across_); ++s) {
                    tiles_[static_cast<std::size_t>(s + across_ * t)].push_back(place);
                }
            }
        }
    }

    Real PixelCutter::stopped_at(Vec3 direction, const CellAsked& asked) const {
        Discard row;
        const std::uint64_t key = 0;
        Vec3 point = frame_.eye;
        int cell = frame_.inside, face = -1;
        Vec2 st;
        bool within = cell >= 0;
        const Vec3 start = point;
        for (int step = 0; step <= 2 * carrier_.count() + 2; ++step) {
            if (!within) {
                CarrierHit hit;
                if (!carrier_.first_region(point, direction, cell, key, &hit)) {
                    return INF;
                }
                cell = hit.cell;
                face = hit.face;
                st = hit.st;
                point = hit.point;
            }
            const UnifiedCell& c = asked ? asked(cell) : carrier_.cell(cell);
            const Vec3 d = c.placement.to_local_direction(direction);
            int left = -1;
            if (is_open_[static_cast<std::size_t>(cell)] != 0) {
                RayExit exit;
                if (!ray_exit(c.geometry, c.placement.to_local(point), d, exit)) {
                    return dot(point - start, frame_.forward);
                }
                left = exit.face;
                point = c.placement.to_world(exit.point);
            } else {
                if (!c.rays.present() || c.declaration.gives == Gives::FIELD_ONLY) {
                    return dot(point - start, frame_.forward);
                }
                Line line;
                line.carries = Line::Carries::RADIANCE;
                line.direction = d;
                line.key = key;
                line.start = face >= 0 ? Line::Start::ENTER : Line::Start::INSIDE;
                line.face = face;
                line.st = st;
                line.origin = c.placement.to_local(point);
                const Answer a = c.rays.answer(line, row);
                if (a.kind != Answer::Kind::PASS || !continues_straight(line, a.direction)) {
                    return dot((a.kind == Answer::Kind::EVENT || a.kind == Answer::Kind::EMIT
                                    ? c.placement.to_world(a.point)
                                    : point) -
                                   start,
                               frame_.forward);
                }
                left = a.face;
                point = c.placement.to_world(a.point);
            }
            const Across across = carrier_.across(cell, left, point, key);
            within = across.cell >= 0;
            if (within) {
                cell = across.cell;
                face = across.face;
                st = across.st;
            }
        }
        return INF;
    }

    std::shared_ptr<const PixelCut> PixelCutter::cut(int i, int j, const CellAsked& asked) const {
        if (cells_.empty()) {
            return nullptr;
        }
        const std::vector<int>& tile = tiles_[static_cast<std::size_t>(i / TILE + across_ * (j / TILE))];
        if (tile.empty()) {
            return nullptr;
        }
        PixelCut out = frame_;
        out.ahead = frame_.ahead + (static_cast<Real>(i) + Real(0.5)) * frame_.right +
                    (static_cast<Real>(j) + Real(0.5)) * frame_.down;
        // The faces the square may meet: not one of whose edges has all of it on the outer side.
        struct Cutting {
            const Side* side;
            int cell;
            std::vector<Linear> edges;
        };
        std::vector<Cutting> cutting;
        for (const int k : tile) {
            for (const Side& side : cells_[static_cast<std::size_t>(k)].sides) {
                Cutting c{&side, cells_[static_cast<std::size_t>(k)].cell, {}};
                bool meets = true;
                Vec3 middle{};
                for (const Vec3 p : side.corners) {
                    middle = middle + (Real(1) / static_cast<Real>(side.corners.size())) * p;
                }
                for (std::size_t e = 0; meets && e < side.corners.size(); ++e) {
                    Vec3 n = cross(side.corners[e], side.corners[(e + 1) % side.corners.size()]);
                    n = dot(n, middle) < 0 ? Real(-1) * n : n;
                    const Linear f{dot(n, out.ahead), dot(n, out.right), dot(n, out.down)};
                    meets = f.at + (std::abs(f.x) + std::abs(f.y)) / 2 > 0;
                    c.edges.push_back(f);
                }
                if (meets) {
                    cutting.push_back(std::move(c));
                }
            }
        }
        if (cutting.empty()) {
            return nullptr;
        }
        const Real stop = stopped_at(normalize(out.ahead), asked);
        std::erase_if(cutting, [&](const Cutting& c) {
            return std::all_of(c.side->corners.begin(), c.side->corners.end(),
                               [&](Vec3 p) { return dot(p, out.forward) >= stop; });
        });
        const Real half = Real(0.5);
        out.regions.push_back({{{-half, -half}, {half, -half}, {half, half}, {-half, half}}, 1, {}});
        std::vector<Vec2> above, below;
        for (const Cutting& c : cutting) {
            std::vector<PixelCut::Region> next;
            for (PixelCut::Region& region : out.regions) {
                // (By a face of a cell that it goes through already, nothing more: a convex region is entered once.)
                if (!region.through.empty() && region.through.back().cell == c.cell) {
                    next.push_back(std::move(region));
                    continue;
                }
                std::vector<Vec2> within = std::move(region.polygon);
                for (const Linear& edge : c.edges) {
                    cut_by(within, edge, &above, &below);
                    if (area_of(below) > 0) {
                        next.push_back({below, 0, region.through});
                    }
                    within = above;
                    if (within.empty()) {
                        break;
                    }
                }
                if (!within.empty() && area_of(within) > 0) {
                    region.polygon = std::move(within);
                    region.through.push_back({c.cell, c.side->face});
                    next.push_back(std::move(region));
                }
            }
            out.regions = std::move(next);
        }
        bool any = false;
        for (PixelCut::Region& region : out.regions) {
            region.area = area_of(region.polygon);
            // Along one line of the region: no two regions of space cross, so the order is that of every line.
            const Vec3 along = out.toward(centroid(region.polygon));
            std::vector<std::pair<Real, PixelCut::Entered>> order;
            for (const PixelCut::Entered& e : region.through) {
                for (const Cutting& c : cutting) {
                    if (c.cell == e.cell && c.side->face == e.face) {
                        const Real t = dot(c.side->point, c.side->normal) / dot(along, c.side->normal);
                        if (t < stop) {
                            order.push_back({t, e});  // (`along` has the length 1 along the normal)
                        }
                        break;
                    }
                }
            }
            std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            region.through.clear();
            for (const auto& [t, e] : order) {
                region.through.push_back(e);
            }
            any = any || !region.through.empty();
        }
        return any ? std::make_shared<const PixelCut>(std::move(out)) : nullptr;
    }

}  // namespace bolt
