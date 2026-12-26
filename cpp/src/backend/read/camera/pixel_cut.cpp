#include "bolt/backend/read/camera/pixel_cut.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"

namespace bolt {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();

        class Discard : public Receiver {
        public:
            void add(const Unknown&, Colour) override {}
        };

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
            is_open_[static_cast<std::size_t>(c)] = carrier.cell(c).abilities.has(Ability::PASSES_IN_PART) ? 1 : 0;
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

    std::vector<PixelCut::Entered> PixelCutter::met_by(Vec3 direction, const CellAsked& asked) const {
        std::vector<PixelCut::Entered> met;
        Discard row;
        const std::uint64_t key = 0;
        Vec3 point = frame_.eye;
        int cell = frame_.inside, face = -1;
        Vec2 st;
        bool within = cell >= 0;
        for (int step = 0; step <= 2 * carrier_.count() + 2; ++step) {
            if (!within) {
                CarrierHit hit;
                if (!carrier_.first_region(point, direction, cell, key, &hit)) {
                    return met;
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
                    return met;
                }
                if (face >= 0) {
                    met.push_back({cell, face, st});
                }
                left = exit.face;
                point = c.placement.to_world(exit.point);
            } else {
                if (!c.rays.present() || c.declaration.gives == Gives::FIELD_ONLY) {
                    return met;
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
                // (Behind what takes of a line the one that goes on asks for itself.)
                if (a.kind != Answer::Kind::PASS || !continues_straight(line, a.direction) || a.weight.x != 1 ||
                    a.weight.y != 1 || a.weight.z != 1) {
                    return met;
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
        return met;
    }

    std::shared_ptr<const PixelCut> PixelCutter::cut(int i, int j, const CellAsked& asked) const {
        if (!near(i, j)) {
            return nullptr;
        }
        const std::vector<int>& tile = tiles_[static_cast<std::size_t>(i / TILE + across_ * (j / TILE))];
        PixelCut out = frame_;
        out.ahead = frame_.ahead + (static_cast<Real>(i) + Real(0.5)) * frame_.right +
                    (static_cast<Real>(j) + Real(0.5)) * frame_.down;
        // Whether the square may meet a face at all: not where all of it is on the outer side of an edge.
        const bool any = std::any_of(tile.begin(), tile.end(), [&](int k) {
            const std::vector<Side>& sides = cells_[static_cast<std::size_t>(k)].sides;
            return std::any_of(sides.begin(), sides.end(), [&](const Side& side) {
                Vec3 middle{};
                for (const Vec3 p : side.corners) {
                    middle = middle + (Real(1) / static_cast<Real>(side.corners.size())) * p;
                }
                for (std::size_t e = 0; e < side.corners.size(); ++e) {
                    Vec3 n = cross(side.corners[e], side.corners[(e + 1) % side.corners.size()]);
                    n = dot(n, middle) < 0 ? Real(-1) * n : n;
                    if (!(dot(n, out.ahead) + (std::abs(dot(n, out.right)) + std::abs(dot(n, out.down))) / 2 > 0)) {
                        return false;
                    }
                }
                return true;
            });
        });
        if (!any) {
            return nullptr;
        }
        const auto key =
            mix64(static_cast<std::uint64_t>(i) + static_cast<std::uint64_t>(width_) * static_cast<std::uint64_t>(j));
        const Vec2 shift{keyed_uniform(0, 0, key, 0), keyed_uniform(0, 0, key, 1)};
        bool met = false;
        for (int b = 0; b < PixelCut::SIDE; ++b) {
            for (int a = 0; a < PixelCut::SIDE; ++a) {
                PixelCut::Way way;
                way.at = {(static_cast<Real>(a) + shift.x) / PixelCut::SIDE - Real(0.5),
                          (static_cast<Real>(b) + shift.y) / PixelCut::SIDE - Real(0.5)};
                way.through = met_by(normalize(out.toward(way.at)), asked);
                met = met || !way.through.empty();
                out.ways.push_back(std::move(way));
            }
        }
        return met ? std::make_shared<const PixelCut>(std::move(out)) : nullptr;
    }

}  // namespace bolt
