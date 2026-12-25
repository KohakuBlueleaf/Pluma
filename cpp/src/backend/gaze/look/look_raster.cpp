#include "look_raster.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <utility>

#include "bolt/core/numerics.hpp"
#include "../demand/entry_groups.hpp"

namespace bolt::gaze {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();

    }  // namespace

    FaceRaster::FaceRaster(World& world, Face face, int side, int level)
        : world_(world), face_(face), cell_(world.cell(face.cell)),
          geometry_(cell_.geometry.faces.at(static_cast<std::size_t>(face.face))),
          places_(world.pieces_by_place(face.cell)),
          groups_(grouped_pieces(world.asset(face.cell).entries, face.face, level)), merged_(1 << level),
          across_(geometry_.grid.nu / merged_ * side), up_(geometry_.grid.nv / merged_ * side), side_(side),
          per_s_(static_cast<Real>(geometry_.grid.nu * side) / static_cast<Real>(merged_)),
          per_t_(static_cast<Real>(geometry_.grid.nv * side) / static_cast<Real>(merged_)),
          origin_(cell_.placement.to_world(geometry_.origin)), eu_(cell_.placement.to_world_direction(geometry_.eu)),
          ev_(cell_.placement.to_world_direction(geometry_.ev)),
          normal_(cell_.placement.to_world_direction(geometry_.normal())) {
        const std::vector<EntryPiece>& pieces = world.asset(face.cell).entries.pieces;
        // A block whose grid cells are whole pieces of one group.
        const auto filled_by = [&](int bu, int bv) {
            int group = -1;
            for (int k = 0; k < merged_ * merged_; ++k) {
                const int piece = places_.whole(face.face, bu * merged_ + k % merged_, bv * merged_ + k / merged_);
                const int first = piece < 0 ? -1 : groups_[static_cast<std::size_t>(piece)];
                if (first < 0 || (k > 0 && first != group)) {
                    return -1;
                }
                group = first;
            }
            return group;
        };
        std::vector<char> filled(pieces.size());
        for (int k = 0; k < across_ / side_ * (up_ / side_); ++k) {
            blocks_.push_back(filled_by(k % (across_ / side_), k / (across_ / side_)));
            if (blocks_.back() >= 0) {
                filled[static_cast<std::size_t>(blocks_.back())] = 1;
            }
        }
        other_side_.resize(pieces.size());
        std::map<int, std::pair<ConvexSet, std::vector<int>>> others;  // by group, the polygons and whose they are
        for (std::size_t p = 0; p < pieces.size(); ++p) {
            if (pieces[p].face == face.face) {
                other_side_[p] = world.piece_across(face.cell, static_cast<int>(p));
                if (filled[static_cast<std::size_t>(groups_[p])] == 0) {
                    auto& [polygons, of] = others[groups_[p]];
                    polygons.insert(polygons.end(), pieces[p].polygons.begin(), pieces[p].polygons.end());
                    of.insert(of.end(), pieces[p].polygons.size(), static_cast<int>(p));
                }
            }
        }
        for (auto& [group, own] : others) {
            partial_.push_back({group, PiecePoints(own.first), std::move(own.second)});
        }
        lattice_.resize(static_cast<std::size_t>(across_) * static_cast<std::size_t>(up_));
    }

    void FaceRaster::place(Vec2 shift, const std::vector<char>& asked) {
        shift_ = shift;
        points_.clear();
        const auto add = [&](Vec2 st, int piece) {
            LookPoint p;
            p.st = st;
            p.piece = piece;
            points_.push_back(p);
        };
        // The grid cell of a point, within its block.
        const auto grid_cell = [this](int i, Real by) {
            const Real within = (static_cast<Real>(i % side_) + by) / static_cast<Real>(side_);
            return i / side_ * merged_ + std::min(merged_ - 1, static_cast<int>(within * static_cast<Real>(merged_)));
        };
        for (int j = 0; j < up_; ++j) {
            for (int i = 0; i < across_; ++i) {
                const Vec2 st{(static_cast<Real>(i) + shift.x) / per_s_, (static_cast<Real>(j) + shift.y) / per_t_};
                const int block = blocks_[static_cast<std::size_t>(i / side_ + across_ / side_ * (j / side_))];
                const bool taken = block >= 0 && asked[static_cast<std::size_t>(block)] != 0;
                lattice_[static_cast<std::size_t>(i + across_ * j)] = taken ? static_cast<int>(points_.size()) : -1;
                if (taken) {
                    add(st,
                        merged_ == 1 ? block : places_.whole(face_.face, grid_cell(i, shift.x), grid_cell(j, shift.y)));
                }
            }
        }
        of_lattice_ = points_.size();
        const Real step = Real(1) / static_cast<Real>(side_);
        for (const Partial& p : partial_) {
            if (asked[static_cast<std::size_t>(p.piece)] == 0 || !(p.points.area() > 0)) {
                continue;
            }
            for (int j = 0; j < side_; ++j) {
                for (int i = 0; i < side_; ++i) {
                    int polygon = 0;
                    const Vec2 st = p.points.at((static_cast<Real>(i) + shift.x) * step,
                                                (static_cast<Real>(j) + shift.y) * step, &polygon);
                    add(st, p.pieces[static_cast<std::size_t>(polygon)]);
                }
            }
        }
        depth_.assign(points_.size(), INF);
    }

    // The line of the point against the region in hand: it enters at the last of the planes it enters by, where it
    // has not left by another (Carrier::enter). A region met at the same depth by two cells is the lower number's.
    bool FaceRaster::test(int point, int cell) {
        LookPoint& p = points_[static_cast<std::size_t>(point)];
        Real in = -INF, out = INF;
        int face = -1;
        for (const Front& f : front_) {
            const Real t = f.depth(p.st);
            if (t > in) {
                in = t;
                face = f.face;
            }
        }
        in = std::max(in, Real(0));
        const Real held = depth_[static_cast<std::size_t>(point)];
        if (in > held || (in == held && p.cell >= 0 && p.cell < cell)) {
            return false;
        }
        for (const Affine& b : back_) {
            out = std::min(out, b(p.st));
        }
        if (!(out > in) || std::any_of(beside_.begin(), beside_.end(), [&](const Affine& b) { return b(p.st) < 0; })) {
            return false;
        }
        depth_[static_cast<std::size_t>(point)] = in;
        p.cell = cell;
        p.face = face;
        return true;
    }

    bool FaceRaster::draw(int cell, Vec3 d) {
        ++regions_drawn_;
        const RegionShape& shape = world_.shape(cell);
        front_.clear();
        back_.clear();
        beside_.clear();
        for (std::size_t f = 0; f < shape.normals.size(); ++f) {
            const Vec3 n = shape.normals[f];
            const Real along = dot(n, d);
            const Affine ahead{dot(n, shape.points[f] - origin_), -dot(n, eu_), -dot(n, ev_)};
            if (along == 0) {
                beside_.push_back(ahead);
                continue;
            }
            const Affine depth{ahead.at / along, ahead.by_s / along, ahead.by_t / along};
            if (along < 0) {
                front_.push_back({depth, static_cast<int>(f)});
            } else {
                back_.push_back(depth);
            }
        }
        if (front_.empty()) {
            return false;
        }
        bool covers = false;
        // The box of the region's shadow on the face; the whole face where a part of the region lies behind it.
        Vec2 lo{0, 0}, hi{1, 1};
        const Real rise = dot(d, normal_);
        Vec2 shadow_lo{INF, INF}, shadow_hi{-INF, -INF};
        bool ahead = true;
        const Real ss = dot(eu_, eu_), tt = dot(ev_, ev_);
        // (A region that stands on the face's plane has corners behind it by rounding.)
        const Real behind = numerics().region_tree_pad * std::sqrt(std::max(ss, tt));
        for (const Vec3& c : shape.vertices) {
            const Vec3 r = c - origin_;
            const Real back = dot(r, normal_) / rise;
            ahead = ahead && back >= -behind;
            const Vec3 x = r - back * d;
            const Vec2 st{dot(x, eu_) / ss, dot(x, ev_) / tt};
            shadow_lo = {std::min(shadow_lo.x, st.x), std::min(shadow_lo.y, st.y)};
            shadow_hi = {std::max(shadow_hi.x, st.x), std::max(shadow_hi.y, st.y)};
        }
        if (ahead) {
            lo = {std::max(lo.x, shadow_lo.x), std::max(lo.y, shadow_lo.y)};
            hi = {std::min(hi.x, shadow_hi.x), std::min(hi.y, shadow_hi.y)};
        }
        // The lattice points of the box, one more on every side for rounding.
        const auto first = [](Real x, Real shift, Real per) {
            return std::max(0, static_cast<int>(std::floor(x * per - shift)));
        };
        const auto last = [](Real x, Real shift, Real per, int n) {
            return std::min(n - 1, static_cast<int>(std::ceil(x * per - shift)));
        };
        const int i0 = first(lo.x, shift_.x, per_s_), i1 = last(hi.x, shift_.x, per_s_, across_);
        for (int j = first(lo.y, shift_.y, per_t_); j <= last(hi.y, shift_.y, per_t_, up_); ++j) {
            for (int i = i0; i <= i1; ++i) {
                const int point = lattice_[static_cast<std::size_t>(i + across_ * j)];
                if (point >= 0 &&
                    other_side_[static_cast<std::size_t>(points_[static_cast<std::size_t>(point)].piece)].cell < 0) {
                    covers = test(point, cell) || covers;
                }
            }
        }
        const Vec2 pad{Real(1) / per_s_, Real(1) / per_t_};
        for (std::size_t k = of_lattice_; k < points_.size(); ++k) {
            const Vec2 st = points_[k].st;
            if (st.x >= lo.x - pad.x && st.x <= hi.x + pad.x && st.y >= lo.y - pad.y && st.y <= hi.y + pad.y &&
                other_side_[static_cast<std::size_t>(points_[k].piece)].cell < 0) {
                covers = test(static_cast<int>(k), cell) || covers;
            }
        }
        return covers;
    }

    const FaceRaster::Landing& FaceRaster::landing(int cell, int face) {
        Landing& l = landings_[(static_cast<std::uint64_t>(cell) << 32) |
                               static_cast<std::uint64_t>(static_cast<unsigned>(face))];
        if (l.at == nullptr) {
            const UnifiedCell& c = world_.cell(cell);
            const FaceGeometry& f = c.geometry.faces[static_cast<std::size_t>(face)];
            l = {&c.placement, &world_.pieces_by_place(cell), f.origin, f.eu, f.ev, dot(f.eu, f.eu), dot(f.ev, f.ev)};
        }
        return l;
    }

    // Where the lines land: the face's place and the piece that holds it.
    void FaceRaster::locate(Vec3 d) {
        int cell = -1, face = -1;
        const Landing* on = nullptr;
        for (std::size_t k = 0; k < points_.size(); ++k) {
            LookPoint& p = points_[k];
            if (p.cell < 0) {
                continue;
            }
            if (p.cell != cell || p.face != face) {
                // (Points beside each other mostly land on one face.)
                cell = p.cell;
                face = p.face;
                on = &landing(cell, face);
            }
            const Vec3 x = origin_ + p.st.x * eu_ + p.st.y * ev_ + depth_[k] * d;
            const Vec3 r = on->at->to_local(x) - on->origin;
            p.there = {dot(r, on->eu) / on->uu, dot(r, on->ev) / on->vv};
            if (p.piece_there < 0) {
                p.piece_there = on->places->at(face, p.there);
                if (p.piece_there >= 0 && on->places->shared(p.piece_there) &&
                    world_.piece_across(cell, p.piece_there).cell >= 0) {
                    p.piece_there = -1;  // a shared part: nothing from the empty space lands there but by rounding
                }
            }
        }
    }

    const std::vector<LookPoint>& FaceRaster::along(Vec3 outward, Vec2 shift, const std::vector<char>& asked) {
        place(shift, asked);
        const Vec3 d = cell_.placement.to_world_direction(outward);
        // The box on the face about the points that look into the empty space.
        Vec2 first{INF, INF}, last{-INF, -INF};
        for (std::size_t k = 0; k < points_.size(); ++k) {
            LookPoint& p = points_[k];
            const World::PieceAcross& other = other_side_[static_cast<std::size_t>(p.piece)];
            if (other.cell < 0) {
                first = {std::min(first.x, p.st.x), std::min(first.y, p.st.y)};
                last = {std::max(last.x, p.st.x), std::max(last.y, p.st.y)};
            } else {
                p.shared = true;
                p.cell = other.cell;
                p.piece_there = other.piece;
                p.face = world_.asset(other.cell).entries.pieces[static_cast<std::size_t>(other.piece)].face;
                depth_[k] = 0;
            }
        }
        if (first.x <= last.x) {
            Vec3 lo{INF, INF, INF}, hi{-INF, -INF, -INF};
            for (const Vec2 st : {first, last, Vec2{first.x, last.y}, Vec2{last.x, first.y}}) {
                const Vec3 x = origin_ + st.x * eu_ + st.y * ev_;
                lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
                hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
            }
            // (It only culls: wider by what rounding takes.)
            const Real pad = numerics().region_tree_pad * std::max(length(eu_), length(ev_));
            lo = lo - Vec3{pad, pad, pad};
            hi = hi + Vec3{pad, pad, pad};
            Real farthest = INF;
            world_.regions_along(lo, hi, d, face_.cell, [&](int c) {
                if (draw(c, d)) {
                    // Beyond the farthest of what the points meet nothing can be first.
                    farthest = *std::max_element(depth_.begin(), depth_.end());
                }
                return farthest;
            });
        }
        locate(d);
        return points_;
    }

}  // namespace bolt::gaze
