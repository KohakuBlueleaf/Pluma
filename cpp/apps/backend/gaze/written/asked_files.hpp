// The kept questions and Pluma's answers as flat arrays (docs/implementation/cell_files.md).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "asked.hpp"
#include "bolt/backend/carry/camera.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/core/numerics.hpp"
#include "rows.hpp"

namespace bolt::written {

    // Lines asked of one cell: `name`.in, .in_reals, .out, .out_reals, the rows and the terms with their beginnings.
    inline void write_lines(const std::string& name, const std::vector<AskedLine>& asked) {
        Ints in(20), out(23), row_first(1), row(3), term_first(1);
        Reals in_reals(26), out_reals(31), row_weight(3), terms(6);
        for (const AskedLine& q : asked) {
            const Line& l = q.line;
            in.add(q.cell);
            in.add(static_cast<int>(l.start));
            in.add(static_cast<int>(l.carries));
            in.add(l.face);
            in.add(l.channel);
            in.add(l.rows ? 1 : 0);
            in.add_word(l.key);
            in_reals.add(l.st);
            in_reals.add(l.origin);
            in_reals.add(l.direction);
            in_reals.add(l.weight);
            add_handle(l.handle, &in, &in_reals);
            for (const Vec3 edge : {l.beam_u, l.beam_v, l.beam_growth_u, l.beam_growth_v}) {
                in_reals.add(edge);
            }
            const Answer& a = q.answer;
            out.add(static_cast<int>(a.kind));
            out.add(a.face);
            out.add_word(a.visibility.key);
            out.add(a.visibility.side);
            out.add(a.lines);
            out.add(a.patch);
            out.add(a.place);
            out.add(a.flight_chart);
            out.add(a.segment_row_items);
            out.add((a.value ? 1 : 0) | (a.flight_diffuse_row ? 2 : 0) | (a.flight_directional_row ? 4 : 0) |
                    (a.repeatable_event ? 8 : 0) | (a.drawn ? 16 : 0) | (a.front_side_only ? 32 : 0));
            out_reals.add(a.distance);
            out_reals.add(a.st);
            out_reals.add(a.point);
            out_reals.add(a.direction);
            out_reals.add(a.weight);
            out_reals.add(a.value.value_or(Colour{}));
            out_reals.add(a.radiance);
            out_reals.add(a.unresolved);
            out_reals.add(a.visibility.geometric_normal);
            out_reals.add(a.visibility.shading_normal);
            out_reals.add(a.patch_area);
            add_handle(a.handle, &out, &out_reals);
            row_first.add(static_cast<int>(row.count()));
            for (const RowItem& item : q.row) {
                row.add(static_cast<int>(item.unknown.set.kind) * 16 + item.unknown.set.index);
                row.add(item.unknown.index);
                row.add(item.incident ? 1 : 0);
                row_weight.add(item.weight);
            }
            term_first.add(static_cast<int>(terms.count()));
            for (const WideTerm& term : q.terms) {
                terms.add(term.direction);
                terms.add(term.weight);
            }
        }
        row_first.add(static_cast<int>(row.count()));
        term_first.add(static_cast<int>(terms.count()));
        in.write(name + ".in.npy");
        in_reals.write(name + ".in_reals.npy");
        out.write(name + ".out.npy");
        out_reals.write(name + ".out_reals.npy");
        row_first.write(name + ".row_first.npy");
        row.write(name + ".row.npy");
        row_weight.write(name + ".row_weight.npy");
        term_first.write(name + ".term_first.npy");
        terms.write(name + ".term.npy");
    }

    inline void write_draws(const std::string& folder, const std::vector<AskedDraw>& asked) {
        Ints in(14);
        Reals in_reals(5), out(10);
        for (const AskedDraw& q : asked) {
            in.add(q.cell);
            in.add(q.slot);
            add_handle(q.handle, &in, &in_reals);
            in_reals.add(q.u);
            out.add(q.draw.origin);
            out.add(q.draw.direction);
            out.add(q.draw.weight);
            out.add(q.draw.density);
        }
        in.write(folder + "/ask.lines.in.npy");
        in_reals.write(folder + "/ask.lines.in_reals.npy");
        out.write(folder + "/ask.lines.out.npy");
    }

    // The responses as lists: one of questions that a thread asked of one event and slot after one another.
    inline void write_responses(const std::string& folder, const ByThread<AskedResponse>& asked) {
        Ints list(16), target(1);
        Reals list_reals(3), toward(3), out(4);
        for (const auto& mine : asked.lists()) {
            const AskedResponse* before = nullptr;
            for (const AskedResponse& q : *mine) {
                if (before == nullptr || before->cell != q.cell || before->slot != q.slot ||
                    before->handle.word != q.handle.word || before->handle.narrow != q.handle.narrow) {
                    list.add(q.cell);
                    list.add(q.slot);
                    add_handle(q.handle, &list, &list_reals);
                    list.add(static_cast<int>(target.count()));
                    list.add(q.given ? 1 : 0);
                }
                before = &q;
                target.add(q.to.is_point ? 1 : 0);
                toward.add(q.to.where);
                out.add(q.value);
                out.add(q.density);
            }
        }
        list.write(folder + "/ask.response.list.npy");
        list_reals.write(folder + "/ask.response.list_reals.npy");
        target.write(folder + "/ask.response.is_point.npy");
        toward.write(folder + "/ask.response.toward.npy");
        out.write(folder + "/ask.response.out.npy");
    }

    inline void write_many(const std::string& folder, const std::vector<std::pair<std::uint64_t, AskedMany>>& asked) {
        Ints list(14);
        Reals list_reals(3), toward(3), out(3);
        for (const auto& [number, q] : asked) {
            list.add(q.cell);
            add_handle(q.handle, &list, &list_reals);
            list.add(static_cast<int>(toward.count()));
            for (std::size_t k = 0; k < q.directions.size(); ++k) {
                toward.add(q.directions[k]);
                out.add(q.values[k]);
            }
        }
        list.write(folder + "/ask.respond.list.npy");
        list_reals.write(folder + "/ask.respond.list_reals.npy");
        toward.write(folder + "/ask.respond.toward.npy");
        out.write(folder + "/ask.respond.out.npy");
    }

    // What the regions' cells say of a point and of a segment in the world's coordinates.
    class RegionCells {
    public:
        RegionCells(const Ownership& own, const std::vector<UnifiedCell>& cells, Real scene_size)
            : own_(own), cells_(cells), tolerance_(numerics().plane_group_distance * scene_size) {
            for (const UnifiedCell& cell : cells) {
                Box box;
                for (const FaceGeometry& face : cell.geometry.faces) {
                    for (const Vec2 st : face.polygon) {
                        const Vec3 p = cell.placement.to_world(face.point(st));
                        box.lo = {std::min(box.lo.x, p.x), std::min(box.lo.y, p.y), std::min(box.lo.z, p.z)};
                        box.hi = {std::max(box.hi.x, p.x), std::max(box.hi.y, p.y), std::max(box.hi.z, p.z)};
                    }
                }
                boxes_.push_back(box);
            }
        }
        // The plane that a segment's end stands on: of the pieces that hold the point, in their plane to the tolerance
        // by which RegionContent::passes leaves a piece out, the nearest one's; -1: none.
        int plane_at(Vec3 x) const {
            int plane = -1;
            Real nearest = tolerance_;
            for (std::size_t c = 0; c < boxes_.size(); ++c) {
                if (!boxes_[c].holds(x, tolerance_)) {
                    continue;
                }
                for (const Piece& piece : own_.cells[c]) {
                    const Real off = std::abs(dot(piece.frame.m, x - piece.p[0]));
                    if (off <= nearest && holds(piece, x)) {
                        nearest = off;
                        plane = piece.plane;
                    }
                }
            }
            return plane;
        }
        // The share of a segment that all of them let through, each asked by itself (RayPart::transmit).
        Colour share(Vec3 origin, Vec3 direction, Real length) const {
            Colour whole{1.0, 1.0, 1.0};
            for (const UnifiedCell& cell : cells_) {
                LineSegment segment;
                segment.origin = cell.placement.to_local(origin);
                segment.direction = cell.placement.to_local_direction(direction);
                segment.length = length;
                whole = whole * cell.rays.transmit(segment);
                if (!(std::max({whole.x, whole.y, whole.z}) > 0)) {
                    break;
                }
            }
            return whole;
        }

    private:
        struct Box {
            static constexpr Real FAR = std::numeric_limits<Real>::max();
            Vec3 lo{FAR, FAR, FAR}, hi{-FAR, -FAR, -FAR};
            bool holds(Vec3 x, Real more) const {
                return x.x >= lo.x - more && x.y >= lo.y - more && x.z >= lo.z - more && x.x <= hi.x + more &&
                       x.y <= hi.y + more && x.z <= hi.z + more;
            }
        };
        bool holds(const Piece& piece, Vec3 x) const {
            for (std::size_t k = 0; k < 3; ++k) {
                const Vec3 a = piece.p[k], edge = piece.p[(k + 1) % 3] - a;
                if (dot(cross(edge, x - a), piece.frame.m) < -tolerance_ * length(edge)) {
                    return false;
                }
            }
            return true;
        }
        const Ownership& own_;
        const std::vector<UnifiedCell>& cells_;
        Real tolerance_;
        std::vector<Box> boxes_;
    };

    // Every connection of the frame whole. The frame asks only the cells it does not know the answer of by other means;
    // the answer written is that of all of them. What a thread asks of one cell after another about one segment is one.
    inline void write_segments(const std::string& folder, const ByThread<AskedSegment>& asked,
                               const RegionCells& cells) {
        struct Whole {
            AskedSegment segment;
            int cells = 0;
        };
        std::vector<Whole> all;
        const Real same = 64 * std::numeric_limits<Real>::epsilon();
        for (const auto& mine : asked.lists()) {
            std::vector<int> passed;
            for (const AskedSegment& q : *mine) {
                bool goes_on = !passed.empty();
                if (goes_on) {
                    const AskedSegment& s = all.back().segment;
                    const Real size = std::max({std::abs(s.origin.x), std::abs(s.origin.y), std::abs(s.origin.z),
                                                std::isfinite(s.length) ? s.length : Real(0)});
                    goes_on = std::find(passed.begin(), passed.end(), q.cell) == passed.end() &&
                              length(q.origin - s.origin) <= same * size &&
                              length(q.direction - s.direction) <= same * 16 &&
                              (q.length == s.length || std::abs(q.length - s.length) <= same * size);
                }
                if (!goes_on) {
                    passed.clear();
                    all.push_back({q, 0});
                }
                passed.push_back(q.cell);
                ++all.back().cells;
            }
        }
        std::vector<std::array<int, 2>> planes(all.size());
#pragma omp parallel for schedule(dynamic, 256)
        for (std::size_t k = 0; k < all.size(); ++k) {
            AskedSegment& s = all[k].segment;
            planes[k][0] = cells.plane_at(s.origin);
            planes[k][1] = std::isfinite(s.length) ? cells.plane_at(s.origin + s.length * s.direction) : -1;
            s.share = cells.share(s.origin, s.direction, s.length);
        }
        Ints in(4);
        Reals in_reals(7), out(3);
        for (std::size_t k = 0; k < all.size(); ++k) {
            in.add(all[k].segment.cell);
            in.add(planes[k][0]);
            in.add(planes[k][1]);
            in.add(all[k].cells);
            in_reals.add(all[k].segment.origin);
            in_reals.add(all[k].segment.direction);
            in_reals.add(all[k].segment.length);
            out.add(all[k].segment.share);
        }
        in.write(folder + "/ask.pass.in.npy");
        in_reals.write(folder + "/ask.pass.in_reals.npy");
        out.write(folder + "/ask.pass.out.npy");
    }

    // The piece that a surface's handle names (frontend/triangles/surface/surface_event.cpp, pack_surface).
    inline int piece_left(const Handle& h) {
        const bool exact_arrival = ((h.word[0] >> 34) & 1u) != 0;
        return static_cast<int>(h.word[0] & (exact_arrival ? 0xffffffu : 0xffffffffu));
    }

    // Lines through the whole world to their first event, in the world's coordinates: every `step`-th pixel's, from the
    // eye, and those of `asked` that leave an event.
    inline void write_reached(const std::string& folder, const std::vector<UnifiedCell>& cells,
                              const CarryCamera& camera, int step, const std::vector<AskedLine>& asked) {
        std::vector<const UnifiedCell*> of;
        for (const UnifiedCell& c : cells) {
            of.push_back(&c);
        }
        const Carrier carrier(of);
        struct Nothing : Receiver {
            void add(const Unknown&, Colour) override {}
        } nothing;
        Ints in(4), out(6);
        Reals in_reals(6), out_reals(4);
        const auto follow = [&](int cell, Line line, Vec3 at, Vec3 direction, int piece) {
            in.add(cell);
            in.add(piece);
            in.add_word(line.key);
            in_reals.add(at);
            in_reals.add(direction);
            const Vec3 start = at;
            Real travelled = 0;
            int passed = 0, reached = cell;
            bool inside = cell >= 0;
            Answer a;
            for (;;) {
                if (!inside) {
                    CarrierHit hit;
                    if (!carrier.first_region(at, direction, reached, line.key, &hit)) {
                        reached = -1;
                        break;
                    }
                    reached = hit.cell;
                    line.start = Line::Start::ENTER;
                    line.face = hit.face;
                    line.st = hit.st;
                    travelled += hit.distance;
                    at = hit.point;
                    inside = true;
                }
                const UnifiedCell& c = carrier.cell(reached);
                line.direction = c.placement.to_local_direction(direction);
                a = c.rays.answer(line, nothing);
                travelled += a.distance;
                if (a.kind != Answer::Kind::PASS) {
                    break;
                }
                ++passed;
                at = c.placement.to_world(a.point);
                const Across x = carrier.across(reached, a.face, at, line.key);
                inside = x.cell >= 0;
                if (inside) {
                    reached = x.cell;
                    line.start = Line::Start::ENTER;
                    line.face = x.face;
                    line.st = x.st;
                }
            }
            const Vec3 end = reached < 0 ? start : carrier.cell(reached).placement.to_world(a.point);
            out.add(reached < 0 ? 0 : static_cast<int>(a.kind));
            out.add(reached);
            out.add(reached < 0 ? -1 : static_cast<int>(a.visibility.key));
            out.add(a.visibility.side);
            out.add(passed);
            out.add(a.unresolved.x > 0 || a.unresolved.y > 0 || a.unresolved.z > 0 ? 1 : 0);
            out_reals.add(travelled);
            out_reals.add(end);
        };
        for (int j = 0; j < camera.height; j += step) {
            for (int i = 0; i < camera.width; i += step) {
                Line line;
                line.carries = Line::Carries::RADIANCE;
                line.key = mix64(static_cast<std::uint64_t>(j) * static_cast<std::uint64_t>(camera.width) +
                                 static_cast<std::uint64_t>(i));
                follow(-1, line, camera.position, camera.direction(i, j), -1);
            }
        }
        for (const AskedLine& q : asked) {
            if (q.line.start == Line::Start::LEAVE && !q.line.handle.collision) {
                const Placement& placement = cells[static_cast<std::size_t>(q.cell)].placement;
                follow(q.cell, q.line, placement.to_world(q.line.origin),
                       placement.to_world_direction(q.line.direction), piece_left(q.line.handle));
            }
        }
        in.write(folder + "/ask.reach.in.npy");
        in_reals.write(folder + "/ask.reach.in_reals.npy");
        out.write(folder + "/ask.reach.out.npy");
        out_reals.write(folder + "/ask.reach.out_reals.npy");
    }

}  // namespace bolt::written
