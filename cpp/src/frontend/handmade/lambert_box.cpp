#include "bolt/frontend/handmade/lambert_box.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

#include "box_cell.hpp"

namespace bolt {

    using namespace detail;

    namespace {

        // The face opposite to f in the box's order (2 a: minus side, 2 a + 1: plus side of axis a). The two have
        // the same axes and the same lowest corner, so facing points have the same coordinates.
        int opposite(int f) {
            return f ^ 1;
        }

        bool some(Colour c) {
            return c.x > 0.0 || c.y > 0.0 || c.z > 0.0;
        }

        Real mean(Colour c) {
            return (c.x + c.y + c.z) / 3.0;
        }

        // The event's record: the point, its piece and its face.
        Handle pack_event(Vec2 st, int piece, int face) {
            Handle h = pack(st, piece);
            h.word[3] = static_cast<std::uint64_t>(face);
            return h;
        }
        int handle_face(const Handle& h) {
            return static_cast<int>(h.word[3]);
        }

        struct Body {
            std::shared_ptr<const Box> box;
            LambertFaces faces;

            const FaceGeometry& face(int f) const { return box->geometry.faces[static_cast<std::size_t>(f)]; }
            int piece_at(int f, Vec2 st) const {
                const int in = box->locator.find(f, st, -1.0 * face(f).normal());
                return in < 0 ? -1 : box->entries.in_ref[static_cast<std::size_t>(in)].piece;
            }
            // The share of the light, by the channels' mean, that stays on the side it came from.
            Real reflected_share() const {
                const Real r = mean(faces.reflect), t = mean(faces.transmit);
                return r + t > 0.0 ? r / (r + t) : Real(1.0);
            }
        };

        // The row of one side of the event: `share` of the light leaves by, or is read from, the piece.
        void side_row(const Body& b, int piece, Colour share, Line::Carries carries, Receiver& row) {
            if (piece < 0 || !some(share)) {
                return;
            }
            const int KK = b.box->geometry.K * b.box->geometry.K;
            const CellEntries& e = b.box->entries;
            const std::size_t p = static_cast<std::size_t>(piece);
            const bool light = carries == Line::Carries::LIGHT;
            const EntryGroup g = light ? e.out_group[p] : e.in_group[p];
            const Real scale = light ? 1.0 / KK : 1.0 / (PI * e.pieces[p].area);
            for (int k = 0; k < g.count; ++k) {
                row.add({{light ? SetKind::OUT : SetKind::IN, 0}, g.first + k}, scale * share);
            }
        }

        Answer answer_of(const Body& b, const Line& line, Receiver& row) {
            if (line.start == Line::Start::LEAVE) {
                Trace t;
                const int entered = handle_face(line.handle);
                const bool same = dot(line.direction, b.face(entered).normal()) > 0.0;
                t.face = same ? entered : opposite(entered);
                t.st = handle_st(line.handle);
                t.point = b.face(t.face).point(t.st);
                t.direction = line.direction;
                return passed(t, line.weight);
            }
            if (line.start != Line::Start::ENTER || !b.faces.lit[static_cast<std::size_t>(line.face)]) {
                return ended(0.0);
            }
            const FaceGeometry& f = b.face(line.face);
            const int piece = b.piece_at(line.face, line.st);
            side_row(b, piece, line.weight * b.faces.reflect, line.carries, row);
            if (some(b.faces.transmit)) {
                side_row(b, b.piece_at(opposite(line.face), line.st), line.weight * b.faces.transmit, line.carries,
                         row);
            }
            Answer a;
            a.kind = Answer::Kind::EVENT;
            a.distance = 0.0;
            a.point = f.point(line.st);
            a.handle = pack_event(line.st, piece, line.face);
            a.lines = 0;
            if (some(b.faces.emit)) {
                a.value = line.weight * b.faces.emit;
            }
            a.visibility = {a.point, f.normal(), f.normal(), 1, static_cast<std::uint64_t>(std::max(piece, 0))};
            return a;
        }

        LineDraw line_of(const Body& b, const Handle& h, Vec2 u) {
            const int entered = handle_face(h);
            const Real p = b.reflected_share();
            const bool same = u.x < p;
            const int f = same ? entered : opposite(entered);
            const Vec2 v{same ? u.x / p : (u.x - p) / (1.0 - p), u.y};
            const Real chosen = same ? p : 1.0 - p;
            LineDraw d;
            d.origin = b.face(f).point(handle_st(h));
            d.direction = face_square_direction(b.face(f).frame(), v, true);
            d.weight = (1.0 / chosen) * (same ? b.faces.reflect : b.faces.transmit);
            d.density = chosen * dot(d.direction, b.face(f).normal()) / PI;
            return d;
        }

        KernelValue kernel_of(const Body& b, const Handle& h, const Toward& to) {
            const FaceGeometry& f = b.face(handle_face(h));
            const Vec3 p = f.point(handle_st(h));
            KernelValue k;
            k.leaving = leaving_segment(*b.box, p, to);
            k.leaving.face = handle_face(h);
            k.leaving.st = handle_st(h);
            const Real cosine = dot(k.leaving.direction, f.normal());
            if (cosine > 0.0) {
                k.value = (cosine / PI) * b.faces.reflect;
                k.density = cosine / PI;
            }
            return k;
        }

        // The operator in closed form: a piece's light leaves evenly over the squares, `reflect` by the piece
        // itself and `transmit` by the opposite pieces in the share of the piece that faces each.
        FieldPart field_of(const Body& b, const CellEntries& e) {
            std::vector<int> rows, cols, group_of_column;
            std::vector<Colour> vals;
            for (const EntryRef& r : e.in_ref) {
                group_of_column.push_back(r.piece);
            }
            const auto lay = [&](std::size_t from, std::size_t to, Colour share) {
                const EntryGroup in = e.in_group[from], out = e.out_group[to];
                for (int i = 0; i < in.count; ++i) {
                    for (int o = 0; o < out.count; ++o) {
                        rows.push_back(out.first + o);
                        cols.push_back(in.first + i);
                        vals.push_back((1.0 / out.count) * share);
                    }
                }
            };
            for (std::size_t p = 0; p < e.pieces.size(); ++p) {
                if (!b.faces.lit[static_cast<std::size_t>(e.pieces[p].face)]) {
                    continue;
                }
                if (some(b.faces.reflect)) {
                    lay(p, p, b.faces.reflect);
                }
                for (std::size_t q = 0; some(b.faces.transmit) && q < e.pieces.size(); ++q) {
                    if (e.pieces[q].face != opposite(e.pieces[p].face)) {
                        continue;
                    }
                    const Real facing = area(intersect(e.pieces[p].polygons, e.pieces[q].polygons));
                    if (facing > 0.0) {
                        lay(p, q, (facing / area(e.pieces[p].polygons)) * b.faces.transmit);
                    }
                }
            }
            Block block;
            block.from = {SetKind::IN, 0};
            block.to = {SetKind::OUT, 0};
            block.payload = make_sparse_block(rows, cols, vals, group_of_column, static_cast<int>(e.pieces.size()));
            FieldPart part;
            part.blocks.push_back(std::move(block));
            return part;
        }

        void give_source(UnifiedCell& cell, const std::shared_ptr<const Body>& body, Vec3 half) {
            const Colour radiance = body->faces.emit;
            // The faces that emit, with the areas summed up to each.
            std::vector<int> emitting;
            std::vector<Real> up_to;
            Real total = 0.0;
            for (int f = 0; f < 6; ++f) {
                if (!body->faces.lit[static_cast<std::size_t>(f)]) {
                    continue;
                }
                const FaceGeometry& g = body->face(f);
                emitting.push_back(f);
                total += g.scale();
                up_to.push_back(total);
                AnalyticEmitter em;
                for (const Vec2 c : {Vec2{0.0, 0.0}, Vec2{1.0, 0.0}, Vec2{1.0, 1.0}, Vec2{0.0, 1.0}}) {
                    em.vertices.push_back(g.point(c));
                }
                if (g.hand < 0) {
                    std::reverse(em.vertices.begin(), em.vertices.end());
                }
                em.normal = g.normal();
                em.radiance = radiance;
                cell.abilities.emitters.push_back(em);
            }
            const Colour power = (PI * total) * radiance;
            cell.abilities.set(Ability::ANALYTIC_SOURCE);
            cell.source.analytic_count = static_cast<int>(emitting.size());
            cell.source.bounds = {-1.0 * half, half, body->face(emitting.front()).normal(),
                                  emitting.size() == 1 ? Real(1.0) : Real(-1.0), power};
            // A place on the emitting faces, even in area, from two numbers.
            const auto place = [emitting, up_to, total](Vec2 u) {
                const Real a = u.x * total;
                std::size_t k = 0;
                while (k + 1 < up_to.size() && a >= up_to[k]) {
                    ++k;
                }
                const Real from = k == 0 ? Real(0.0) : up_to[k - 1];
                return std::pair<int, Vec2>{emitting[k], {std::min<Real>(1.0, (a - from) / (up_to[k] - from)), u.y}};
            };
            cell.source.emit = [body, place, power](int, int of, Vec2 u, Vec2 v) {
                const auto [f, st] = place(u);
                Line l;
                l.start = Line::Start::INSIDE;
                l.carries = Line::Carries::LIGHT;
                l.face = f;
                l.st = st;
                l.origin = body->face(f).point(st);
                l.direction = face_square_direction(body->face(f).frame(), v, true);
                l.weight = (1.0 / of) * power;
                return l;
            };
            cell.source.toward = [body, place, total, radiance](Vec3 x, Vec2 u) {
                const auto [f, st] = place(u);
                SourceToward t;
                t.point = body->face(f).point(st);
                t.normal = body->face(f).normal();
                t.reachable = true;
                t.radiance = dot(x - t.point, t.normal) > 0.0 ? radiance : Colour{};
                t.density = 1.0 / total;
                t.measure = DensityMeasure::AREA;
                return t;
            };
            if (body->faces.source_by_lines) {
                cell.declaration.source = SourceAsks::RAYS;
                return;
            }
            cell.abilities.set(Ability::SOURCE_FIELD);
            cell.callbacks.express_source = [body, radiance](const CellEntries& e) {
                SourceVector v;
                v.set = {SetKind::OUT, 0};
                v.values.assign(static_cast<std::size_t>(e.out_count()), Colour{});
                for (std::size_t o = 0; o < v.values.size(); ++o) {
                    const int f = e.pieces[static_cast<std::size_t>(e.out_ref[o].piece)].face;
                    if (body->faces.lit[static_cast<std::size_t>(f)]) {
                        v.values[o] = e.out_measure[o] * radiance;
                    }
                }
                return std::vector<SourceVector>{v};
            };
        }

    }  // namespace

    HandmadeCell lambert_box(Vec3 half, int n, int K, const LambertFaces& faces) {
        const Colour sum = faces.reflect + faces.transmit;
        if (!(sum.x <= 1.0 && sum.y <= 1.0 && sum.z <= 1.0)) {
            throw std::invalid_argument("lambert box: reflect and transmit sum to more than 1");
        }
        std::shared_ptr<const Box> box;
        HandmadeCell h = shell(half, n, K, -1, &box);
        int mask = 0;
        for (std::size_t f = 0; f < faces.lit.size(); ++f) {
            if (faces.lit[f]) {
                mask |= 1 << f;
                h.cell.geometry.faces[f].footprint = {h.cell.geometry.faces[f].polygon};
            }
        }
        mask |= faces.source_by_lines ? 1 << faces.lit.size() : 0;
        const auto body = std::make_shared<const Body>(Body{box, faces});
        const Colour r = faces.reflect, t = faces.transmit, e = faces.emit;
        h.cell.declaration.content =
            content_id(9, *box, {static_cast<Real>(mask), r.x, r.y, r.z, t.x, t.y, t.z, e.x, e.y, e.z});
        h.cell.declaration.gives = Gives::BOTH;
        h.cell.rays.answer = [body](const Line& line, Receiver& row) { return answer_of(*body, line, row); };
        h.cell.rays.line = [body](const Handle& hd, int, Vec2 u) { return line_of(*body, hd, u); };
        if (!some(t)) {
            h.cell.abilities.set(Ability::ANALYTIC_KERNEL);
            h.cell.abilities.albedo = [r](const Handle&) { return r; };
            h.cell.rays.kernel = [body](const Handle& hd, const Toward& to) { return kernel_of(*body, hd, to); };
        }
        h.cell.rays.transmit = [box](const LineSegment& s) { return visibility_of(crosses_body(*box, s)); };
        h.cell.callbacks.express = [box, body](const CellEntries& entries) {
            box->rebind(entries);
            return field_of(*body, entries);
        };
        h.cell.field = field_of(*body, h.entries);
        h.field_rays.assign(static_cast<std::size_t>(h.entries.in_count()), 0);
        if (std::find(faces.lit.begin(), faces.lit.end(), true) != faces.lit.end() && some(e)) {
            give_source(h.cell, body, half);
        }
        return h;
    }

}  // namespace bolt
