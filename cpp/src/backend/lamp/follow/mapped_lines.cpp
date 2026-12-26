#include "../follow.hpp"
#include "keys.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/query_counts.hpp"

namespace bolt {
    namespace lamp_detail {

        namespace {

            // Where the line from o along d enters the region of `cell`: the carrier's own
            // arithmetic (the same planes in the world, the same slab rule); a line that
            // starts inside the region enters it at its start through the face of the
            // slab rule, as the carrier takes it (Carrier::first_region). False: the line
            // does not enter it.
            bool region_entry(const UnifiedCell& cell, Vec3 o, Vec3 d, Follower::Entry* out) {
                auto* counts = query_counts();
                if (counts) {
                    ++counts->entry_plane.traces;
                }
                constexpr Real INF = std::numeric_limits<Real>::infinity();
                Real t_in = -INF, t_out = INF;
                int f_in = -1;
                for (std::size_t f = 0; f < cell.geometry.faces.size(); ++f) {
                    if (counts) {
                        ++counts->entry_plane.tests;
                    }
                    const FaceGeometry& g = cell.geometry.faces[f];
                    const Vec3 point = cell.placement.to_world(g.origin);
                    const Vec3 normal = cell.placement.to_world_direction(g.normal());
                    const Real dn = dot(d, normal);
                    const Real ahead = dot(point - o, normal);
                    if (dn == 0.0) {
                        if (ahead < 0.0) {
                            return false;
                        }
                        continue;
                    }
                    const Real s = ahead / dn;
                    if (dn < 0.0) {
                        if (s > t_in) {
                            t_in = s;
                            f_in = static_cast<int>(f);
                        }
                    } else {
                        t_out = std::min(t_out, s);
                    }
                }
                if (f_in < 0 || !(t_out > std::max<Real>(t_in, 0.0))) {
                    return false;
                }
                out->t = std::max<Real>(t_in, 0.0);
                out->face = f_in;
                return true;
            }

        }  // namespace

        void Follower::emission_crossing(int source, Vec3 origin, Vec3 direction, Colour weight) {
            if (tally_ || source < 0 || source >= carrier_.count()) {
                return;
            }
            const UnifiedCell& cell = carrier_.cell(source);
            if (!cell.geometry.has_region()) {
                return;
            }
            const Vec3 o = cell.placement.to_local(origin), d = cell.placement.to_local_direction(direction);
            for (std::size_t f = 0; f < cell.geometry.faces.size(); ++f) {
                const FaceGeometry& face = cell.geometry.faces[f];
                const Vec3 m = face.normal();
                const Real near = numerics().pencil_distance_round * (length(o) + length(face.origin));
                if (std::abs(dot(o - face.origin, m)) <= near && dot(d, m) > 0.0) {
                    // On the face and outward: the line leaves the cell at its origin.
                    const Vec2 st = face.coords(o);
                    const int out = locators_[static_cast<std::size_t>(source)]->find(static_cast<int>(f), st, d);
                    if (out >= 0) {
                        cross(scene_.numbering
                                  .out_global[static_cast<std::size_t>(source)][static_cast<std::size_t>(out)],
                              weight);
                    }
                    return;
                }
            }
        }

        Follower::Entry Follower::map_entry(int hit_cell, Vec3 origin, Vec3 direction) const {
            Entry e;
            if (hit_cell >= 0 && carrier_.cell(hit_cell).geometry.has_region()) {
                region_entry(carrier_.cell(hit_cell), origin, direction, &e);
            }
            return e;
        }

        Real Follower::follow_hit(int source, Colour weight, Vec3 origin, Vec3 direction, int hit_cell,
                                  std::uint64_t key, const Entry& e, const LatticeBeam* beam) {
            ledger_.lines += 1;
            ledger_.pencil_points += 1;
            ledger_.emitted = ledger_.emitted + weight;
            if (!(largest(weight) > 0.0)) {
                return -1.0;
            }
            emission_crossing(source, origin, direction, weight);
            Packet p;
            p.weight = weight;
            p.key = key;
            p.cut_at = numerics().walk_cut_weight * largest(weight);
            p.point = origin;
            p.direction = direction;
            p.source = source;
            if (beam != nullptr) {
                // The section at the line's origin; it is advanced to wherever the line is resumed.
                p.beam_u = beam->u;
                p.beam_v = beam->v;
                p.beam_growth_u = beam->growth_u;
                p.beam_growth_v = beam->growth_v;
            }
            if (hit_cell < 0) {
                ledger_.sink = ledger_.sink + weight;
                return std::numeric_limits<Real>::infinity();
            }
            const UnifiedCell& cell = carrier_.cell(hit_cell);
            if (e.face < 0) {
                // The map named a cell the line does not enter (or one with no region):
                // the line is walked from its origin, as without the map.
                ++ledger_.dispatched;
                ledger_.pencil_fallbacks += 1;
                p.at = Packet::At::EMPTY;
                p.cell = -1;
                run(p);
                return -1.0;
            }
            p.cell = hit_cell;
            p.at = Packet::At::ENTER;
            p.face = e.face;
            p.point = origin + e.t * direction;
            advance_beam(&p, origin);
            p.st = cell.geometry.faces[static_cast<std::size_t>(e.face)].coords(cell.placement.to_local(p.point));
            ++ledger_.dispatched;
            run(p, e.hint);
            return e.t;
        }

        // A5 (docs/implementation/read.md 7.2). A line of a lattice cell's corner, followed through its
        // turning events to its landing, and nothing booked.
        namespace {

            // A receiver that only counts the rows an answer writes.
            class CountRows : public Receiver {
            public:
                void add(const Unknown&, Colour) override { ++calls; }
                long calls = 0;
            };

        }  // namespace

        int Follower::first_cell(Vec3 origin, Vec3 direction, int start_cell, std::uint64_t key) const {
            // The walk counts into its argument without a test: a count of its own here.
            PencilCounts walked;
            const PencilHit hit = meet_by_lines(carrier_, origin, direction, start_cell, key, &walked, nullptr, true);
            int cell = hit.kind == PencilHit::Kind::NONE ? -1 : hit.cell;
            if (cell >= 0 && !carrier_.cell(cell).geometry.has_region()) {
                cell = -1;
            }
            return cell;
        }

        Landing Follower::probe_hit(Colour weight, Vec3 origin, Vec3 direction, int source, int hit_cell,
                                    std::uint64_t key, const Entry& e) {
            Landing out;
            if (e.face < 0 || !(largest(weight) > 0.0)) {
                return out;
            }
            const UnifiedCell& first = carrier_.cell(hit_cell);
            // The probe leaves no trace: the ledger is as it was after it.
            LampLedger saved = ledger_;
            Packet p;
            p.weight = weight;
            p.key = key;
            p.cut_at = numerics().walk_cut_weight * largest(weight);
            p.direction = direction;
            p.source = source;
            p.cell = hit_cell;
            p.at = Packet::At::ENTER;
            p.face = e.face;
            p.point = origin + e.t * direction;
            p.st = first.geometry.faces[static_cast<std::size_t>(e.face)].coords(first.placement.to_local(p.point));
            // ONE line of each event, drawn by the key: the corners of one cell draw alike.
            p.one_line = true;
            const int limit = counts_.max_steps + counts_.max_events + 2;
            for (int guard = 0; guard < limit; ++guard) {
                if (p.at == Packet::At::SINK || !(largest(p.weight) > 0.0) || largest(p.weight) <= p.cut_at ||
                    p.events >= counts_.max_events || p.steps >= counts_.max_steps) {
                    break;
                }
                p.steps += 1;
                const UnifiedCell& c = carrier_.cell(p.cell);
                if (!c.rays.present() || c.declaration.gives == Gives::FIELD_ONLY) {
                    break;
                }
                const std::uint64_t answer_key =
                    mix64(p.key ^ KEY_STEP ^ mix64(static_cast<std::uint64_t>(p.cell) + 1));
                Line line;
                line.carries = Line::Carries::LIGHT;
                line.weight = p.weight;
                line.key = answer_key;
                line.rows = true;
                line.direction = c.placement.to_local_direction(p.direction);
                switch (p.at) {
                    case Packet::At::ENTER:
                        line.start = Line::Start::ENTER;
                        line.face = p.face;
                        line.st = p.st;
                        if (p.steps == 1) {
                            line.visibility_hint = e.hint;
                        }
                        break;
                    case Packet::At::LEAVE:
                        line.start = Line::Start::LEAVE;
                        line.handle = p.handle;
                        line.origin = c.placement.to_local(p.point);
                        break;
                    default:
                        line.start = Line::Start::INSIDE;
                        line.origin = c.placement.to_local(p.point);
                        break;
                }
                CountRows rows;
                if (p.steps == 1 || p.at == Packet::At::LEAVE) {
                    ++saved.dispatched;
                }
                const Answer a = c.rays.answer(line, rows);
                if (a.kind == Answer::Kind::PASS) {
                    if (!continues_straight(line, a.direction)) {
                        note_turn(&p, p.cell);
                        p.direction = c.placement.to_world_direction(a.direction);
                    }
                    p.point = c.placement.to_world(a.point);
                    p.weight = a.weight;
                    leave(&p, a.face, a.st);
                    continue;
                }
                if (a.kind != Answer::Kind::EVENT) {
                    break;
                }
                if (rows.calls > 0) {
                    // The landing: the first event that writes a row.
                    out.ok = true;
                    out.cell = p.cell;
                    out.piece = a.visibility.key;
                    out.point = c.placement.to_world(a.visibility.point);
                    out.normal = c.placement.to_world_direction(a.visibility.geometric_normal);
                    out.direction = p.direction;
                    out.weight = p.weight;
                    out.inside = a.distance;
                    out.packet = p;
                    break;
                }
                if (!c.rays.line || a.lines < 1) {
                    break;
                }
                // An event with no row: its ray lines (one is drawn); a field-law line that goes
                // on is not a turn (the probe is not followed on).
                const LineDraw field_law =
                    c.rays.line(a.handle, a.lines,
                                Vec2{keyed_uniform(counts_.stream, 0, answer_key, PURPOSE_LINE + 2 * a.lines),
                                     keyed_uniform(counts_.stream, 0, answer_key, PURPOSE_LINE + 2 * a.lines + 1)});
                if (largest(p.weight * field_law.weight) > 0.0) {
                    break;
                }
                std::vector<Packet> children;
                for (int i = 0; i < a.lines; ++i) {
                    const std::uint64_t purpose = PURPOSE_LINE + 2 * i;
                    const Vec2 u{keyed_uniform(counts_.stream, 0, answer_key, purpose),
                                 keyed_uniform(counts_.stream, 0, answer_key, purpose + 1)};
                    const LineDraw d = c.rays.line(a.handle, i, u);
                    if (!(largest(p.weight * d.weight) > 0.0)) {
                        continue;
                    }
                    Packet child = p;
                    child.at = Packet::At::LEAVE;
                    child.point = c.placement.to_world(d.origin);
                    const bool straight = continues_straight(line, d.direction);
                    child.direction = straight ? p.direction : c.placement.to_world_direction(d.direction);
                    if (!straight) {
                        note_turn(&child, p.cell);
                    }
                    child.handle = a.handle;
                    child.weight = p.weight * d.weight;
                    child.events = p.events + 1;
                    child.key = mix64(answer_key ^ (KEY_LINE * (i + 1)));
                    children.push_back(std::move(child));
                }
                if (children.empty()) {
                    break;
                }
                Real total = 0.0;
                for (const Packet& child : children) {
                    total += largest(child.weight);
                }
                Real u = total * keyed_uniform(counts_.stream, 0, answer_key, PURPOSE_ONE_LINE);
                std::size_t k = 0;
                for (; k + 1 < children.size(); ++k) {
                    if (u < largest(children[k].weight)) {
                        break;
                    }
                    u -= largest(children[k].weight);
                }
                Packet one = std::move(children[k]);
                one.weight = (total / largest(one.weight)) * one.weight;
                p = std::move(one);
            }
            ledger_ = saved;
            return out;
        }

        bool Follower::lay_quad(int source, Vec3 origin, Vec3 direction, Colour power, const Landing land[4]) {
            const Landing& A = land[0];
            for (int k = 1; k < 4; ++k) {
                const Landing& L = land[k];
                if (L.cell != A.cell || L.piece != A.piece || L.packet.turns != A.packet.turns ||
                    L.packet.longer != A.packet.longer || L.packet.events != A.packet.events ||
                    !(dot(L.normal, A.normal) > 0.0)) {
                    return false;
                }
            }
            // Not folded: the two triangles of the quad (corners in order) are turned the same way
            // about the piece's normal (a degenerate one, a line or a point, is not folded).
            const Vec3 n = A.normal;
            const Real o1 = dot(n, bolt::cross(land[1].point - A.point, land[2].point - A.point));
            const Real o2 = dot(n, bolt::cross(land[2].point - A.point, land[3].point - A.point));
            if (o1 * o2 < 0.0) {
                return false;
            }
            const Vec3 centroid = 0.25 * (land[0].point + land[1].point + land[2].point + land[3].point);
            Real extent = 0.0;
            Real inside = std::numeric_limits<Real>::infinity();
            Colour arriving{};
            for (int k = 0; k < 4; ++k) {
                extent = std::max<Real>(extent, 2.0 * length(land[k].point - centroid));
                inside = std::min(inside, land[k].inside);
                arriving = arriving + 0.25 * land[k].weight;
            }
            // The sub-lines start ahead of the event by half the least flight the corners had
            // inside the cell (inside it): a corner that met the piece at its entry has none.
            if (!(inside > 0.0)) {
                return false;
            }
            const Real back = 0.5 * inside;
            // k from the quad's extent against the landing piece's side.
            const UnifiedCell& cell = carrier_.cell(A.cell);
            Real side = extent;
            // The lent triangle whose key is the landing's (a key is not a place in the list).
            for (const LentTriangle& lt : cell.abilities.triangles) {
                if (lt.key != static_cast<std::uint64_t>(A.piece)) {
                    continue;
                }
                const Real area = 0.5 * length(bolt::cross(lt.p[1] - lt.p[0], lt.p[2] - lt.p[0]));
                if (area > 0.0) {
                    side = std::sqrt(area);
                }
                break;
            }
            int k = 1;
            if (extent > 0.0 && side > 0.0) {
                k = static_cast<int>(std::ceil(extent / (side / numerics().quad_points_per_piece)));
            }
            k = std::clamp(k, 1, static_cast<int>(numerics().quad_k_max));
            // The whole power is the cell's, as the corners carried it (what the turns took off
            // is booked): none is made at a caustic, the quad says only where.
            ledger_.emitted = ledger_.emitted + power;
            ledger_.lines += static_cast<long>(k) * k;  // the sub-lines walked below, one each
            ledger_.pencil_points += 1;
            ledger_.absorbed = ledger_.absorbed + (power - arriving);
            emission_crossing(source, origin, direction, power);
            const Real share = 1.0 / static_cast<Real>(k * k);
            for (int m = 0; m < k; ++m) {
                for (int q = 0; q < k; ++q) {
                    const Real u = (m + 0.5) / static_cast<Real>(k), v = (q + 0.5) / static_cast<Real>(k);
                    const Real wa = (1.0 - u) * (1.0 - v), wb = u * (1.0 - v), wc = u * v, wd = (1.0 - u) * v;
                    const Vec3 x = wa * land[0].point + wb * land[1].point + wc * land[2].point + wd * land[3].point;
                    const Vec3 d = normalize(wa * land[0].direction + wb * land[1].direction + wc * land[2].direction +
                                             wd * land[3].direction);
                    Packet p = A.packet;
                    p.at = Packet::At::INSIDE;
                    p.cell = A.cell;
                    p.point = x - back * d;
                    p.direction = d;
                    p.weight = share * arriving;
                    p.mixed = false;
                    p.held = false;
                    p.visit_mixed = false;
                    p.one_line = false;
                    p.first_visit = false;
                    p.key = mix64(A.packet.key ^ mix64(static_cast<std::uint64_t>(m * k + q) + 1));
                    ++ledger_.dispatched;
                    run(p);
                }
            }
            return true;
        }

        void Follower::lay_region(int source, Colour power, std::uint64_t key, const LatticeLines& lines, Real a0,
                                  Real a1, Real b0, Real b1, int depth) {
            const Real ca[4] = {a0, a1, a1, a0}, cb[4] = {b0, b0, b1, b1};
            Landing land[4];
            bool all = true;
            for (int k = 0; k < 4; ++k) {
                const std::pair<Vec3, Vec3> l = lines.line(ca[k], cb[k]);
                const int hit = first_cell(l.first, l.second, lines.start_cell(l.first), key);
                land[k] = probe_hit(power, l.first, l.second, source, hit, key, map_entry(hit, l.first, l.second));
                all = all && land[k].ok;
            }
            const std::pair<Vec3, Vec3> middle = lines.line(0.5 * (a0 + a1), 0.5 * (b0 + b1));
            if (all && lay_quad(source, middle.first, middle.second, power, land)) {
                ledger_.quads += 1;
                return;
            }
            if (depth < static_cast<int>(numerics().quad_split_depth)) {
                ledger_.quad_splits += 1;
                const Real am = 0.5 * (a0 + a1), bm = 0.5 * (b0 + b1);
                const Real sa[4][2] = {{a0, am}, {am, a1}, {a0, am}, {am, a1}};
                const Real sb[4][2] = {{b0, bm}, {b0, bm}, {bm, b1}, {bm, b1}};
                Real density[4], total = 0.0;
                for (int s = 0; s < 4; ++s) {
                    density[s] = lines.density(0.5 * (sa[s][0] + sa[s][1]), 0.5 * (sb[s][0] + sb[s][1]));
                    total += density[s];
                }
                for (int s = 0; s < 4; ++s) {
                    // Four zero densities (a cell the measure does not reach): equal shares.
                    const Real share = total > 0.0 ? density[s] / total : Real(0.25);
                    lay_region(source, share * power, key, lines, sa[s][0], sa[s][1], sb[s][0], sb[s][1], depth + 1);
                }
                return;
            }
            // Below the depth: the part's centre line, as a point.
            ledger_.quad_points += 1;
            const std::pair<Vec3, Vec3> l = lines.line(0.5 * (a0 + a1), 0.5 * (b0 + b1));
            LatticeBeam leaf_beam;
            if (lines.beam) {
                leaf_beam = lines.beam(a0, a1, b0, b1);
            }
            const int hit = first_cell(l.first, l.second, lines.start_cell(l.first), key);
            follow_hit(source, power, l.first, l.second, hit, key, map_entry(hit, l.first, l.second), &leaf_beam);
        }

        bool Follower::lay_lattice_cell(int source, Colour power, std::uint64_t key, const LatticeLines& lines, Real a0,
                                        Real a1, Real b0, Real b1, int centre_hit, Vec3 centre_origin,
                                        Vec3 centre_direction, const Entry& entry) {
            const Landing centre = probe_hit(power, centre_origin, centre_direction, source, centre_hit, key, entry);
            if (!centre.ok || (centre.packet.turns.empty() && !centre.packet.longer)) {
                return false;
            }
            lay_region(source, power, key, lines, a0, a1, b0, b1, 0);
            return true;
        }

        void Follower::cross_first(const PencilCrossing* from, const PencilCrossing* to, int hit_cell, Real limit,
                                   Vec3 direction, Colour weight) {
            // The faces at the distance the line enters the cell it was resumed in (the
            // neighbour's face it leaves by) differ by rounding relative to that distance, the
            // line's own length scale; there is no length in the scene's units.
            const Real allowed = limit * (1.0 + numerics().pencil_distance_round);
            for (const PencilCrossing* c = from; c != to; ++c) {
                // The line's own emission on a face of its cell (a crossing at distance 0) is
                // counted by emission_crossing, not here.
                const Real at_origin = numerics().pencil_distance_round * (std::isfinite(limit) ? limit : Real(0.0));
                if (c->cell == hit_cell || c->distance > allowed || (!c->entering && c->distance <= at_origin)) {
                    continue;
                }
                const UnifiedCell& cell = carrier_.cell(c->cell);
                if (!cell.rays.present() || cell.declaration.gives == Gives::FIELD_ONLY) {
                    continue;
                }
                const int entry = locators_[static_cast<std::size_t>(c->cell)]->find(
                    c->face, c->st, cell.placement.to_local_direction(direction));
                if (entry < 0) {
                    continue;
                }
                const EntryNumbering& n = scene_.numbering;
                ledger_.crossings += 1;
                cross(c->entering ? n.in_global[static_cast<std::size_t>(c->cell)][static_cast<std::size_t>(entry)]
                                  : n.out_global[static_cast<std::size_t>(c->cell)][static_cast<std::size_t>(entry)],
                      weight);
            }
        }

    }  // namespace lamp_detail
}  // namespace bolt
