#include "bolt/frontend/group/group_cell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <mutex>
#include <memory>
#include <stdexcept>
#include <utility>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/common/region_cell.hpp"
#include "bolt/scene/types.hpp"
#include "group_lines.hpp"

namespace bolt {

    using namespace group_detail;

    namespace {

        // What a number of an answer decides, with the line's key.
        enum Purpose : std::uint64_t { PURPOSE_STRAIGHT = 1, PURPOSE_OUT, PURPOSE_PLACE_S, PURPOSE_PLACE_T };

        // From so many widths of the box on one direction stands for all places of a face.
        constexpr Real FAR = 4;

        struct Group {
            CellGeometry geometry;
            std::vector<Frame> frames;
            EntryLattice coarse, fine;
            // By face the middles of the places of the fine lattice.
            std::vector<std::vector<Vec3>> middles;
            // By out-entry of the table, as a private unknown: its measure.
            std::vector<Real> measure;

            Group(CellGeometry g, const GroupCounts& c)
                : geometry(std::move(g)), coarse(geometry, 1, 1), fine(geometry, c.places / c.n, c.directions / c.K) {
                for (std::size_t f = 0; f < geometry.faces.size(); ++f) {
                    frames.push_back(geometry.faces[f].frame());
                    const EntryLattice::Face& lattice = fine.faces[f];
                    std::vector<Vec3>& of = middles.emplace_back();
                    for (int p = 0; p < lattice.nu * lattice.nv; ++p) {
                        of.push_back(geometry.faces[f].point(
                            {(static_cast<Real>(p % lattice.nu) + Real(0.5)) / static_cast<Real>(lattice.nu),
                             (static_cast<Real>(p / lattice.nu) + Real(0.5)) / static_cast<Real>(lattice.nv)}));
                    }
                }
                for (int o = 0; o < coarse.count; ++o) {
                    measure.push_back(coarse.measure(geometry, o));
                }
            }

            std::size_t size() const { return measure.size(); }
            // What the lines found: they are sent when it is first asked for. Who comes meanwhile waits.
            std::function<Counted()> count;
            // The one alike whose lines stand for this one's; empty: its own.
            std::shared_ptr<const Group> first;
            const Counted& counted() const {
                if (first) {
                    return first->counted();
                }
                std::call_once(once_, [this] {
                    counted_ = count();
                    sum_places();
                });
                return counted_;
            }
            // By face and square the largest channel of `shines`, summed up over the places in turn.
            const Real* shines_up_to(std::size_t face, int square) const {
                const EntryLattice::Face& f = fine.faces[face];
                return (first ? first->up_to_ : up_to_).data() + f.first + square * f.nu * f.nv;
            }
            Colour scattered(int out, int in) const {
                return counted().scattered[static_cast<std::size_t>(out) * size() + static_cast<std::size_t>(in)];
            }
            int coarse_at(int face, Vec2 st, Vec3 w) const {
                return coarse.at(face, st, frames[static_cast<std::size_t>(face)], w);
            }
            Real tau(int face, Vec2 st, Vec3 w) const {
                return counted()
                    .tau[static_cast<std::size_t>(fine.at(face, st, frames[static_cast<std::size_t>(face)], w))];
            }
            // The radiance of the lamps inside that leaves there along w having met nothing.
            Colour shines(int face, Vec2 st, Vec3 w) const {
                return counted()
                    .shines[static_cast<std::size_t>(fine.at(face, st, frames[static_cast<std::size_t>(face)], w))];
            }
            bool lit = false;  // whether it has lamps
            // Whether x stands so far beside the box that one direction serves a face.
            bool is_far(Vec3 x) const {
                Real square = 0, side = 0;
                for (int a = 0; a < 3; ++a) {
                    const Real beside = std::max(std::abs(x[a]) - half[a], Real(0));
                    square += beside * beside;
                    side = std::max(side, 2 * half[a]);
                }
                return square >= FAR * FAR * side * side;
            }
            Vec3 half{};
            // What scatters of a line there, over what scatters of its entry on the mean.
            Real scatters(Real tau, int in) const {
                const Real mean = 1 - counted().straight[static_cast<std::size_t>(in)];
                return tau < 1 ? (1 - tau) / mean : Real(0);
            }

        private:
            void sum_places() const {
                if (counted_.shines.empty()) {
                    return;
                }
                up_to_.resize(counted_.shines.size());
                const int squares = fine.K * fine.K;
                for (const EntryLattice::Face& f : fine.faces) {
                    const int places = f.nu * f.nv;
                    for (int q = 0; q < squares; ++q) {
                        Real sum = 0;
                        for (int p = 0; p < places; ++p) {
                            const Colour e = counted_.shines[static_cast<std::size_t>(f.first + p * squares + q)];
                            sum += std::max({e.x, e.y, e.z});
                            up_to_[static_cast<std::size_t>(f.first + q * places + p)] = sum;
                        }
                    }
                }
            }

            mutable std::once_flag once_;
            mutable Counted counted_;
            mutable std::vector<Real> up_to_;
        };

        std::uint64_t bits(Real r) {
            std::uint64_t w = 0;
            std::memcpy(&w, &r, sizeof(Real));
            return w;
        }

        std::uint64_t counts_of(const GroupCounts& c) {
            std::uint64_t h = mix64(0x67726f7570ULL ^ c.stream);
            for (const int n : {c.n, c.K, c.places, c.directions, c.lines, c.max_events, c.one_in}) {
                h = mix64(h ^ mix64(static_cast<std::uint64_t>(n)));
            }
            return h;
        }

        // Equal for groups of equal members in equal places; 0 where a member is its own.
        std::uint64_t content_of(const std::vector<const UnifiedCell*>& members, Vec3 centre, Vec3 half,
                                 const GroupCounts& c) {
            std::uint64_t h = counts_of(c);
            const auto word = [&h](std::uint64_t w) { h = mix64(h ^ mix64(w)); };
            const auto vector = [&](Vec3 v) {
                word(bits(v.x));
                word(bits(v.y));
                word(bits(v.z));
            };
            vector(half);
            for (const UnifiedCell* const member : members) {
                const UnifiedCell& m = *member;
                if (m.declaration.content == 0) {
                    return 0;
                }
                word(m.declaration.content);
                vector(m.placement.origin - centre);
                for (const Vec3 axis : m.placement.axis) {
                    vector(axis);
                }
            }
            return h;
        }

        // Members that stand still, about the middle of their box.
        struct Standing {
            std::vector<const UnifiedCell*> members;
            Vec3 centre{}, half{};
        };

        bool within(Vec3 a, Vec3 b, Real by) {
            return std::max({std::abs(a.x - b.x), std::abs(a.y - b.y), std::abs(a.z - b.z)}) <= by;
        }

        // The content of a member but for what a move of it rounds; 0 where it is its own.
        std::uint64_t form_of(const UnifiedCell& m) {
            return m.declaration.form != 0 ? m.declaration.form : m.declaration.content;
        }

        // Whether one is the other moved, but for the rounding of the move (as with the assets of cells): equal members
        // in equal places, in the same order.
        bool are_alike(const Standing& a, const Standing& b) {
            if (a.members.size() != b.members.size()) {
                return false;
            }
            Real reach = 0;
            for (const Standing* const s : {&a, &b}) {
                for (const Vec3 v : {s->centre, s->half}) {
                    reach = std::max({reach, std::abs(v.x), std::abs(v.y), std::abs(v.z)});
                }
            }
            const Real by = numerics().moved_length * reach;
            if (!within(a.half, b.half, by)) {
                return false;
            }
            for (std::size_t i = 0; i < a.members.size(); ++i) {
                const UnifiedCell &m = *a.members[i], &n = *b.members[i];
                const std::vector<Real>&p = m.declaration.lengths, &q = n.declaration.lengths;
                if (form_of(m) == 0 || form_of(m) != form_of(n) || p.size() != q.size() ||
                    !within(m.placement.origin - a.centre, n.placement.origin - b.centre, by)) {
                    return false;
                }
                for (std::size_t k = 0; k < 3; ++k) {
                    const Vec3 u = m.placement.axis[k], v = n.placement.axis[k];
                    if (u.x != v.x || u.y != v.y || u.z != v.z) {
                        return false;
                    }
                }
                if (m.declaration.content != n.declaration.content &&
                    !std::equal(p.begin(), p.end(), q.begin(),
                                [by](Real x, Real y) { return std::abs(x - y) <= by; })) {
                    return false;
                }
            }
            return true;
        }

        Answer ended() {
            Answer a;
            a.kind = Answer::Kind::ENDED;
            return a;
        }

        // The line goes on straight with the share tau; the rest is a row on what leaves scattered, which is the
        // cell's private unknown: of a line of RADIANCE what is read of it, of a line of LIGHT what it brings to it.
        // Without rows one of the two is drawn.
        Answer answer(const Group& g, const Line& line, Receiver& row) {
            if (line.start != Line::Start::ENTER) {
                throw std::runtime_error("group: a line starts inside a closed group");
            }
            const Vec3 o = g.geometry.faces[static_cast<std::size_t>(line.face)].point(line.st);
            RayExit exit;
            if (!ray_exit(g.geometry, o, line.direction, exit)) {
                return ended();
            }
            const int in = g.coarse_at(line.face, line.st, line.direction);
            // What the lamps inside send back along the line, whichever way it goes on.
            const Colour shines = g.lit && line.carries == Line::Carries::RADIANCE
                                      ? line.weight * g.shines(line.face, line.st, Real(-1) * line.direction)
                                      : Colour{};
            const Real tau = g.tau(line.face, line.st, line.direction), scatters = g.scatters(tau, in);
            Answer a;
            if (!line.rows && !(keyed_uniform(line.key, 0, 0, PURPOSE_STRAIGHT) < tau)) {
                a.kind = Answer::Kind::EVENT;
                a.drawn = true;
                a.point = o;
                a.handle.word[0] = static_cast<std::uint64_t>(in);
                a.handle.carried = 1 / (1 - g.counted().straight[static_cast<std::size_t>(in)]);
                a.visibility.point = o;
                if (std::max({shines.x, shines.y, shines.z}) > 0) {
                    a.value = shines;
                }
                return a;
            }
            if (line.rows && scatters > 0) {
                const Unknown at{{SetKind::PRIVATE, 0}, g.coarse.reversed(in)};
                if (line.carries == Line::Carries::RADIANCE) {
                    row.add(at, (scatters / g.measure[static_cast<std::size_t>(at.index)]) * line.weight);
                } else {
                    for (int out = 0; out < g.coarse.count; ++out) {
                        const Colour share = g.scattered(out, in);
                        if (share.x > 0 || share.y > 0 || share.z > 0) {
                            row.add({at.set, out}, scatters * (line.weight * share));
                        }
                    }
                }
            }
            a.kind = Answer::Kind::PASS;
            a.drawn = !line.rows;
            a.distance = std::max(Real(0), exit.distance);
            a.face = exit.face;
            a.st = exit.st;
            a.point = exit.point;
            a.direction = line.direction;
            a.weight = line.rows ? tau * line.weight : line.weight;
            a.radiance = shines;
            return a;
        }

        // The one line of a scattered event: an out-entry by what the column sends there, a point of it and a
        // direction.
        LineDraw scattered_line(const Group& g, const Handle& handle, Vec2 u) {
            const int in = static_cast<int>(handle.word[0]);
            const auto part = [&](int out) {
                const Colour c = g.scattered(out, in);
                return std::max({c.x, c.y, c.z});
            };
            Real all = 0;
            for (int out = 0; out < g.coarse.count; ++out) {
                all += part(out);
            }
            LineDraw d;
            d.direction = {1, 0, 0};
            if (!(all > 0)) {
                return d;
            }
            Real at = u.x * all;
            int found = -1;
            for (int out = 0; out < g.coarse.count; ++out) {
                const Real p = part(out);
                if (p > 0) {
                    found = out;
                    if (at < p) {
                        break;
                    }
                    at -= p;
                }
            }
            // The rest of the two numbers gives the place and the direction.
            const std::uint64_t key = mix64(bits(u.x)) ^ bits(u.y);
            const auto number = [key](std::uint64_t what) { return keyed_uniform(key, 0, 0, what); };
            const int f = g.coarse.face_of(found), K = g.coarse.K, square = found % (K * K);
            const EntryLattice::Face& lattice = g.coarse.faces[static_cast<std::size_t>(f)];
            const int place = (found - lattice.first) / (K * K);
            const auto within = [](int k, Real v, int n) { return (static_cast<Real>(k) + v) / static_cast<Real>(n); };
            d.origin = g.geometry.faces[static_cast<std::size_t>(f)].point(
                {within(place % lattice.nu, number(PURPOSE_PLACE_S), lattice.nu),
                 within(place / lattice.nu, number(PURPOSE_PLACE_T), lattice.nv)});
            d.direction =
                face_square_direction(g.frames[static_cast<std::size_t>(f)],
                                      {within(square % K, number(PURPOSE_OUT), K), within(square / K, u.y, K)}, true);
            d.weight = (handle.carried * all / part(found)) * g.scattered(found, in);
            return d;
        }

        // A segment that enters the box takes tau where it enters.
        Colour transmit(const Group& g, const LineSegment& s) {
            Real first = 0;
            int face = -1;
            for (std::size_t f = 0; f < g.geometry.faces.size(); ++f) {
                const FaceGeometry& side = g.geometry.faces[f];
                const Vec3 m = side.normal();
                const Real toward = dot(s.direction, m);
                if (toward < 0) {
                    const Real t = dot(side.origin - s.origin, m) / toward;
                    if (face < 0 || t > first) {
                        first = t;
                        face = static_cast<int>(f);
                    }
                }
            }
            if (face < 0 || !crosses_interior(g.geometry, s)) {
                return {1, 1, 1};
            }
            const Vec3 at = s.origin + first * s.direction;
            const Real tau = g.tau(face, g.geometry.faces[static_cast<std::size_t>(face)].coords(at), s.direction);
            return {tau, tau, tau};
        }

        // The light of the lamps inside on given entries: what leaves having met nothing by the fine numbers, on the
        // out-entries; the rest on the private unknown.
        std::vector<SourceVector> express_lamps(const Group& g, const CellEntries& e) {
            const Counted& counted = g.counted();
            std::vector<SourceVector> out;
            if (counted.shines.empty()) {
                return out;
            }
            // By entry of the coarse lattice its flux and the measure of the cell's entries that hold it.
            std::vector<Colour> flux(g.size());
            const int n = g.fine.faces.front().nu / g.coarse.faces.front().nu, k = g.fine.K / g.coarse.K;
            for (std::size_t f = 0; f < g.fine.faces.size(); ++f) {
                const EntryLattice::Face &fine = g.fine.faces[f], &coarse = g.coarse.faces[f];
                const int K = g.fine.K;
                for (int o = fine.first; o < fine.first + fine.nu * fine.nv * K * K; ++o) {
                    const int square = (o - fine.first) % (K * K), place = (o - fine.first) / (K * K);
                    const int to = coarse.first +
                                   (place % fine.nu / n + coarse.nu * (place / fine.nu / n)) * g.coarse.K * g.coarse.K +
                                   square % K / k + g.coarse.K * (square / K / k);
                    Colour& sum = flux[static_cast<std::size_t>(to)];
                    sum = sum + g.fine.measure(g.geometry, o) * counted.shines[static_cast<std::size_t>(o)];
                }
            }
            const int squares = g.coarse.K * g.coarse.K;
            SourceVector straight, scattered;
            straight.set = {SetKind::OUT, 0};
            for (int o = 0; o < e.out_count(); ++o) {
                const EntryRef& ref = e.out_ref[static_cast<std::size_t>(o)];
                const EntryPiece& p = e.pieces[static_cast<std::size_t>(ref.piece)];
                const EntryLattice::Face& f = g.coarse.faces[static_cast<std::size_t>(p.face)];
                const auto own = static_cast<std::size_t>(f.first + (p.iu + f.nu * p.iv) * squares + ref.square);
                straight.values.push_back((e.out_measure[static_cast<std::size_t>(o)] / g.measure[own]) * flux[own]);
            }
            scattered.set = {SetKind::PRIVATE, 0};
            scattered.values = counted.shines_scattered;
            scattered.scattered = true;
            out.push_back(std::move(straight));
            out.push_back(std::move(scattered));
            return out;
        }

        // A place of the box and its light toward a point: the places of the fine lattice that face the point are drawn
        // by what they send there, but for a share drawn evenly, so that none has the chance 0.
        constexpr Real EVENLY = 0.125;
        SourceToward toward(const Group& g, Vec3 x, Vec2 u) {
            SourceToward out;
            out.reachable = true;
            out.measure = DensityMeasure::AREA;
            const std::vector<Colour>& shines = g.counted().shines;
            const int squares = g.fine.K * g.fine.K;
            // Of the faces that x is in front of: what each place sends there, summed up over the places in turn.
            struct Turned {
                std::size_t face = 0;
                int places = 0;
                const Real* up_to = nullptr;
                Real times = 1;  // what the sums are to be multiplied by
                Real area = 0;   // of a place
                Real sends(int p) const { return times * up_to[p]; }
            };
            std::array<Turned, 6> faces;
            thread_local std::vector<Real> sums;
            sums.resize(static_cast<std::size_t>(g.fine.count / squares));
            Real sent = 0, faces_it = 0;
            std::size_t count = 0, used = 0;
            for (std::size_t f = 0; f < g.fine.faces.size(); ++f) {
                const FaceGeometry& face = g.geometry.faces[f];
                const Vec3 normal = face.normal();
                if (!(dot(x - face.origin, normal) > 0)) {
                    continue;
                }
                const EntryLattice::Face& lattice = g.fine.faces[f];
                Turned& t = faces[count++];
                t.face = f;
                t.places = lattice.nu * lattice.nv;
                t.area = face.scale() / static_cast<Real>(t.places);
                faces_it += face.scale();
                // (No nearer than its own size, for its middle stands for all of it.)
                const auto toward_x = [&](Vec3 from, Vec3* w) {
                    const Vec3 to = x - from;
                    const Real r2 = dot(to, to);
                    *w = (1 / std::sqrt(r2)) * to;
                    return dot(*w, normal) * t.area / std::max(r2, t.area);
                };
                Vec3 w;
                if (g.is_far(x)) {
                    t.times = toward_x(face.point({Real(0.5), Real(0.5)}), &w);
                    t.up_to = g.shines_up_to(f, face_square_of(g.frames[f], w, g.fine.K));
                } else {
                    Real sum = 0;
                    t.up_to = sums.data() + used;
                    for (int p = 0; p < t.places; ++p) {
                        const Real by = toward_x(g.middles[f][static_cast<std::size_t>(p)], &w);
                        const Colour e = shines[static_cast<std::size_t>(lattice.first + p * squares +
                                                                         face_square_of(g.frames[f], w, g.fine.K))];
                        sum += std::max({e.x, e.y, e.z}) * by;
                        sums[used++] = sum;
                    }
                }
                sent += t.sends(t.places - 1);
            }
            if (count == 0) {
                return out;
            }
            const Real even = sent > 0 ? EVENLY : Real(1);
            // The chance of the first places of a face, p of them.
            const auto chance_to = [&](const Turned& t, int p) {
                const Real by_light = p > 0 && sent > 0 ? (1 - even) * t.sends(p - 1) / sent : Real(0);
                return by_light + even * static_cast<Real>(p) * t.area / faces_it;
            };
            Real at = u.x;
            std::size_t n = 0;
            for (; n + 1 < count && !(at < chance_to(faces[n], faces[n].places)); ++n) {
                at -= chance_to(faces[n], faces[n].places);
            }
            const Turned& of = faces[n];
            int found = 0;
            for (int end = of.places; end - found > 1;) {
                const int middle = (found + end) / 2;
                (at < chance_to(of, middle) ? end : found) = middle;
            }
            const Real before = chance_to(of, found), held = chance_to(of, found + 1) - before;
            const EntryLattice::Face& lattice = g.fine.faces[of.face];
            const FaceGeometry& face = g.geometry.faces[of.face];
            const Real within = std::clamp((at - before) / held, Real(0), Real(1));
            const Vec2 st{(static_cast<Real>(found % lattice.nu) + within) / static_cast<Real>(lattice.nu),
                          (static_cast<Real>(found / lattice.nu) + u.y) / static_cast<Real>(lattice.nv)};
            out.point = face.point(st);
            out.normal = face.normal();
            out.density = held / of.area;
            const Vec3 to = x - out.point;
            if (dot(to, to) > 0) {
                out.radiance = g.shines(static_cast<int>(of.face), st, normalize(to));
            }
            return out;
        }
        // Of the solid angle from x: at least the even share, over all of the box that can face it, at the nearest it
        // may be.
        Real toward_density_lower(const Group& g, Vec3 x) {
            Real area = 0, nearest = 0;
            for (const FaceGeometry& face : g.geometry.faces) {
                const Real before = dot(x - face.origin, face.normal());
                if (before > 0) {
                    area += face.scale();
                    nearest = std::max(nearest, before);
                }
            }
            return area > 0 ? EVENLY * nearest * nearest / area : Real(0);
        }

        // The operator on given entries: straight through (KEPT), scattered into the private unknown, and that one out.
        // An entry takes the column of the table's entry that holds it; what leaves is shared by area.
        FieldPart express(const Group& g, const CellEntries& e) {
            const int squares = g.coarse.K * g.coarse.K;
            const auto own = [&](const EntryRef& ref) {
                const EntryPiece& p = e.pieces[static_cast<std::size_t>(ref.piece)];
                const EntryLattice::Face& f = g.coarse.faces[static_cast<std::size_t>(p.face)];
                return f.first + (p.iu + f.nu * p.iv) * squares + ref.square;
            };
            std::vector<std::vector<int>> outs(g.size());
            std::vector<Real> held(g.size());
            for (int o = 0; o < e.out_count(); ++o) {
                const auto k = static_cast<std::size_t>(own(e.out_ref[static_cast<std::size_t>(o)]));
                outs[k].push_back(o);
                held[k] += e.out_measure[static_cast<std::size_t>(o)];
            }
            struct Triplets {
                std::vector<int> rows, cols, groups;
                std::vector<Colour> vals;
            };
            const auto block = [&](const Triplets& t, int groups, SetId from, SetId to, Arrival arrival) {
                Block b;
                b.from = from;
                b.to = to;
                b.arrival = arrival;
                b.payload = make_sparse_block(t.rows, t.cols, t.vals, t.groups, groups);
                return b;
            };
            const auto share = [&](std::size_t k, int o) {
                return e.out_measure[static_cast<std::size_t>(o)] / held[k];
            };
            Triplets through, in, leave;
            for (int i = 0; i < e.in_count(); ++i) {
                const EntryRef& ref = e.in_ref[static_cast<std::size_t>(i)];
                const int column = own(ref);
                through.groups.push_back(ref.piece);
                for (int out = 0; out < g.coarse.count; ++out) {
                    const auto k = static_cast<std::size_t>(out);
                    const Real tau = g.counted().through[k * g.size() + static_cast<std::size_t>(column)];
                    for (const int o : outs[k]) {
                        if (tau > 0) {
                            const Real v = tau * share(k, o);
                            through.rows.push_back(o);
                            through.cols.push_back(i);
                            through.vals.push_back({v, v, v});
                        }
                    }
                    const Colour v = g.scattered(out, column);
                    if (v.x > 0 || v.y > 0 || v.z > 0) {
                        in.rows.push_back(out);
                        in.cols.push_back(i);
                        in.vals.push_back(v);
                    }
                }
            }
            in.groups = through.groups;
            for (std::size_t k = 0; k < g.size(); ++k) {
                leave.groups.push_back(0);
                for (const int o : outs[k]) {
                    const Real v = share(k, o);
                    leave.rows.push_back(o);
                    leave.cols.push_back(static_cast<int>(k));
                    leave.vals.push_back({v, v, v});
                }
            }
            const SetId IN{SetKind::IN, 0}, OUT{SetKind::OUT, 0}, PRIVATE{SetKind::PRIVATE, 0};
            const int pieces = static_cast<int>(e.pieces.size());
            FieldPart part;
            part.sets.push_back({"scattered", g.coarse.count, 1});
            for (std::size_t f = 0; f < g.coarse.faces.size(); ++f) {
                const EntryLattice::Face& lattice = g.coarse.faces[f];
                const FaceGeometry& face = g.geometry.faces[f];
                for (int p = 0; p < lattice.nu * lattice.nv; ++p) {
                    PrivatePlace place;
                    place.first = lattice.first + p * squares;
                    place.count = squares;
                    place.surface = static_cast<int>(f);
                    place.at =
                        face.point({(static_cast<Real>(p % lattice.nu) + Real(0.5)) / static_cast<Real>(lattice.nu),
                                    (static_cast<Real>(p / lattice.nu) + Real(0.5)) / static_cast<Real>(lattice.nv)});
                    place.u = g.frames[f].t1;
                    place.v = g.frames[f].t2;
                    place.normal = g.frames[f].m;
                    place.side = std::max(length(face.eu) / static_cast<Real>(lattice.nu),
                                          length(face.ev) / static_cast<Real>(lattice.nv));
                    place.area = face.scale() / static_cast<Real>(lattice.nu * lattice.nv);
                    const int first = static_cast<int>(part.sets.back().places.size()) - p, u = p % lattice.nu,
                              v = p / lattice.nu;
                    for (const auto& [a, b] : {std::pair{u - 1, v}, {u + 1, v}, {u, v - 1}, {u, v + 1}}) {
                        if (a >= 0 && a < lattice.nu && b >= 0 && b < lattice.nv) {
                            place.neighbours.push_back(first + a + b * lattice.nu);
                        }
                    }
                    part.sets.back().places.push_back(place);
                }
            }
            part.blocks.push_back(block(through, pieces, IN, OUT, Arrival::KEPT));
            part.blocks.push_back(block(in, pieces, IN, PRIVATE, Arrival::MIXED));
            part.blocks.push_back(block(leave, 1, PRIVATE, OUT, Arrival::MIXED));
            part.made.lines = g.counted().made.lines;
            part.made.segments = g.counted().made.answers;
            return part;
        }

    }  // namespace

    struct AlikeGroups::State {
        struct Known {
            Standing standing;
            std::shared_ptr<const Group> group;
            std::uint64_t content = 0;
        };
        // By a number of the members' forms and the counts.
        std::map<std::uint64_t, std::vector<Known>> known;
    };

    AlikeGroups::AlikeGroups() : state(std::make_unique<State>()) {
    }
    AlikeGroups::~AlikeGroups() = default;

    UnifiedCell group_when_asked(std::vector<const UnifiedCell*> members, Vec3 lo, Vec3 hi, const GroupCounts& counts,
                                 std::function<GroupMade()>* made, AlikeGroups* alike) {
        const auto divides = [](int a, int b) { return a >= 1 && b >= a && b % a == 0; };
        if (!divides(counts.n, counts.places) || !divides(counts.K, counts.directions) || counts.lines < 1 ||
            counts.max_events < 1 || counts.one_in < 1) {
            throw std::invalid_argument(
                "group: n and K divide the counts of tau, and a line and an event at the least");
        }
        for (const UnifiedCell* const m : members) {
            if (m->source.present() && !m->source.emit) {
                throw std::invalid_argument("group: a member's source has to send lines");
            }
            if (!m->geometry.has_region() || !m->rays.present()) {
                throw std::invalid_argument("group: a member needs a region and a ray part");
            }
        }
        const Region box{
            "group", Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)};
        RegionCell region = region_cell(box, counts.n, counts.K);
        auto group = std::make_shared<Group>(region.geometry, counts);
        Colour power{};
        // No light that leaves unhindered is brighter than the brightest lamp; stated where every lamp states its own.
        Real radiance = 0;
        bool stated = true;
        int pieces = 0;
        for (const UnifiedCell* const m : members) {
            pieces += m->declaration.costs.pieces;
            if (m->source.present()) {
                power = power + m->source.bounds.power;
                Real own = m->source.bounds.radiance;
                for (const AnalyticEmitter& e : m->abilities.emitters) {
                    own = std::max({own, e.radiance.x, e.radiance.y, e.radiance.z});
                }
                stated = stated && own > 0;
                radiance = std::max(radiance, own);
            }
        }
        group->half = box.half;
        group->lit = std::max({power.x, power.y, power.z}) > 0;
        UnifiedCell cell;
        cell.declaration.content = content_of(members, box.centre, box.half, counts);
        if (alike != nullptr && cell.declaration.content != 0) {
            std::uint64_t number = counts_of(counts);
            for (const UnifiedCell* const m : members) {
                number = mix64(number ^ mix64(form_of(*m)));
            }
            std::vector<AlikeGroups::State::Known>& known = alike->state->known[number];
            Standing own{members, box.centre, box.half};
            const auto same =
                std::find_if(known.begin(), known.end(), [&](const auto& k) { return are_alike(k.standing, own); });
            if (same != known.end()) {
                group->first = same->group;
                cell.declaration.content = same->content;
            } else {
                known.push_back({std::move(own), group, cell.declaration.content});
            }
        }
        group->count = [members = std::move(members), self = group.get(), centre = box.centre, counts] {
            return count_lines(Carrier(members), self->geometry, centre, self->coarse, self->fine, counts);
        };
        const std::shared_ptr<const Group> g = std::move(group);
        if (made != nullptr) {
            *made = [g] { return g->counted().made; };
        }
        cell.placement = region.placement;
        cell.geometry = g->geometry;
        cell.abilities.set(Ability::PRIVATE_UNKNOWNS);
        cell.abilities.set(Ability::FIXED_TRANSMISSION);
        cell.abilities.set(Ability::PASSES_IN_PART);
        cell.rays.answer = [g](const Line& line, Receiver& row) { return answer(*g, line, row); };
        cell.rays.line = [g](const Handle& h, int, Vec2 u) { return scattered_line(*g, h, u); };
        cell.rays.transmit = [g](const LineSegment& s) { return transmit(*g, s); };
        cell.callbacks.express = [g](const CellEntries& e) { return express(*g, e); };
        if (g->lit) {
            cell.abilities.set(Ability::SOURCE_FIELD);
            cell.callbacks.express_source = [g](const CellEntries& e) { return express_lamps(*g, e); };
            cell.source.toward = [g](Vec3 x, Vec2 u) { return toward(*g, x, u); };
            cell.source.toward_complete = true;
            cell.source.toward_density_lower = [g](Vec3 x) { return toward_density_lower(*g, x); };
            cell.source.bounds.box_lo = Real(-1) * box.half;
            cell.source.bounds.box_hi = box.half;
            cell.source.bounds.power = power;
            cell.source.bounds.radiance = stated ? radiance : Real(0);
        }
        cell.declaration.gives = Gives::BOTH;
        cell.declaration.costs.max_row_entries = g->coarse.count;
        cell.declaration.costs.pieces = pieces;
        return cell;
    }

    UnifiedCell group_cell(std::vector<UnifiedCell> members, Vec3 lo, Vec3 hi, const GroupCounts& counts,
                           GroupMade* made) {
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& m : members) {
            pointers.push_back(&m);
        }
        std::function<GroupMade()> make;
        UnifiedCell cell = group_when_asked(std::move(pointers), lo, hi, counts, &make, nullptr);
        const GroupMade done = make();
        if (made != nullptr) {
            *made = done;
        }
        return cell;
    }

    std::vector<GroupMade> close_groups(const Scene& scene, const std::string& set, const GroupCounts& counts,
                                        std::vector<UnifiedCell>* cells) {
        constexpr Real FAR = std::numeric_limits<Real>::infinity();
        std::vector<char> taken(cells->size());
        const auto box_of = [](const Region& r, Vec3* lo, Vec3* hi) {
            for (int f = 0; f < r.face_count(); ++f) {
                for (const Vec3 p : r.polygon(f)) {
                    *lo = {std::min(lo->x, p.x), std::min(lo->y, p.y), std::min(lo->z, p.z)};
                    *hi = {std::max(hi->x, p.x), std::max(hi->y, p.y), std::max(hi->z, p.z)};
                }
            }
        };
        std::vector<UnifiedCell> groups;
        std::vector<GroupMade> made;
        for (const RegionGroup& named : scene.groups) {
            if (named.set != set) {
                continue;
            }
            const std::string begins = named.prefix + "/";
            std::vector<UnifiedCell> members;
            std::vector<char> own(scene.regions.size());
            Vec3 lo = FAR * Vec3{1, 1, 1}, hi = Real(-1) * lo;
            for (std::size_t r = 0; r < scene.regions.size(); ++r) {
                if (scene.regions[r].name.rfind(begins, 0) != 0) {
                    continue;
                }
                if (taken[r] != 0) {
                    throw std::invalid_argument("group: the region " + scene.regions[r].name + " is in two groups");
                }
                taken[r] = own[r] = 1;
                members.push_back(std::move((*cells)[r]));
                box_of(scene.regions[r], &lo, &hi);
            }
            if (members.empty()) {
                throw std::invalid_argument("group: no region's name begins with " + begins);
            }
            for (std::size_t r = 0; r < scene.regions.size(); ++r) {
                Vec3 a = FAR * Vec3{1, 1, 1}, b = Real(-1) * a;
                box_of(scene.regions[r], &a, &b);
                if (own[r] == 0 && a.x < hi.x && b.x > lo.x && a.y < hi.y && b.y > lo.y && a.z < hi.z && b.z > lo.z) {
                    throw std::invalid_argument("group: the region " + scene.regions[r].name +
                                                " reaches into the box of " + named.prefix);
                }
            }
            made.emplace_back();
            groups.push_back(group_cell(std::move(members), lo, hi, counts, &made.back()));
        }
        if (groups.empty()) {
            throw std::invalid_argument("group: the scene names no set of groups " + set);
        }
        std::vector<UnifiedCell> left;
        for (std::size_t c = 0; c < cells->size(); ++c) {
            if (c == scene.regions.size()) {
                std::move(groups.begin(), groups.end(), std::back_inserter(left));
            }
            if (taken[c] == 0) {
                left.push_back(std::move((*cells)[c]));
            }
        }
        *cells = std::move(left);
        return made;
    }

}  // namespace bolt
