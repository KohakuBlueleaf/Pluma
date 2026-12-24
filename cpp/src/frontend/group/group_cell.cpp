#include "bolt/frontend/group/group_cell.hpp"

#include <algorithm>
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
#include "bolt/core/squares.hpp"
#include "bolt/frontend/common/region_cell.hpp"
#include "bolt/geometry/polygon.hpp"
#include "bolt/scene/types.hpp"
#include "group_lines.hpp"

namespace bolt {

    using namespace group_detail;

    namespace {

        // What a number of an answer decides, with the line's key.
        enum Purpose : std::uint64_t { PURPOSE_STRAIGHT = 1, PURPOSE_OUT, PURPOSE_PLACE_S, PURPOSE_PLACE_T };

        struct Group {
            CellGeometry geometry;
            std::vector<Frame> frames;
            EntryLattice coarse, fine;
            // By out-entry of the table, as a private unknown: its measure.
            std::vector<Real> measure;

            Group(CellGeometry g, const GroupCounts& c)
                : geometry(std::move(g)), coarse(geometry, 1, 1), fine(geometry, c.places / c.n, c.directions / c.K) {
                for (const FaceGeometry& f : geometry.faces) {
                    frames.push_back(f.frame());
                }
                for (int o = 0; o < coarse.count; ++o) {
                    measure.push_back(coarse.measure(geometry, o));
                }
            }

            std::size_t size() const { return measure.size(); }
            // What the lines found: they are sent when it is first asked for. Who comes meanwhile waits.
            std::function<Counted()> count;
            const Counted& counted() const {
                std::call_once(once_, [this] { counted_ = count(); });
                return counted_;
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
            // What scatters of a line there, over what scatters of its entry on the mean.
            Real scatters(Real tau, int in) const {
                const Real mean = 1 - counted().straight[static_cast<std::size_t>(in)];
                return tau < 1 ? (1 - tau) / mean : Real(0);
            }

        private:
            mutable std::once_flag once_;
            mutable Counted counted_;
        };

        std::uint64_t bits(Real r) {
            std::uint64_t w = 0;
            std::memcpy(&w, &r, sizeof(Real));
            return w;
        }

        // Equal for groups of equal members in equal places; 0 where a member is its own.
        std::uint64_t content_of(const std::vector<const UnifiedCell*>& members, Vec3 centre, Vec3 half,
                                 const GroupCounts& c) {
            std::uint64_t h = mix64(0x67726f7570ULL ^ c.stream);
            const auto word = [&h](std::uint64_t w) { h = mix64(h ^ mix64(w)); };
            for (const int n : {c.n, c.K, c.places, c.directions, c.lines, c.max_events}) {
                word(static_cast<std::uint64_t>(n));
            }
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
            const Real tau = g.tau(line.face, line.st, line.direction), scatters = g.scatters(tau, in);
            Answer a;
            if (!line.rows && !(keyed_uniform(line.key, 0, 0, PURPOSE_STRAIGHT) < tau)) {
                a.kind = Answer::Kind::EVENT;
                a.drawn = true;
                a.point = o;
                a.handle.word[0] = static_cast<std::uint64_t>(in);
                a.handle.carried = 1 / (1 - g.counted().straight[static_cast<std::size_t>(in)]);
                a.visibility.point = o;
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
            return a;
        }

        // All lines of an area at once: the polygon is divided by the places of tau, and every part has the squares of
        // its middle line; its share is its area on the picture.
        Colour answer_area(const Group& g, const AreaLines& lines, Receiver& row) {
            const FaceGeometry& face = g.geometry.faces[static_cast<std::size_t>(lines.face)];
            const EntryLattice::Face& lattice = g.fine.faces[static_cast<std::size_t>(lines.face)];
            const Polygon whole(lines.polygon.begin(), lines.polygon.end());
            const auto on_picture = [&](const Polygon& p) {
                Vec3 sum{};
                std::vector<Vec3> at;
                for (const Vec2 st : p) {
                    const Vec3 d = face.point(st) - lines.eye;
                    at.push_back((1 / dot(d, lines.forward)) * d);
                }
                for (std::size_t k = 1; k + 1 < at.size(); ++k) {
                    sum = sum + cross(at[k] - at[0], at[k + 1] - at[0]);
                }
                return length(sum) / 2;
            };
            Real tau = 0, all = 0;
            std::map<int, Real> scatters;
            const auto take = [&](const Polygon& part) {
                Vec2 middle{};
                for (const Vec2 st : part) {
                    middle = middle + (Real(1) / static_cast<Real>(part.size())) * st;
                }
                const Real area = on_picture(part);
                const Vec3 d = normalize(face.point(middle) - lines.eye);
                const int in = g.coarse_at(lines.face, middle, d);
                const Real passes = g.tau(lines.face, middle, d);
                all += area;
                tau += area * passes;
                scatters[g.coarse.reversed(in)] += area * g.scatters(passes, in);
            };
            Vec2 lo = whole.front(), hi = lo;
            for (const Vec2 st : whole) {
                lo = {std::min(lo.x, st.x), std::min(lo.y, st.y)};
                hi = {std::max(hi.x, st.x), std::max(hi.y, st.y)};
            }
            const int s0 = interval_of(lo.x, lattice.nu), s1 = interval_of(hi.x, lattice.nu),
                      t0 = interval_of(lo.y, lattice.nv), t1 = interval_of(hi.y, lattice.nv);
            for (int t = t0; t <= t1; ++t) {
                for (int s = s0; s <= s1; ++s) {
                    if (s0 == s1 && t0 == t1) {
                        take(whole);
                        break;
                    }
                    const auto side = [](int k, int n) { return static_cast<Real>(k) / static_cast<Real>(n); };
                    // (Those at the border hold what rounding put past it.)
                    const Vec2 a{s == s0 ? lo.x : side(s, lattice.nu), t == t0 ? lo.y : side(t, lattice.nv)},
                        b{s == s1 ? hi.x : side(s + 1, lattice.nu), t == t1 ? hi.y : side(t + 1, lattice.nv)};
                    const Polygon part =
                        clip_by_convex(counter_clockwise(whole), {{a.x, a.y}, {b.x, a.y}, {b.x, b.y}, {a.x, b.y}});
                    if (part.size() >= 3 && on_picture(part) > 0) {
                        take(part);
                    }
                }
            }
            if (!(all > 0)) {
                take(whole);
                all = all > 0 ? all : Real(1);
            }
            for (const auto& [out, share] : scatters) {
                if (share > 0) {
                    row.add({{SetKind::PRIVATE, 0}, out},
                            (share / (all * g.measure[static_cast<std::size_t>(out)])) * lines.weight);
                }
            }
            return (tau / all) * lines.weight;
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

    UnifiedCell group_when_asked(std::vector<const UnifiedCell*> members, Vec3 lo, Vec3 hi, const GroupCounts& counts,
                                 std::function<GroupMade()>* made) {
        const auto divides = [](int a, int b) { return a >= 1 && b >= a && b % a == 0; };
        if (!divides(counts.n, counts.places) || !divides(counts.K, counts.directions) || counts.lines < 1 ||
            counts.max_events < 1) {
            throw std::invalid_argument(
                "group: n and K divide the counts of tau, and a line and an event at the least");
        }
        for (const UnifiedCell* const m : members) {
            if (m->source.present()) {
                throw std::invalid_argument("group: a cell with a source is not put into a group");
            }
            if (!m->geometry.has_region() || !m->rays.present()) {
                throw std::invalid_argument("group: a member needs a region and a ray part");
            }
        }
        const Region box{
            "group", Real(0.5) * (lo + hi), {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}, Real(0.5) * (hi - lo)};
        RegionCell region = region_cell(box, counts.n, counts.K);
        auto group = std::make_shared<Group>(region.geometry, counts);
        UnifiedCell cell;
        cell.declaration.content = content_of(members, box.centre, box.half, counts);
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
        cell.rays.answer = [g](const Line& line, Receiver& row) { return answer(*g, line, row); };
        cell.rays.area = [g](const AreaLines& lines, Receiver& row) { return answer_area(*g, lines, row); };
        cell.rays.line = [g](const Handle& h, int, Vec2 u) { return scattered_line(*g, h, u); };
        cell.rays.transmit = [g](const LineSegment& s) { return transmit(*g, s); };
        cell.callbacks.express = [g](const CellEntries& e) { return express(*g, e); };
        cell.declaration.gives = Gives::BOTH;
        cell.declaration.costs.max_row_entries = g->coarse.count;
        return cell;
    }

    UnifiedCell group_cell(std::vector<UnifiedCell> members, Vec3 lo, Vec3 hi, const GroupCounts& counts,
                           GroupMade* made) {
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& m : members) {
            pointers.push_back(&m);
        }
        std::function<GroupMade()> make;
        UnifiedCell cell = group_when_asked(std::move(pointers), lo, hi, counts, &make);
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
