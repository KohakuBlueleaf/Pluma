#include "group_lines.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

#include "bolt/core/for_all.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::group_detail {

    namespace {

        // What a number of a line decides (with its key).
        enum Purpose : std::uint64_t {
            PURPOSE_PLACE_S = 1,
            PURPOSE_PLACE_T,
            PURPOSE_SQUARE_U,
            PURPOSE_SQUARE_V,
            PURPOSE_WAY,
            PURPOSE_EMIT_A,
            PURPOSE_EMIT_B,
            PURPOSE_EMIT_C,
            PURPOSE_EMIT_D,
            PURPOSE_GOES_ON,
            PURPOSE_LINE  // + 2 i, + 2 i + 1
        };
        constexpr std::uint64_t GROUP_STREAM = 0x67726f75705f6c6eULL;
        constexpr std::uint64_t LAMP_STREAM = 0x67726f75705f6c70ULL;
        constexpr std::uint64_t KEY_STEP = 0x51ed2701f3a5c2b7ULL;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }
        Real mean(Colour c) {
            return (c.x + c.y + c.z) / 3;
        }

        class Discard : public Receiver {
        public:
            void add(const Unknown&, Colour) override {}
        };

        // How a line ended: it left the box straight or after an event, was absorbed, or was cut.
        struct Way {
            enum class End { LEFT, ABSORBED, CUT } end = End::ABSORBED;
            bool straight = true;
            Vec3 point{}, direction{};  // where it left, in the world: a point of its last stretch
            Colour weight{1, 1, 1};
            long answers = 0;
        };

        // Where a line of light starts: outside the members' regions, beside the one `cell` (-1: any), or in it with
        // `line`.
        struct Start {
            Vec3 point{}, direction{};
            int cell = -1;
            bool within = false;
            Line line{};
        };

        // One line of light through the members: at an event one way goes on, drawn by what each sends.
        class Walk {
        public:
            Walk(const Start& start, std::uint64_t key)
                : key_(key), cell_(start.cell), within_(start.within), line_(start.line) {
                way.point = start.point;
                way.direction = start.direction;
            }

            Way way;
            bool waits = false;  // at its first event

            // To its end, or first to its first event.
            void run(const Carrier& members, int max_events, bool to_first_event) {
                Discard none;
                for (;;) {
                    if (!waits && !meet(members, none)) {
                        return;
                    }
                    if (to_first_event && events_ == 0) {
                        waits = true;
                        return;
                    }
                    waits = false;
                    if (!go_on(members, max_events)) {
                        return;
                    }
                }
            }
            // Another line that goes on from the same event.
            Walk again(int copy) const {
                Walk other = *this;
                other.key_ = copy == 0 ? key_ : mix64(key_ ^ mix64(static_cast<std::uint64_t>(copy)));
                other.way.answers = 0;
                return other;
            }

        private:
            // On to the next event; false: the line has ended.
            bool meet(const Carrier& members, Receiver& none) {
                for (;;) {
                    if (!within_) {
                        CarrierHit hit;
                        if (!members.first_region(way.point, way.direction, cell_, key_, &hit)) {
                            way.end = Way::End::LEFT;
                            return false;
                        }
                        cell_ = hit.cell;
                        enter(members, hit.face, hit.st);
                    }
                    const UnifiedCell& c = members.cell(cell_);
                    key_ = mix64(key_ ^ KEY_STEP);
                    line_.carries = Line::Carries::LIGHT;
                    line_.weight = way.weight;
                    line_.key = key_;
                    line_.rows = false;
                    met_ = c.rays.answer(line_, none);
                    ++way.answers;
                    if (met_.kind != Answer::Kind::PASS) {
                        way.straight = false;
                        return met_.kind == Answer::Kind::EVENT && c.rays.line;
                    }
                    const bool straight = continues_straight(line_, met_.direction);
                    way.straight = way.straight && straight;
                    way.weight = met_.weight;
                    way.point = c.placement.to_world(met_.point);
                    if (!straight) {
                        way.direction = c.placement.to_world_direction(met_.direction);
                    }
                    const Across across = members.across(cell_, met_.face, way.point, key_);
                    within_ = across.cell >= 0;
                    if (within_) {
                        cell_ = across.cell;
                        enter(members, across.face, across.st);
                    }
                }
            }
            void enter(const Carrier& members, int face, Vec2 st) {
                line_ = Line{};
                line_.start = Line::Start::ENTER;
                line_.face = face;
                line_.st = st;
                line_.direction = members.cell(cell_).placement.to_local_direction(way.direction);
            }
            // One way on from the event; false: there is none, or the line is cut.
            bool go_on(const Carrier& members, int max_events) {
                const UnifiedCell& c = members.cell(cell_);
                if (++events_ > max_events) {
                    way.end = Way::End::CUT;
                    return false;
                }
                const auto drawn = [&](int i) {
                    const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(i);
                    return c.rays.line(met_.handle, i,
                                       {keyed_uniform(key_, 0, 0, purpose), keyed_uniform(key_, 0, 0, purpose + 1)});
                };
                std::vector<LineDraw> ways;
                Real all = 0;
                for (int i = 0; i <= met_.lines; ++i) {
                    ways.push_back(drawn(i));
                    all += largest(ways.back().weight);
                }
                if (!(all > 0)) {
                    return false;
                }
                Real at = keyed_uniform(key_, 0, 0, PURPOSE_WAY) * all;
                std::size_t taken = 0;
                for (std::size_t i = 0; i < ways.size(); ++i) {
                    const Real part = largest(ways[i].weight);
                    if (part > 0) {
                        taken = i;
                        if (at < part) {
                            break;
                        }
                        at -= part;
                    }
                }
                const LineDraw& d = ways[taken];
                way.weight = (all / largest(d.weight)) * (way.weight * d.weight);
                if (!(largest(way.weight) > numerics().walk_cut_weight)) {
                    way.end = Way::End::CUT;
                    return false;
                }
                way.point = c.placement.to_world(d.origin);
                way.direction = c.placement.to_world_direction(d.direction);
                line_ = Line{};
                line_.start = Line::Start::LEAVE;
                line_.handle = met_.handle;
                line_.origin = d.origin;
                line_.direction = d.direction;
                within_ = true;
                return true;
            }

            std::uint64_t key_;
            int cell_ = -1, events_ = 0;
            bool within_ = false;
            Line line_{};
            Answer met_{};
        };

        // Lines that wait at their first event, each with what it carries there.
        struct Waiting {
            Walk walk;
            Colour carries{};
        };
        // Of these one in `one_in` goes on, drawn together by what they carry (the mean over the channels), at even
        // steps of the running sum: so together they carry on what all brought, and not on the mean alone. `each` is
        // given the end of a line, what it carried on, and what of that it has in the end.
        template <class Each>
        void go_on(const Carrier& members, const std::vector<Waiting>& waiting, const GroupCounts& counts,
                   std::uint64_t key, const Each& each) {
            const auto follow = [&](const Waiting& w, int copy, Real times) {
                Walk walk = w.walk.again(copy);
                const Colour before = walk.way.weight;
                walk.run(members, counts.max_events, false);
                // (The walk carries 1 from the start, its own light is put to what comes of it.)
                const auto channel = [&](Real now, Real then, Real light) {
                    return then > 0 ? now / then * light : Real(0);
                };
                const Colour carried = times * w.carries;
                each(walk.way, carried,
                     Colour{channel(walk.way.weight.x, before.x, carried.x),
                            channel(walk.way.weight.y, before.y, carried.y),
                            channel(walk.way.weight.z, before.z, carried.z)});
            };
            if (counts.one_in == 1) {
                for (const Waiting& w : waiting) {
                    follow(w, 0, 1);
                }
                return;
            }
            Real all = 0;
            for (const Waiting& w : waiting) {
                all += mean(w.carries);
            }
            if (!(all > 0)) {
                return;
            }
            const int going = static_cast<int>((waiting.size() + static_cast<std::size_t>(counts.one_in) - 1) /
                                               static_cast<std::size_t>(counts.one_in));
            const Real step = all / static_cast<Real>(going), first = keyed_uniform(key, 0, 0, PURPOSE_GOES_ON) * step;
            Real sum = 0;
            int gone = 0;
            for (std::size_t k = 0; k < waiting.size(); ++k) {
                const Real own = mean(waiting[k].carries);
                sum += own;
                const bool last = k + 1 == waiting.size();
                for (int copy = 0; own > 0 && gone < going && (last || first + static_cast<Real>(gone) * step < sum);
                     ++copy, ++gone) {
                    follow(waiting[k], copy, step / own);
                }
            }
        }

        // A line as a source of the member sends it.
        Start emitted(const Carrier& members, int m, const Line& line, std::uint64_t key) {
            const UnifiedCell& cell = members.cell(m);
            Start out;
            out.cell = m;
            out.point = cell.placement.to_world(line.origin);
            out.direction = cell.placement.to_world_direction(line.direction);
            const auto face = static_cast<std::size_t>(line.face);
            if (line.start == Line::Start::INSIDE && line.face >= 0 && face < cell.geometry.faces.size() &&
                dot(line.direction, cell.geometry.faces[face].normal()) > 0) {
                // A lamp in a face: the line is outside at once.
                const Across across = members.across(m, line.face, out.point, key);
                if (across.cell >= 0) {
                    out.cell = across.cell;
                    out.within = true;
                    out.line.start = Line::Start::ENTER;
                    out.line.face = across.face;
                    out.line.st = across.st;
                    out.line.direction = members.cell(across.cell).placement.to_local_direction(out.direction);
                }
                return out;
            }
            out.within = true;
            out.line = line;
            return out;
        }

        // The light of the lamps among the members: lines from their surfaces, as many as the numbers of tau are
        // counted from, dealt by power, so that no lamp is missed however small it is.
        void count_lamps(const Carrier& members, const CellGeometry& geometry, Vec3 at,
                         const std::vector<Frame>& frames, const EntryLattice& coarse, const EntryLattice& fine,
                         const GroupCounts& counts, Counted* out) {
            struct Lamp {
                int member = -1, lines = 0;
            };
            std::vector<Lamp> lamps;
            Real power = 0;
            for (int m = 0; m < members.count(); ++m) {
                if (members.cell(m).source.present()) {
                    lamps.push_back({m, 0});
                    power += mean(members.cell(m).source.bounds.power);
                }
            }
            if (lamps.empty() || !(power > 0)) {
                return;
            }
            const Real all = static_cast<Real>(fine.count) * static_cast<Real>(counts.lines);
            struct Block {
                int lamp = 0, first = 0, count = 0;
            };
            constexpr int BLOCK = 256;
            std::vector<Block> blocks;
            for (std::size_t k = 0; k < lamps.size(); ++k) {
                const Real share = mean(members.cell(lamps[k].member).source.bounds.power) / power;
                lamps[k].lines = std::max(static_cast<int>(std::ceil(share * all)), counts.lines);
                for (int first = 0; first < lamps[k].lines; first += BLOCK) {
                    blocks.push_back({static_cast<int>(k), first, std::min(BLOCK, lamps[k].lines - first)});
                }
            }
            struct Found {
                std::vector<std::pair<int, Colour>> straight, scattered;
                Colour sent{}, absorbed{}, cut{};
                long answers = 0;
            };
            std::vector<Found> found(blocks.size());
            for_all(blocks.size(), 1, [&](std::size_t b) {
                const Lamp& lamp = lamps[static_cast<std::size_t>(blocks[b].lamp)];
                const UnifiedCell& cell = members.cell(lamp.member);
                Found& f = found[b];
                // What a line stood for, and what of it is left at its end.
                const auto ended = [&](const Way& way, Colour stood, Colour left) {
                    if (way.end != Way::End::LEFT) {
                        const Colour cut = way.end == Way::End::CUT ? left : Colour{};
                        f.cut = f.cut + cut;
                        f.absorbed = f.absorbed + (stood - cut);
                        return;
                    }
                    RayExit exit;
                    if (!ray_exit(geometry, way.point - at, way.direction, exit)) {
                        throw std::logic_error("group: a line of a lamp leaves the box by no face");
                    }
                    const Frame& frame = frames[static_cast<std::size_t>(exit.face)];
                    (way.straight ? f.straight : f.scattered)
                        .push_back({(way.straight ? fine : coarse).at(exit.face, exit.st, frame, way.direction), left});
                    f.absorbed = f.absorbed + (stood - left);
                };
                std::vector<Waiting> waiting;
                for (int l = blocks[b].first; l < blocks[b].first + blocks[b].count; ++l) {
                    const std::uint64_t key =
                        mix64(mix64(LAMP_STREAM ^ counts.stream) ^
                              mix64((static_cast<std::uint64_t>(lamp.member) << 32) + static_cast<std::uint64_t>(l)));
                    const auto u = [key](Purpose what) { return keyed_uniform(key, 0, 0, what); };
                    const Line line = cell.source.emit(l, lamp.lines, {u(PURPOSE_EMIT_A), u(PURPOSE_EMIT_B)},
                                                       {u(PURPOSE_EMIT_C), u(PURPOSE_EMIT_D)});
                    f.sent = f.sent + line.weight;
                    if (!(largest(line.weight) > 0)) {
                        continue;
                    }
                    // (With the weight 1, so that it is cut as any line is; its own is put to what comes of it.)
                    Walk walk(emitted(members, lamp.member, line, key), key);
                    walk.run(members, counts.max_events, true);
                    f.answers += walk.way.answers;
                    const Colour carries = line.weight * walk.way.weight;
                    if (walk.waits) {
                        f.absorbed = f.absorbed + (line.weight - carries);
                        waiting.push_back({walk, carries});
                    } else {
                        ended(walk.way, line.weight, carries);
                    }
                }
                go_on(members, waiting, counts, mix64(mix64(LAMP_STREAM ^ counts.stream) ^ (b + 1)),
                      [&](const Way& way, Colour stood, Colour left) {
                          f.answers += way.answers;
                          ended(way, stood, left);
                      });
            });
            out->shines.resize(static_cast<std::size_t>(fine.count));
            out->shines_scattered.resize(static_cast<std::size_t>(coarse.count));
            for (const Found& f : found) {
                for (const auto& [o, flux] : f.straight) {
                    Colour& to = out->shines[static_cast<std::size_t>(o)];
                    to = to + flux;
                    out->made.sent_straight += mean(flux);
                }
                for (const auto& [o, flux] : f.scattered) {
                    Colour& to = out->shines_scattered[static_cast<std::size_t>(o)];
                    to = to + flux;
                    out->made.sent_scattered += mean(flux);
                }
                out->made.sent += mean(f.sent);
                out->made.sent_absorbed += mean(f.absorbed);
                out->made.sent_cut += mean(f.cut);
                out->made.answers += f.answers;
            }
            for (int o = 0; o < fine.count; ++o) {
                Colour& e = out->shines[static_cast<std::size_t>(o)];
                e = (1 / fine.measure(geometry, o)) * e;
            }
        }

    }  // namespace

    EntryLattice::EntryLattice(const CellGeometry& geometry, int places_per, int squares_per)
        : K(geometry.K * squares_per) {
        for (const FaceGeometry& f : geometry.faces) {
            faces.push_back({f.grid.nu * places_per, f.grid.nv * places_per, count});
            count += faces.back().nu * faces.back().nv * K * K;
        }
    }

    int EntryLattice::at(int face, Vec2 st, const Frame& frame, Vec3 w) const {
        const Face& f = faces[static_cast<std::size_t>(face)];
        return f.first + (interval_of(st.x, f.nu) + f.nu * interval_of(st.y, f.nv)) * K * K +
               face_square_of(frame, w, K);
    }

    int EntryLattice::reversed(int entry) const {
        const int square = entry % (K * K);  // (every face begins at a multiple of it)
        return entry - square + reversed_square(square, K);
    }

    int EntryLattice::face_of(int entry) const {
        std::size_t f = 0;
        while (f + 1 < faces.size() && faces[f + 1].first <= entry) {
            ++f;
        }
        return static_cast<int>(f);
    }

    Real EntryLattice::measure(const CellGeometry& geometry, int entry) const {
        const int f = face_of(entry);
        const Face& face = faces[static_cast<std::size_t>(f)];
        return geometry.faces[static_cast<std::size_t>(f)].scale() / static_cast<Real>(face.nu * face.nv) * PI /
               static_cast<Real>(K * K);
    }

    Counted count_lines(const Carrier& members, const CellGeometry& geometry, Vec3 at, const EntryLattice& coarse,
                        const EntryLattice& fine, const GroupCounts& counts) {
        const auto start = std::chrono::steady_clock::now();
        const auto size = static_cast<std::size_t>(coarse.count);
        std::vector<Frame> frames;
        for (const FaceGeometry& f : geometry.faces) {
            frames.push_back(f.frame());
        }
        // By entry of the coarse lattice the fine entries it holds. (By the numbers they are drawn in: rounding at a
        // square's side decides nothing.)
        const auto within = [](int k, Real u, int n) { return (static_cast<Real>(k) + u) / static_cast<Real>(n); };
        struct Fine {
            int face = 0, square = 0, place = 0;
            Vec2 st(const EntryLattice::Face& on, Vec2 u) const {
                const auto at = [](int k, Real v, int n) { return (static_cast<Real>(k) + v) / static_cast<Real>(n); };
                return {at(place % on.nu, u.x, on.nu), at(place / on.nu, u.y, on.nv)};
            }
        };
        std::vector<std::vector<std::pair<int, Fine>>> held(size);
        for (int e = 0; e < fine.count; ++e) {
            Fine of;
            of.face = fine.face_of(e);
            const auto f = static_cast<std::size_t>(of.face);
            of.square = e % (fine.K * fine.K);
            of.place = (e - fine.faces[f].first) / (fine.K * fine.K);
            const Vec3 along = face_square_direction(
                frames[f],
                {within(of.square % fine.K, Real(0.5), fine.K), within(of.square / fine.K, Real(0.5), fine.K)}, false);
            held[static_cast<std::size_t>(
                     coarse.at(of.face, of.st(fine.faces[f], {Real(0.5), Real(0.5)}), frames[f], along))]
                .push_back({e, of});
        }
        // What the lines of one coarse in-entry did. They are all of one measure.
        struct Column {
            Real measure = 0;
            std::vector<int> through;
            std::vector<std::pair<int, Colour>> scattered;
            Colour lost{}, cut{};
            long answers = 0;
        };
        std::vector<Column> columns(size);
        Counted out;
        out.tau.resize(static_cast<std::size_t>(fine.count));
        for_all(size, 1, [&](std::size_t i) {
            Column& column = columns[i];
            // What a line stood for, and what of it is left at its end.
            const auto ended = [&](const Way& way, Colour stood, Colour left) {
                if (way.end != Way::End::LEFT) {
                    // (A line that is cut leaves what it still carried; the rest of it was absorbed.)
                    const Colour cut = way.end == Way::End::CUT ? left : Colour{};
                    column.cut = column.cut + cut;
                    column.lost = column.lost + (stood - cut);
                    return;
                }
                RayExit exit;
                if (!ray_exit(geometry, way.point - at, way.direction, exit)) {
                    throw std::logic_error("group: a line leaves the box by no face");
                }
                const int o = coarse.at(exit.face, exit.st, frames[static_cast<std::size_t>(exit.face)], way.direction);
                if (way.straight) {
                    column.through.push_back(o);
                } else {
                    column.scattered.push_back({o, left});
                    column.lost = column.lost + (stood - left);
                }
            };
            std::vector<Waiting> waiting;
            for (const auto& [e, of] : held[i]) {
                const auto f = static_cast<std::size_t>(of.face);
                column.measure = fine.measure(geometry, e) / static_cast<Real>(counts.lines);
                int straight = 0;
                for (int l = 0; l < counts.lines; ++l) {
                    const std::uint64_t key =
                        mix64(mix64(GROUP_STREAM ^ counts.stream) ^
                              mix64((static_cast<std::uint64_t>(e) << 32) + static_cast<std::uint64_t>(l)));
                    const auto u = [key](Purpose what) { return keyed_uniform(key, 0, 0, what); };
                    const Vec2 st = of.st(fine.faces[f], {u(PURPOSE_PLACE_S), u(PURPOSE_PLACE_T)});
                    const Vec3 d = face_square_direction(frames[f],
                                                         {within(of.square % fine.K, u(PURPOSE_SQUARE_U), fine.K),
                                                          within(of.square / fine.K, u(PURPOSE_SQUARE_V), fine.K)},
                                                         false);
                    Walk walk({at + geometry.faces[f].point(st), d}, key);
                    walk.run(members, counts.max_events, true);
                    column.answers += walk.way.answers;
                    const Colour one{1, 1, 1};
                    if (walk.waits) {
                        column.lost = column.lost + (one - walk.way.weight);
                        waiting.push_back({walk, walk.way.weight});
                    } else {
                        straight += walk.way.end == Way::End::LEFT && walk.way.straight ? 1 : 0;
                        ended(walk.way, one, walk.way.weight);
                    }
                }
                out.tau[static_cast<std::size_t>(e)] = static_cast<Real>(straight) / static_cast<Real>(counts.lines);
            }
            go_on(members, waiting, counts, mix64(mix64(GROUP_STREAM ^ counts.stream) ^ (i + 1)),
                  [&](const Way& way, Colour stood, Colour left) {
                      column.answers += way.answers;
                      ended(way, stood, left);
                  });
        });
        out.through.resize(size * size);
        out.scattered.resize(size * size);
        out.straight.resize(size);
        std::vector<Real> measure;
        Real whole = 0;
        for (int i = 0; i < coarse.count; ++i) {
            measure.push_back(coarse.measure(geometry, i));
            whole += measure.back();
        }
        for (std::size_t i = 0; i < size; ++i) {
            const Column& column = columns[i];
            const Real each = column.measure;  // of a line
            Real own = static_cast<Real>(column.through.size());
            for (const int o : column.through) {
                out.through[static_cast<std::size_t>(o) * size + i] += each / measure[i];
                out.straight[i] += each / measure[i];
            }
            for (const auto& [o, weight] : column.scattered) {
                own += mean(weight);
                const auto back_in = static_cast<std::size_t>(coarse.reversed(o)),
                           back_out = static_cast<std::size_t>(coarse.reversed(static_cast<int>(i)));
                Colour& one = out.scattered[static_cast<std::size_t>(o) * size + i];
                one = one + (each / (2 * measure[i])) * weight;
                Colour& other = out.scattered[back_out * size + back_in];
                other = other + (each / (2 * measure[back_in])) * weight;
                out.made.scattered += each * mean(weight) / whole;
            }
            out.made.largest_own = std::max(out.made.largest_own, each * own / measure[i]);
            out.made.straight += each * static_cast<Real>(column.through.size()) / whole;
            out.made.absorbed += each * mean(column.lost) / whole;
            out.made.cut += each * mean(column.cut) / whole;
            out.made.answers += column.answers;
        }
        for (std::size_t i = 0; i < size; ++i) {
            Colour sum{out.straight[i], out.straight[i], out.straight[i]};
            for (std::size_t o = 0; o < size; ++o) {
                sum = sum + out.scattered[o * size + i];
            }
            out.made.largest_column = std::max(out.made.largest_column, largest(sum));
        }
        count_lamps(members, geometry, at, frames, coarse, fine, counts, &out);
        out.made.lines = static_cast<long>(fine.count) * counts.lines;
        out.made.seconds = std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count();
        return out;
    }

}  // namespace bolt::group_detail
