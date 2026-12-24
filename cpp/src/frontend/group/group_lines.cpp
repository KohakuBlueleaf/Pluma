#include "group_lines.hpp"

#include <algorithm>
#include <chrono>
#include <exception>
#include <stdexcept>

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
            PURPOSE_LINE  // + 2 i, + 2 i + 1
        };
        constexpr std::uint64_t GROUP_STREAM = 0x67726f75705f6c6eULL;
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

        // One line of light through the members: at an event one way goes on, drawn by what each sends.
        Way follow(const Carrier& members, Vec3 point, Vec3 direction, std::uint64_t key, int max_events) {
            Way out;
            out.point = point;
            out.direction = direction;
            Discard none;
            int cell = -1, events = 0;
            bool within = false;
            Line line;
            for (;;) {
                if (!within) {
                    CarrierHit hit;
                    if (!members.first_region(out.point, out.direction, cell, key, &hit)) {
                        out.end = Way::End::LEFT;
                        return out;
                    }
                    cell = hit.cell;
                    line = Line{};
                    line.start = Line::Start::ENTER;
                    line.face = hit.face;
                    line.st = hit.st;
                    line.direction = members.cell(cell).placement.to_local_direction(out.direction);
                }
                const UnifiedCell& c = members.cell(cell);
                key = mix64(key ^ KEY_STEP);
                line.carries = Line::Carries::LIGHT;
                line.weight = out.weight;
                line.key = key;
                line.rows = false;
                const Answer a = c.rays.answer(line, none);
                ++out.answers;
                if (a.kind == Answer::Kind::PASS) {
                    out.straight = out.straight && continues_straight(line, a.direction);
                    out.weight = a.weight;
                    out.point = c.placement.to_world(a.point);
                    if (!continues_straight(line, a.direction)) {
                        out.direction = c.placement.to_world_direction(a.direction);
                    }
                    const Across across = members.across(cell, a.face, out.point, key);
                    within = across.cell >= 0;
                    if (within) {
                        cell = across.cell;
                        line = Line{};
                        line.start = Line::Start::ENTER;
                        line.face = across.face;
                        line.st = across.st;
                        line.direction = members.cell(cell).placement.to_local_direction(out.direction);
                    }
                    continue;
                }
                out.straight = false;
                if (a.kind != Answer::Kind::EVENT || !c.rays.line) {
                    return out;
                }
                if (++events > max_events) {
                    out.end = Way::End::CUT;
                    return out;
                }
                const auto drawn = [&](int i) {
                    const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(i);
                    return c.rays.line(a.handle, i,
                                       {keyed_uniform(key, 0, 0, purpose), keyed_uniform(key, 0, 0, purpose + 1)});
                };
                std::vector<LineDraw> ways;
                Real all = 0;
                for (int i = 0; i <= a.lines; ++i) {
                    ways.push_back(drawn(i));
                    all += largest(ways.back().weight);
                }
                if (!(all > 0)) {
                    return out;
                }
                Real at = keyed_uniform(key, 0, 0, PURPOSE_WAY) * all;
                std::size_t way = 0;
                for (std::size_t i = 0; i < ways.size(); ++i) {
                    const Real part = largest(ways[i].weight);
                    if (part > 0) {
                        way = i;
                        if (at < part) {
                            break;
                        }
                        at -= part;
                    }
                }
                const LineDraw& d = ways[way];
                out.weight = (all / largest(d.weight)) * (out.weight * d.weight);
                if (!(largest(out.weight) > numerics().walk_cut_weight)) {
                    out.end = Way::End::CUT;
                    return out;
                }
                out.point = c.placement.to_world(d.origin);
                out.direction = c.placement.to_world_direction(d.direction);
                line = Line{};
                line.start = Line::Start::LEAVE;
                line.handle = a.handle;
                line.origin = d.origin;
                line.direction = d.direction;
                within = true;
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
        // What the lines of one fine entry did.
        struct Column {
            int in = -1;
            Real measure = 0;
            std::vector<std::pair<int, Real>> through;
            std::vector<std::pair<int, Colour>> scattered;
            Colour lost{}, cut{};
            long answers = 0;
        };
        std::vector<Column> columns(static_cast<std::size_t>(fine.count));
        Counted out;
        out.tau.resize(columns.size());
        std::exception_ptr fault;
#pragma omp parallel for schedule(dynamic, 64)
        for (int e = 0; e < fine.count; ++e) {
            try {
                Column& column = columns[static_cast<std::size_t>(e)];
                const int f = fine.face_of(e);
                const EntryLattice::Face& lattice = fine.faces[static_cast<std::size_t>(f)];
                const FaceGeometry& face = geometry.faces[static_cast<std::size_t>(f)];
                const int square = e % (fine.K * fine.K), place = (e - lattice.first) / (fine.K * fine.K);
                const auto within = [](int k, Real u, int n) {
                    return (static_cast<Real>(k) + u) / static_cast<Real>(n);
                };
                column.measure = fine.measure(geometry, e);
                int straight = 0;
                for (int l = 0; l < counts.lines; ++l) {
                    const std::uint64_t key =
                        mix64(mix64(GROUP_STREAM ^ counts.stream) ^
                              mix64((static_cast<std::uint64_t>(e) << 32) + static_cast<std::uint64_t>(l)));
                    const auto u = [key](Purpose what) { return keyed_uniform(key, 0, 0, what); };
                    const Vec2 st{within(place % lattice.nu, u(PURPOSE_PLACE_S), lattice.nu),
                                  within(place / lattice.nu, u(PURPOSE_PLACE_T), lattice.nv)};
                    const Vec3 d = face_square_direction(frames[static_cast<std::size_t>(f)],
                                                         {within(square % fine.K, u(PURPOSE_SQUARE_U), fine.K),
                                                          within(square / fine.K, u(PURPOSE_SQUARE_V), fine.K)},
                                                         false);
                    // (By the numbers it was drawn in: rounding at a square's side decides nothing.)
                    if (l == 0) {
                        const Vec2 middle{within(place % lattice.nu, Real(0.5), lattice.nu),
                                          within(place / lattice.nu, Real(0.5), lattice.nv)};
                        const Vec3 along = face_square_direction(
                            frames[static_cast<std::size_t>(f)],
                            {within(square % fine.K, Real(0.5), fine.K), within(square / fine.K, Real(0.5), fine.K)},
                            false);
                        column.in = coarse.at(f, middle, frames[static_cast<std::size_t>(f)], along);
                    }
                    const Way way = follow(members, at + face.point(st), d, key, counts.max_events);
                    column.answers += way.answers;
                    if (way.end != Way::End::LEFT) {
                        // (A line that is cut leaves what it still carried; the rest of it was absorbed.)
                        const Colour left = way.end == Way::End::CUT ? way.weight : Colour{};
                        column.cut = column.cut + left;
                        column.lost = column.lost + (Colour{1, 1, 1} - left);
                        continue;
                    }
                    RayExit exit;
                    if (!ray_exit(geometry, way.point - at, way.direction, exit)) {
                        throw std::logic_error("group: a line leaves the box by no face");
                    }
                    const int o =
                        coarse.at(exit.face, exit.st, frames[static_cast<std::size_t>(exit.face)], way.direction);
                    if (way.straight) {
                        ++straight;
                        column.through.push_back({o, 1});
                    } else {
                        column.scattered.push_back({o, way.weight});
                        column.lost = column.lost + (Colour{1, 1, 1} - way.weight);
                    }
                }
                out.tau[static_cast<std::size_t>(e)] = static_cast<Real>(straight) / static_cast<Real>(counts.lines);
            } catch (...) {
#pragma omp critical(bolt_group_fault)
                fault = std::current_exception();
            }
        }
        if (fault) {
            std::rethrow_exception(fault);
        }
        out.through.resize(size * size);
        out.scattered.resize(size * size);
        out.straight.resize(size);
        std::vector<Real> measure;
        Real whole = 0;
        for (int i = 0; i < coarse.count; ++i) {
            measure.push_back(coarse.measure(geometry, i));
            whole += measure.back();
        }
        const Real lines = static_cast<Real>(counts.lines);
        for (const Column& column : columns) {
            const auto i = static_cast<std::size_t>(column.in);
            const Real each = column.measure / lines;  // the measure of a line
            for (const auto& [o, one] : column.through) {
                out.through[static_cast<std::size_t>(o) * size + i] += each / measure[i];
                out.straight[i] += each / measure[i];
            }
            for (const auto& [o, weight] : column.scattered) {
                const auto back_in = static_cast<std::size_t>(coarse.reversed(o)),
                           back_out = static_cast<std::size_t>(coarse.reversed(column.in));
                Colour& one = out.scattered[static_cast<std::size_t>(o) * size + i];
                one = one + (each / (2 * measure[i])) * weight;
                Colour& other = out.scattered[back_out * size + back_in];
                other = other + (each / (2 * measure[back_in])) * weight;
                out.made.scattered += each * mean(weight) / whole;
            }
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
        out.made.lines = static_cast<long>(fine.count) * counts.lines;
        out.made.seconds = std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count();
        return out;
    }

}  // namespace bolt::group_detail
