// The kind of cell `group` (docs/cells.md, "The group"): what goes straight through and what is scattered against the
// closed forms for one convex body (of even light that enters a convex box the share S_body / S_box meets it), the same
// lines counted into what comes out and what stays, the table's reciprocity, white bodies that keep nothing, and the
// answer to a line against the table. And a group with lamps in it as one lamp: where their light went; what leaves the box
// against lines followed back to the lamps through the members themselves; the draws toward a point against the sum over
// the box; and its form on the entries against its lines.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/frontend/handmade/box.hpp"
#include "bolt/frontend/handmade/lambert_box.hpp"
#include "bolt/frontend/handmade/lamp.hpp"
#include "bolt/backend/carry/carrier.hpp"

namespace {
    using namespace bolt;

    constexpr int N = 2, K = 4;
    constexpr Real STANDARD_ERRORS = 4;
    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-74s %.8f  expected %.8f  allowed %.1e%s\n", what.c_str(), double(got), double(expected),
                    double(allowed), good ? "" : "  FAILED");
    }

    UnifiedCell body(Vec3 lo, Vec3 hi, Real albedo) {
        LambertFaces f;
        f.lit.fill(true);
        f.reflect = {albedo, albedo, albedo};
        HandmadeCell h = lambert_box(Real(0.5) * (hi - lo), 2, 2, f);
        h.cell.placement.origin = Real(0.5) * (lo + hi);
        return std::move(h.cell);
    }
    Real surface(Vec3 d) { return 2 * (d.x * d.y + d.y * d.z + d.z * d.x); }

    class Rows : public Receiver {
    public:
        void add(const Unknown& u, Colour w) override { items.push_back({u.index, w.x}); }
        std::vector<std::pair<int, Real>> items;
        Real sum() const {
            Real s = 0;
            for (const auto& [k, w] : items) {
                s += w;
            }
            return s;
        }
    };

    std::vector<std::vector<Real>> dense(const Block& b, int rows, int cols) {
        std::vector<std::vector<Real>> m(static_cast<std::size_t>(rows), std::vector<Real>(static_cast<std::size_t>(cols)));
        const SparseBlock t = triplets_of(b);
        for (std::size_t k = 0; k < t.vals.size(); ++k) {
            m[static_cast<std::size_t>(t.rows[k])][static_cast<std::size_t>(t.cols[k])] += t.vals[k].x;
        }
        return m;
    }

    void group_of(const std::string& name, std::vector<UnifiedCell> members, Vec3 hi, Real straight, Real scattered,
                  bool white, int one_in = 1) {
        const GroupCounts counts{N, K, 8, 8, 32, 4096, 5, one_in};
        GroupMade made;
        const UnifiedCell cell = group_cell(std::move(members), {0, 0, 0}, hi, counts, &made);
        const Real noise = STANDARD_ERRORS * std::sqrt(Real(0.25) / static_cast<Real>(made.lines));
        std::printf("%s, one line in %d goes on: %ld lines, %ld answers, the largest column %.4f\n", name.c_str(), one_in, made.lines, made.answers,
                    double(made.largest_column));
        hold("  what a column's own lines give goes over 1 by", std::max<Real>(made.largest_own - 1, 0), 0, numerics().check_two_level);
        hold("  straight, scattered, absorbed and cut together",
             made.straight + made.scattered + made.absorbed + made.cut, 1, numerics().check_two_level);
        if (straight >= 0) {
            hold("  straight through, by the closed form", made.straight, straight, noise);
            hold("  scattered, by the closed form", made.scattered, scattered, noise);
        }
        if (white) {
            hold("  white bodies keep nothing", made.absorbed + made.cut, 0, numerics().check_two_level);
        }
        const CellEntries e = box_entries(cell.geometry);
        const FieldPart part = cell.callbacks.express(e);
        const int size = e.in_count(), held = part.sets[0].count;
        const auto through = dense(part.blocks[0], size, size), in = dense(part.blocks[1], held, size),
                   leave = dense(part.blocks[2], size, held);
        // (On the group's own entries each private unknown leaves by one out-entry.)
        std::vector<int> out_of(static_cast<std::size_t>(held), -1), from(static_cast<std::size_t>(size), -1);
        for (int o = 0; o < size; ++o) {
            for (int k = 0; k < held; ++k) {
                if (leave[static_cast<std::size_t>(o)][static_cast<std::size_t>(k)] > 0) {
                    out_of[static_cast<std::size_t>(k)] = o;
                    from[static_cast<std::size_t>(o)] = k;
                }
            }
        }
        const auto reversed = [&](int i) { return i - i % (K * K) + reversed_square(i % (K * K), K); };
        Real apart = 0, largest = 0, flux_in = 0, flux_out = 0;
        for (int i = 0; i < size; ++i) {
            const auto a = static_cast<std::size_t>(i);
            flux_in += e.in_measure[a];
            for (int o = 0; o < size; ++o) {
                const auto b = static_cast<std::size_t>(o);
                const Real there = in[static_cast<std::size_t>(from[b])][a] * e.in_measure[a];
                const int back_in = reversed(o), back_out = reversed(i);
                const Real back = in[static_cast<std::size_t>(from[static_cast<std::size_t>(back_out)])]
                                    [static_cast<std::size_t>(back_in)] * e.in_measure[static_cast<std::size_t>(back_in)];
                apart = std::max(apart, std::abs(there - back));
                largest = std::max(largest, there);
                flux_out += there + through[b][a] * e.in_measure[a];
            }
        }
        hold("  the scattered table against its reverse, over its largest", largest > 0 ? apart / largest : Real(0), 0,
             numerics().check_two_level);
        hold("  even light through the operator", flux_out / flux_in, made.straight + made.scattered,
             numerics().check_two_level);
        // Lines of light, evenly over the box: the mean of what each leaves.
        Real passed = 0, landed = 0, drawn = 0;
        const int lines = 200000;
        for (int l = 0; l < lines; ++l) {
            const auto u = [l](std::uint64_t p) { return keyed_uniform(3, 0, static_cast<std::uint64_t>(l), p); };
            Real at = u(1) * surface(hi);
            Line line;
            line.face = 0;
            while (line.face < 5 && at >= cell.geometry.faces[static_cast<std::size_t>(line.face)].scale()) {
                at -= cell.geometry.faces[static_cast<std::size_t>(line.face)].scale();
                ++line.face;
            }
            line.st = {u(2), u(3)};
            line.direction = face_square_direction(cell.geometry.faces[static_cast<std::size_t>(line.face)].frame(),
                                                   {u(4), u(5)}, false);
            line.key = static_cast<std::uint64_t>(l);
            Rows row, none;
            passed += cell.rays.answer(line, row).weight.x;
            landed += row.sum();
            line.rows = false;
            const Answer a = cell.rays.answer(line, none);
            drawn += a.kind == Answer::Kind::PASS ? a.weight.x : cell.rays.line(a.handle, 0, {u(6), u(7)}).weight.x;
        }
        const Real few = STANDARD_ERRORS * std::sqrt(Real(0.25) / lines);
        hold("  lines with rows: straight", passed / lines, made.straight, few);
        hold("  lines with rows: scattered", landed / lines, made.scattered, few);
        hold("  lines without rows, both", drawn / lines, made.straight + made.scattered, few);
    }

    UnifiedCell lamp_at(Vec3 lo, Vec3 hi, int face, Real radiance) {
        HandmadeCell h = lamp(Real(0.5) * (hi - lo), 2, 2, face, {0, 0}, {1, 1}, {radiance, radiance, radiance});
        h.cell.placement.origin = Real(0.5) * (lo + hi);
        return std::move(h.cell);
    }

    // The radiance that a line from outside meets first among the members: the lamp's, or none.
    Real first_met(const Carrier& members, Vec3 from, Vec3 d) {
        CarrierHit hit;
        if (!members.first_region(from, d, -1, 1, &hit)) {
            return 0;
        }
        Line line;
        line.carries = Line::Carries::RADIANCE;
        line.face = hit.face;
        line.st = hit.st;
        line.direction = d;
        Rows none;
        const Answer a = members.cell(hit.cell).rays.answer(line, none);
        return a.kind == Answer::Kind::EMIT ? a.radiance.x : Real(0);
    }

    void lamps_inside(const std::string& name, const std::vector<UnifiedCell>& members, Vec3 hi, Real power, bool alone, int one_in = 1) {
        const GroupCounts counts{N, K, 8, 8, 32, 4096, 5, one_in};
        GroupMade made;
        std::vector<const UnifiedCell*> pointers;
        std::vector<UnifiedCell> copies = members;
        for (const UnifiedCell& m : members) {
            pointers.push_back(&m);
        }
        const Carrier carrier(pointers);
        const UnifiedCell cell = group_cell(std::move(copies), {0, 0, 0}, hi, counts, &made);
        std::printf("%s: sent %.6f, left unhindered %.6f, after an event %.6f, absorbed %.6f, cut %.6f\n", name.c_str(), double(made.sent),
                    double(made.sent_straight), double(made.sent_scattered), double(made.sent_absorbed), double(made.sent_cut));
        hold("  what the lamps send, over their power", made.sent / power, 1, numerics().check_two_level);
        hold("  what left, was absorbed and was cut, over it",
             (made.sent_straight + made.sent_scattered + made.sent_absorbed + made.sent_cut) / made.sent, 1,
             numerics().check_two_level);
        if (alone) {
            hold("  a lamp alone: all of it leaves unhindered", made.sent_straight / made.sent, 1, numerics().check_two_level);
        }
        const CellEntries e = box_entries(cell.geometry);
        const std::vector<SourceVector> form = cell.callbacks.express_source(e);
        Real straight = 0, scattered = 0;
        for (const Colour& c : form.at(0).values) {
            straight += c.x;
        }
        for (const Colour& c : form.at(1).values) {
            scattered += c.x;
        }
        hold("  its form on the entries, over what left unhindered", straight / made.sent_straight, 1, numerics().check_two_level);
        hold("  on the private unknown, against what left after an event", scattered / made.sent, made.sent_scattered / made.sent, numerics().check_two_level);
        // Lines from all sides, evenly by the measure of the box: the group's answer, and the members' own.
        const int lines = 400000;
        const Real measure = PI * surface(hi);
        Real one = 0, one_square = 0, other = 0, other_square = 0;
        for (int l = 0; l < lines; ++l) {
            const auto u = [l](std::uint64_t p) { return keyed_uniform(9, 0, static_cast<std::uint64_t>(l), p); };
            Real at = u(1) * surface(hi);
            Line line;
            line.carries = Line::Carries::RADIANCE;
            line.face = 0;
            while (line.face < 5 && at >= cell.geometry.faces[static_cast<std::size_t>(line.face)].scale()) {
                at -= cell.geometry.faces[static_cast<std::size_t>(line.face)].scale();
                ++line.face;
            }
            line.st = {u(2), u(3)};
            const FaceGeometry& face = cell.geometry.faces[static_cast<std::size_t>(line.face)];
            line.direction = face_square_direction(face.frame(), {u(4), u(5)}, false);
            Rows row;
            const Real a = cell.rays.answer(line, row).radiance.x, b = first_met(carrier, cell.placement.to_world(face.point(line.st)), line.direction);
            one += a / lines;
            one_square += a * a / lines;
            other += b / lines;
            other_square += b * b / lines;
        }
        const auto error = [lines](Real mean, Real square) { return std::sqrt(std::max<Real>(0, square - mean * mean) / lines); };
        const Real apart = std::hypot(error(one, one_square), error(other, other_square)) * measure / made.sent;
        hold("  the light of the group's lines, over what was sent", one * measure / made.sent, made.sent_straight / made.sent,
             STANDARD_ERRORS * error(one, one_square) * measure / made.sent);
        hold("  against lines through the members themselves", one * measure / made.sent, other * measure / made.sent, STANDARD_ERRORS * apart);
        // From a point: the draws, and the same integral over the faces.
        for (const Vec3 away : {Vec3{0.2, -0.5, 0.3}, Vec3{1.6, -2.1, 0.9}, Vec3{-4, 0.7, 6}}) {
            const Vec3 x = cell.placement.to_local(away);
            Real sum = 0, square = 0, density = std::numeric_limits<Real>::infinity();
            const int draws = 200000;
            for (int l = 0; l < draws; ++l) {
                const SourceToward t = cell.source.toward(x, {keyed_uniform(11, 0, static_cast<std::uint64_t>(l), 1), keyed_uniform(11, 0, static_cast<std::uint64_t>(l), 2)});
                const Vec3 to = x - t.point;
                const Real r2 = dot(to, to), cosine = dot(to, t.normal) / std::sqrt(r2), v = t.radiance.x * cosine / (r2 * t.density);
                sum += v / draws;
                square += v * v / draws;
                density = std::min(density, t.density * r2 / cosine);
            }
            constexpr int SIDE = 512;
            Real whole = 0;
            for (int f = 0; f < 6; ++f) {
                const FaceGeometry& face = cell.geometry.faces[static_cast<std::size_t>(f)];
                for (int k = 0; k < SIDE * SIDE && dot(x - face.origin, face.normal()) > 0; ++k) {
                    Line line;
                    line.carries = Line::Carries::RADIANCE;
                    line.face = f;
                    line.st = {(k % SIDE + Real(0.5)) / SIDE, (k / SIDE + Real(0.5)) / SIDE};
                    const Vec3 to = x - face.point(line.st);
                    line.direction = normalize(Real(-1) * to);
                    Rows row;
                    whole += cell.rays.answer(line, row).radiance.x * dot(to, face.normal()) / (length(to) * dot(to, to)) * face.scale() / (SIDE * SIDE);
                }
            }
            const Real off = std::sqrt(std::max<Real>(0, square - sum * sum) / draws);
            hold("  toward a point: the draws over the sum", whole > 0 ? sum / whole : Real(1), 1, whole > 0 ? STANDARD_ERRORS * off / whole + Real(0.002) : Real(0));
            hold("    their least density is not under its bound", density >= cell.source.toward_density_lower(x) * (1 - numerics().check_two_level) ? 1 : 0, 1, 0);
        }
    }

}  // namespace

int main() {
    const Vec3 box{1, 0.8, 1.2}, lo{0.3, 0.2, 0.4}, hi{0.7, 0.6, 0.7};
    const Real meets = surface(hi - lo) / surface(box);
    group_of("one black body", {body(lo, hi, 0)}, box, 1 - meets, 0, false);
    group_of("one body that reflects half", {body(lo, hi, 0.5)}, box, 1 - meets, meets / 2, false);
    group_of("one body that reflects half", {body(lo, hi, 0.5)}, box, 1 - meets, meets / 2, false, 8);
    std::vector<UnifiedCell> many;
    for (int k = 0; k < 27; ++k) {
        const Vec3 at{Real(0.05) + Real(0.32) * (k % 3), Real(0.05) + Real(0.25) * (k / 3 % 3), Real(0.1) + Real(0.38) * (k / 9)};
        many.push_back(body(at, at + Vec3{0.2, 0.15, 0.22}, 1));
    }
    group_of("27 white bodies", many, box, -1, 0, true);
    group_of("27 white bodies", std::move(many), box, -1, 0, true, 8);
    // Walls round about that give all back, open above: a line meets them many times.
    const std::vector<UnifiedCell> walls{body({0, 0, 0}, {1, 0.05, 1.2}, 1), body({0, 0.05, 0}, {0.05, 0.8, 1.2}, 1), body({0.95, 0.05, 0}, {1, 0.8, 1.2}, 1),
                                         body({0.05, 0.05, 0}, {0.95, 0.8, 0.05}, 1), body({0.05, 0.05, 1.15}, {0.95, 0.8, 1.2}, 1)};
    for (const int one_in : {1, 8}) {
        group_of("bright walls inside", walls, box, -1, 0, true, one_in);
    }
    const Vec3 a{0.35, 0.3, 0.4}, b{0.6, 0.45, 0.7};
    const Real power = PI * Real(3) * (b.x - a.x) * (b.z - a.z);
    lamps_inside("a lamp alone", {lamp_at(a, b, 2, 3)}, box, power, true);
    lamps_inside("a lamp over a body that reflects half", {lamp_at(a, b, 2, 3), body({0.2, 0.05, 0.3}, {0.5, 0.2, 0.9}, 0.5)}, box, power, false);
    lamps_inside("the same, one line in 8 goes on", {lamp_at(a, b, 2, 3), body({0.2, 0.05, 0.3}, {0.5, 0.2, 0.9}, 0.5)}, box, power, false, 8);
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
