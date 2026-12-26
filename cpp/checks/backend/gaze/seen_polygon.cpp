// A face as a point sees it (docs/gaze.md 7): its solid angle against the closed form of a rectangle, near and far, and
// points drawn evenly by it: every part of the face gets the share of the points that its own solid angle is.
#include "../../../src/backend/gaze/sources/points/seen_polygon.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/geometry/polygon.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-72s %.8g  expected %.8g  off %.1e  allowed %.1e%s\n", what.c_str(), double(got), double(expected),
                    double(got - expected), double(allowed), good ? "" : "  FAILED");
    }

    FaceGeometry rectangle(Vec2 lo, Vec2 hi) {
        FaceGeometry g;
        g.origin = {0.3, 0.2, -0.1};
        g.eu = {2, 0, 0};
        g.ev = {0, 0.5, 0};
        g.polygon = {lo, {hi.x, lo.y}, hi, {lo.x, hi.y}};
        return g;
    }

    // The rectangle from the point (x, y, h) of its own axes, h over its plane.
    Real closed_form(Vec2 lo, Vec2 hi, Vec3 p) {
        const auto corner = [&](Real a, Real b) { return std::atan(a * b / (p.z * std::sqrt(a * a + b * b + p.z * p.z))); };
        const Real x0 = lo.x - p.x, x1 = hi.x - p.x, y0 = lo.y - p.y, y1 = hi.y - p.y;
        return corner(x1, y1) - corner(x0, y1) - corner(x1, y0) + corner(x0, y0);
    }

    Real part_of(const FaceGeometry& face, Vec2 lo, Vec2 hi, Vec3 x) {
        return solid_angle_of(face, {lo, {hi.x, lo.y}, hi, {lo.x, hi.y}}, x);
    }

    // Straight over the line where the polygon is split in triangles, ever nearer: the light of a face of radiance 1
    // on a surface that looks at it there is pi, less what passes beside the face.
    void over_the_diagonal(const FaceGeometry& face) {
        constexpr int M = 64;
        for (const Real height : {Real(1e-1), Real(1e-3), Real(1e-5), Real(1e-6), Real(1e-7), Real(1e-9)}) {
            // Far nearer than two faces that are taken for one plane, the rounding of x itself decides.
            if (height < 1e-5 && height < 2 * numerics().shared_plane_gap) {
                continue;
            }
            for (const Real along : {Real(0.5), Real(0.25)}) {
                // Exact in every type: the origin of the face is 0.
                const Vec3 x = Vec3{2 * along, Real(0.5) * along, height};
                const SeenPolygon seen(face, face.polygon, x);
                Real sum = 0;
                for (int i = 0; i < 2 * M; ++i) for (int j = 0; j < M; ++j) for (int k = 0; k < M; ++k) {
                    const Vec3 to = face.point(seen.at((i + Real(0.5)) / (2 * M), {(j + Real(0.5)) / M, (k + Real(0.5)) / M})) - x;
                    sum += height / length(to);
                }
                // What a rectangle a by b with a corner under x brings, four times.
                Real expected = 0;
                for (const Real a : {2 * along, 2 - 2 * along}) for (const Real b : {along / 2, (1 - along) / 2}) {
                    const Real p = std::sqrt(a * a + height * height), q = std::sqrt(b * b + height * height);
                    expected += (a / p * std::atan(b / p) + b / q * std::atan(a / q)) / 2;
                }
                char name[80];
                std::snprintf(name, sizeof name, "%.0e over the diagonal at %.2f: the light", double(height), double(along));
                hold(name, seen.solid_angle() * sum / (2 * M * M * M), expected, 2 * PI / M);
            }
        }
    }
}  // namespace

int main() {
    const FaceGeometry face = rectangle({0, 0}, {1, 1});
    // In the face's own axes it is 2 by 0.5; the points: over it, beside it, and along a slope ever further away.
    struct Case {
        const char* name;
        Vec3 from;
    };
    const Case cases[] = {{"0.0001 over it", {0.7, 0.2, 1e-4}}, {"0.01 over it", {0.7, 0.2, 0.01}},
                          {"1 over it", {0.7, 0.2, 1}},         {"beside it, 0.01 over its plane", {2.5, 0.8, 0.01}},
                          {"10 away", {7, -5, 6}},              {"1000 away", {700, -500, 600}},
                          {"100000 away", {7e4, -5e4, 6e4}}};
    constexpr int M = 96;
    // What the border of a part can change in the count of a lattice of M x M x 2 M points.
    constexpr Real LATTICE = Real(1) / (2 * M);
    for (const Case& c : cases) {
        const Vec3 x = face.origin + c.from;
        const SeenPolygon seen(face, face.polygon, x);
        const Vec3 to = Vec3{1, 0.25, 0} - c.from;
        const Real r = length(to), small = 1 / (r * r);
        // Far away the four corners of the closed form cancel; there the solid angle is A h / r^3 but for a share of
        // the order of (size / r)^2.
        const bool far = r > 100;
        const Real expected = far ? c.from.z / (r * r * r) : closed_form({0, 0}, {2, 0.5}, c.from);
        const Real round = numerics().check_rows_class_mean;
        hold(std::string(c.name) + ": the solid angle", seen.solid_angle(), expected, (far ? 5 * small + round : round) * expected);
        // Four parts, cut at (0.3, 0.6).
        const Vec2 cut{0.3, 0.6};
        Real share[4] = {}, whole = 0;
        long outside = 0;
        for (int i = 0; i < 2 * M; ++i) for (int j = 0; j < M; ++j) for (int k = 0; k < M; ++k) {
            const Vec2 st = seen.at((i + Real(0.5)) / (2 * M), {(j + Real(0.5)) / M, (k + Real(0.5)) / M});
            outside += st.x >= 0 && st.x <= 1 && st.y >= 0 && st.y <= 1 ? 0 : 1;
            share[(st.x > cut.x ? 1 : 0) + (st.y > cut.y ? 2 : 0)] += 1;
            whole += 1;
        }
        for (int q = 0; q < 4; ++q) {
            const Vec2 lo{q % 2 ? cut.x : 0, q / 2 ? cut.y : 0}, hi{q % 2 ? 1 : cut.x, q / 2 ? 1 : cut.y};
            hold("  part " + std::to_string(q) + ": its share of the points", share[q] / whole,
                 part_of(face, lo, hi, x) / seen.solid_angle(), LATTICE);
        }
        hold("  points outside the face", static_cast<Real>(outside) / whole, 0, round);
    }
    FaceGeometry flat = face;
    flat.origin = {0, 0, 0};
    over_the_diagonal(flat);
    hold("from behind", solid_angle_of(face, face.polygon, face.origin + Vec3{1, 0.2, -1}), 0, 0);
    hold("from its plane", solid_angle_of(face, face.polygon, face.origin + Vec3{3, 0.2, 0}), 0, 0);
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
