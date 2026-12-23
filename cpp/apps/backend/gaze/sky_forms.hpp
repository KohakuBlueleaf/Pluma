// The light of a sky by hand (docs/gaze.md 9): that on a side that sees all of its half of the sky, a closed form where
// the radiance depends on the elevation alone, and what a polygon hides or shows of it. The sky is given in rows of
// equal polar angle from the +y axis, each of one radiance or of as many as it has columns, as an environment map holds
// it. Header only.
#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/frontend/empty/empty_space.hpp"
#include "closed_forms.hpp"

namespace bolt::truth {

    struct Sky {
        // The radiance of each row from the top; one row: the same from every direction, below the horizon too.
        std::vector<Colour> row;
        // Of a sky that depends on the azimuth too: its columns a row; then `row` holds them row after row.
        int columns = 1;

        Colour radiance(Vec3 d) const {
            const std::size_t rows = row.size() / static_cast<std::size_t>(columns);
            const Real polar = std::acos(std::clamp<Real>(d.y / length(d), -1.0, 1.0));
            const std::size_t j = std::min(rows - 1, static_cast<std::size_t>(static_cast<Real>(rows) * polar / PI));
            const Real around = std::atan2(d.z, d.x);
            const std::size_t i = static_cast<std::size_t>(
                std::min(columns - 1, static_cast<int>((around < 0.0 ? around + 2.0 * PI : around) / (2.0 * PI) *
                                                       static_cast<Real>(columns))));
            return row[j * static_cast<std::size_t>(columns) + i];
        }

        // The irradiance over pi on a side of normal +y or -y that sees its whole half of the sky: a row between the
        // polar angles a and b has the share sin^2 b - sin^2 a.
        Colour level(bool up) const {
            if (columns > 1) {
                return by_pixels({0.0, up ? 1.0 : -1.0, 0.0});
            }
            Colour sum{};
            for (std::size_t j = 0; j < row.size(); ++j) {
                Real a = PI * static_cast<Real>(j) / static_cast<Real>(row.size());
                Real b = PI * static_cast<Real>(j + 1) / static_cast<Real>(row.size());
                a = up ? std::min<Real>(a, PI / 2) : std::max<Real>(a, PI / 2);
                b = up ? std::min<Real>(b, PI / 2) : std::max<Real>(b, PI / 2);
                sum = sum + std::fabs(std::sin(b) * std::sin(b) - std::sin(a) * std::sin(a)) * row[j];
            }
            return sum;
        }

        // The same on an upright side: the row has the share (b - sin b cos b - a + sin a cos a) / pi.
        Colour upright() const {
            Colour sum{};
            for (std::size_t j = 0; j < row.size(); ++j) {
                const Real a = PI * static_cast<Real>(j) / static_cast<Real>(row.size());
                const Real b = PI * static_cast<Real>(j + 1) / static_cast<Real>(row.size());
                sum = sum + ((b - std::sin(b) * std::cos(b) - a + std::sin(a) * std::cos(a)) / PI) * row[j];
            }
            return sum;
        }

        // The irradiance over pi that comes from the directions of a planar convex polygon: its triangles about the
        // first corner, each cut in four `levels` times, each part by its view share and the sky in its middle.
        Colour through(Vec3 x, Vec3 n, const Corners& polygon, int levels) const {
            if (row.size() == 1) {
                return view_share(x, n, polygon) * row[0];
            }
            Colour sum{};
            for (std::size_t i = 1; i + 1 < polygon.size(); ++i) {
                sum = sum + part(x, n, polygon[0], polygon[i], polygon[i + 1], levels);
            }
            return sum;
        }

        // The irradiance over pi on a side of normal n that sees its whole half: the pixels' middles by their solid
        // angle.
        Colour by_pixels(Vec3 n) const {
            Colour sum{};
            const int rows = static_cast<int>(row.size()) / columns;
            for (int j = 0; j < rows; ++j) {
                const Real a = PI * static_cast<Real>(j) / static_cast<Real>(rows);
                const Real b = PI * static_cast<Real>(j + 1) / static_cast<Real>(rows), polar = 0.5 * (a + b);
                const Real solid = 2.0 * PI / static_cast<Real>(columns) * (std::cos(a) - std::cos(b));
                for (int i = 0; i < columns; ++i) {
                    const Real around = 2.0 * PI * (static_cast<Real>(i) + Real(0.5)) / static_cast<Real>(columns);
                    const Vec3 d{std::sin(polar) * std::cos(around), std::cos(polar),
                                 std::sin(polar) * std::sin(around)};
                    sum = sum + (std::max<Real>(0.0, dot(d, n)) * solid / PI) *
                                    row[static_cast<std::size_t>(j) * static_cast<std::size_t>(columns) +
                                        static_cast<std::size_t>(i)];
                }
            }
            return sum;
        }

        UnifiedCell cell(Vec3 centre, Real radius) const {
            EmptySpace space(centre, radius);
            if (row.size() == 1) {
                space.add(ConstantEnvironment{row[0]});
            } else {
                std::vector<Real> rgb;
                for (const Colour& c : row) {
                    rgb.insert(rgb.end(), {c.x, c.y, c.z});
                }
                space.add(EnvironmentMap(columns, static_cast<int>(row.size()) / columns, rgb));
            }
            return space.unified();
        }

    private:
        Colour part(Vec3 x, Vec3 n, Vec3 a, Vec3 b, Vec3 c, int levels) const {
            if (levels == 0) {
                return view_share(x, n, {a, b, c}) * radiance((1.0 / 3.0) * (a + b + c) - x);
            }
            const Vec3 ab = 0.5 * (a + b), bc = 0.5 * (b + c), ca = 0.5 * (c + a);
            return part(x, n, a, ab, ca, levels - 1) + part(x, n, ab, b, bc, levels - 1) +
                   part(x, n, ca, bc, c, levels - 1) + part(x, n, ab, bc, ca, levels - 1);
        }
    };

    // The skies of the cases. UNIFORM: the same everywhere, below the horizon too. GRADIENT, a clear day's: from a blue
    // zenith to a horizon two to four times brighter, over a dark ground. SUNSET, the sky of the scene kit's arcade:
    // such a gradient by the root of the height, with a disc .1 radians wide around the sun, four times as bright.
    // HORIZON: dark below the horizon, dim above it and twenty times brighter in the 11 degrees over it.
    enum class SkyKind { UNIFORM, GRADIENT, SUNSET, HORIZON };

    inline Sky sky_of(SkyKind kind) {
        const Colour dim{1.0, 1.5, 2.0};
        if (kind == SkyKind::UNIFORM) {
            return {{dim}};
        }
        if (kind == SkyKind::GRADIENT) {
            const Colour zenith{0.18, 0.32, 0.75}, low{0.7, 0.75, 0.85}, ground{0.25, 0.22, 0.18};
            std::vector<Colour> row(64, ground);
            for (std::size_t j = 0; j < 32; ++j) {
                const Real height = std::cos(PI * (static_cast<Real>(j) + Real(0.5)) / 64.0);
                row[j] = height * zenith + (Real(1.0) - height) * low;
            }
            return {row};
        }
        if (kind == SkyKind::SUNSET) {
            const Colour zenith{0.18, 0.32, 0.75}, low{0.7, 0.75, 0.85}, ground{0.25, 0.22, 0.18}, glow{3.0, 2.4, 1.6};
            const Vec3 sun = normalize(Vec3{-0.5, 0.6, 0.62});
            constexpr int W = 512, H = 256;
            Sky sky;
            sky.columns = W;
            for (int j = 0; j < H; ++j) {
                for (int i = 0; i < W; ++i) {
                    const Real polar = PI * (static_cast<Real>(j) + Real(0.5)) / H;
                    const Real around = 2.0 * PI * (static_cast<Real>(i) + Real(0.5)) / W;
                    const Vec3 d{std::sin(polar) * std::cos(around), std::cos(polar),
                                 std::sin(polar) * std::sin(around)};
                    const Real height = std::sqrt(std::max<Real>(0.0, d.y));
                    Colour c = d.y >= 0.0 ? (Real(1.0) - height) * low + height * zenith : ground;
                    if (dot(d, sun) > std::cos(Real(0.1))) {
                        c = glow;
                    }
                    sky.row.push_back(Real(0.8) * c);
                }
            }
            return sky;
        }
        std::vector<Colour> row(16, Colour{});
        std::fill(row.begin(), row.begin() + 7, dim);
        row[7] = 20.0 * dim;
        return {row};
    }

}  // namespace bolt::truth
