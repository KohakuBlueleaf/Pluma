#include "sky_parts.hpp"

#include <algorithm>
#include <cmath>
#include <memory>

#include "bolt/core/squares.hpp"

namespace bolt::empty_detail {

    namespace {

        // The blocks: block row b holds the pixel rows first(b, rows, height) up to that of b + 1, the columns alike.
        struct Blocks {
            EnvironmentMap map;
            Sphere scene;
            int rows, columns;
            // By block column and pixel row: the chance of the row's pixels in the column.
            std::vector<Real> of_row;
            std::vector<Real> share;

            static int first(int block, int blocks, int pixels) {
                return static_cast<int>(static_cast<long long>(block) * pixels / blocks);
            }
            static int holding(int pixel, int blocks, int pixels) {
                int b = static_cast<int>(static_cast<long long>(pixel) * blocks / pixels);
                while (b + 1 < blocks && first(b + 1, blocks, pixels) <= pixel) {
                    ++b;
                }
                return b;
            }
            Real row_chance(int column, int row) const {
                return of_row[static_cast<std::size_t>(column) * static_cast<std::size_t>(map.height()) +
                              static_cast<std::size_t>(row)];
            }
        };

        // The integral of the direction over the solid angle of a pixel.
        Vec3 pixel_moment(const EnvironmentMap& map, int row, int column) {
            const Real a = PI * row / map.height(), b = PI * (row + 1) / map.height(),
                       f = 2 * PI * column / map.width(), g = 2 * PI * (column + 1) / map.width();
            // Of sin^2 and of sin cos over the polar angle.
            const Real across = Real(0.5) * ((b - a) - Real(0.5) * (std::sin(2 * b) - std::sin(2 * a)));
            const Real up = Real(0.5) * (std::sin(b) * std::sin(b) - std::sin(a) * std::sin(a));
            return {across * (std::sin(g) - std::sin(f)), up * (g - f), across * (std::cos(f) - std::cos(g))};
        }

        // Which of the `count` chances from `at(0)` on holds the number u of their sum; u goes on within it.
        template <class At> int pick(int count, Real sum, Real* u, At at) {
            Real left = *u * sum;
            int last = -1;
            for (int k = 0; k < count; ++k) {
                const Real chance = at(k);
                if (chance > 0.0) {
                    last = k;
                    if (left < chance) {
                        break;
                    }
                    left -= chance;
                }
            }
            *u = last < 0 ? Real(0.0) : std::clamp<Real>(left / at(last), 0.0, 1.0);
            return last;
        }

    }  // namespace

    BroadParts parts_of(const EnvironmentMap& map, const Sphere& scene, int rows) {
        rows = std::clamp(rows, 1, std::min(map.height(), std::max(1, map.width() / 2)));
        const int columns = std::min(2 * rows, map.width());
        auto blocks = std::make_shared<Blocks>(Blocks{map, scene, rows, columns, {}, {}});
        const auto count = static_cast<std::size_t>(rows) * static_cast<std::size_t>(columns);
        blocks->share.assign(count, 0.0);
        blocks->of_row.assign(static_cast<std::size_t>(columns) * static_cast<std::size_t>(map.height()), 0.0);
        BroadParts out;
        out.rows = rows;
        out.columns = columns;
        out.middle.resize(count);
        out.solid_angle.resize(count);
        out.moment.resize(count);
        for (int r = 0; r <= rows; ++r) {
            out.polar.push_back(PI * Blocks::first(r, rows, map.height()) / map.height());
        }
        for (int c = 0; c <= columns; ++c) {
            out.azimuth.push_back(2 * PI * Blocks::first(c, columns, map.width()) / map.width());
        }
        for (int r = 0; r < rows; ++r) {
            const int j0 = Blocks::first(r, rows, map.height()), j1 = Blocks::first(r + 1, rows, map.height());
            const Real top = std::cos(PI * j0 / map.height()), bottom = std::cos(PI * j1 / map.height());
            const Real cosine = Real(0.5) * (top + bottom),
                       sine = std::sqrt(std::max<Real>(0.0, 1.0 - cosine * cosine));
            for (int c = 0; c < columns; ++c) {
                const auto k = static_cast<std::size_t>(r * columns + c);
                const int i0 = Blocks::first(c, columns, map.width()), i1 = Blocks::first(c + 1, columns, map.width());
                const Real phi = PI * (i0 + i1) / map.width();
                out.middle[k] = {sine * std::cos(phi), cosine, sine * std::sin(phi)};
                out.solid_angle[k] = (2.0 * PI * (i1 - i0) / map.width()) * (top - bottom);
                Real sum = 0.0;
                for (int j = j0; j < j1; ++j) {
                    Real row = 0.0;
                    for (int i = i0; i < i1; ++i) {
                        row += map.chance(j, i);
                    }
                    blocks->of_row[static_cast<std::size_t>(c) * static_cast<std::size_t>(map.height()) +
                                   static_cast<std::size_t>(j)] = row;
                    sum += row;
                }
                blocks->share[k] = sum;
                for (int j = j0; j < j1; ++j) {
                    for (int i = i0; i < i1; ++i) {
                        const Colour radiance = map.within(j, i, {Real(0.5), Real(0.5)}).radiance;
                        const Vec3 direction = pixel_moment(map, j, i);
                        for (int ch = 0; ch < 3; ++ch) {
                            out.moment[k][static_cast<std::size_t>(ch)] =
                                out.moment[k][static_cast<std::size_t>(ch)] + radiance[ch] * direction;
                        }
                    }
                }
            }
        }
        out.share = blocks->share;
        out.of = [blocks](Vec3 d) {
            int j = 0, i = 0;
            blocks->map.pixel_of(d, &j, &i);
            return Blocks::holding(j, blocks->rows, blocks->map.height()) * blocks->columns +
                   Blocks::holding(i, blocks->columns, blocks->map.width());
        };
        out.toward = [blocks](Vec3 x, int part, Vec2 u) {
            const Blocks& b = *blocks;
            const int r = part / b.columns, c = part % b.columns;
            const int j0 = Blocks::first(r, b.rows, b.map.height()), j1 = Blocks::first(r + 1, b.rows, b.map.height());
            const int i0 = Blocks::first(c, b.columns, b.map.width()),
                      i1 = Blocks::first(c + 1, b.columns, b.map.width());
            const Real share = b.share[static_cast<std::size_t>(part)];
            SourceToward t;
            t.reachable = true;
            t.measure = DensityMeasure::SOLID_ANGLE;
            if (!(share > 0.0)) {
                return t;
            }
            const int j = j0 + pick(j1 - j0, share, &u.x, [&](int k) { return b.row_chance(c, j0 + k); });
            const int i = i0 + pick(i1 - i0, b.row_chance(c, j), &u.y, [&](int k) { return b.map.chance(j, i0 + k); });
            const EnvironmentMap::Draw d = b.map.within(j, i, u);
            t.point = beyond(b.scene, x, d.direction);
            t.normal = -1.0 * d.direction;
            t.radiance = d.radiance;
            t.density = d.density / share;
            return t;
        };
        out.along = [blocks](Vec3 x, Vec3 d) {
            SourceToward t;
            t.reachable = true;
            t.measure = DensityMeasure::SOLID_ANGLE;
            t.point = beyond(blocks->scene, x, d);
            t.normal = -1.0 * d;
            t.radiance = blocks->map.radiance(d);
            t.density = blocks->map.density(d);
            return t;
        };
        return out;
    }

}  // namespace bolt::empty_detail
