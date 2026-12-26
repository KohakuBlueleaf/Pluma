// The even directions of the places (docs/read_halves.md 4d): a lattice of rank 1 on the square that falls into parts,
// each of which is even too, and the density by which the square's points are directions.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

#include "../../line_keys.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/core/vec.hpp"

namespace bolt::front {

    // The directions of a place, by their cosine to its normal, lie by (cosine + 1/2) / (2 pi) to a steradian. An event
    // that reads the place has a normal of its own and an answer that does not fall to 0 at the place's horizon, so
    // neither may the density.
    inline Real place_density(Real cosine) {
        return (cosine + Real(0.5)) / (2 * PI);
    }
    // What one of them stands for in a mean over the hemisphere by the cosine: 1 in the mean, 4/3 at the most.
    inline Real cosine_share(Real cosine) {
        return cosine / (PI * place_density(cosine));
    }
    // The direction of a point of the square, by that density: the turn is that of `square_direction`.
    inline Vec3 place_direction(const Frame& f, Vec2 s) {
        const Vec2 d = square_to_disc(s);
        const Real within = std::min(Real(1), d.x * d.x + d.y * d.y);  // evenly in [0, 1], as the share above a cosine
        const Real cosine = (std::sqrt(1 + 8 * (1 - within)) - 1) / 2;
        const Real wide = within > 0 ? std::sqrt(std::max(Real(0), 1 - cosine * cosine) / within) : Real(0);
        return (wide * d.x) * f.t1 + (wide * d.y) * f.t2 + cosine * f.m;
    }

    // The stride of n points whose nearest two lie farthest apart on the torus, for the whole and for each of its
    // `parts` (every parts-th point) alike, both by their number.
    inline int even_stride(int n, int parts) {
        int best = 1;
        std::int64_t most = -1;
        for (int stride = 1; stride < n; ++stride) {
            if (std::gcd(stride, n) != 1) {
                continue;
            }
            // (Squares in steps of 1 / n; a part has fewer points, which may lie farther apart by as much.)
            std::int64_t least = std::int64_t(2) * n * n;
            for (int j = 1; j < n && least > most; ++j) {
                const int across = static_cast<int>(std::int64_t(j) * stride % n);
                const std::int64_t a = std::min(j, n - j), b = std::min(across, n - across), square = a * a + b * b;
                least = std::min(least, parts * square);
                least = j % parts == 0 ? std::min(least, square) : least;
            }
            if (least > most) {
                most = least;
                best = stride;
            }
        }
        return best;
    }

    // The n points, moved by `shift`.
    inline std::vector<Vec2> even_lattice(int n, int parts, Vec2 shift) {
        const std::int64_t stride = even_stride(n, parts);
        std::vector<Vec2> out;
        for (int j = 0; j < n; ++j) {
            out.push_back(
                {line_keys::shifted(j, n, shift.x), line_keys::shifted(static_cast<int>(j * stride % n), n, shift.y)});
        }
        return out;
    }

}  // namespace bolt::front
