// The keyed numbers of the read's lines and the lattices they shift: what each number decides, the points of a
// lattice on the unit square (docs/implementation/read.md 7.1). One definition for every walk of the read.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>

#include "bolt/core/colour.hpp"

namespace bolt::line_keys {

    // What a number of the read decides (with the line's key).
    inline constexpr std::uint64_t PURPOSE_LINE = 100;            // + 2 i
    inline constexpr std::uint64_t PURPOSE_CONNECTION = 1000;     // + 2 k
    inline constexpr std::uint64_t PURPOSE_POINTS = 2000;         // + 2 k
    inline constexpr std::uint64_t PURPOSE_LATTICE = 3000;        // + 0, 1
    inline constexpr std::uint64_t PURPOSE_LAMP_CHOICE = 3200;    // which lamps an event takes
    inline constexpr std::uint64_t PURPOSE_LAMP_POINT = 3201;     // + 0, 1
    inline constexpr std::uint64_t PURPOSE_PLACE = 3203;          // which places of unfound light an event takes
    inline constexpr std::uint64_t PURPOSE_AIM = 3220;            // which points of patches the places go to
    inline constexpr std::uint64_t PURPOSE_LAMP_KEPT = 3204;      // which of the lamps drawn for a lobe
    inline constexpr std::uint64_t PURPOSE_PIXEL_REGION = 3205;   // where in its pixel a line goes on: + 0 to 3
    inline constexpr std::uint64_t PURPOSE_SKY_CHOICE = 3210;     // which squares of the sky an event takes
    inline constexpr std::uint64_t PURPOSE_SKY_POINT = 3211;      // + 0, 1
    inline constexpr std::uint64_t PURPOSE_SKY_LOBE = 3216;       // + 0, 1: those along the event's own law
    inline constexpr std::uint64_t PURPOSE_LOBE_SKY = 3218;       // which lines of its narrow lobes look for the sky
    inline constexpr std::uint64_t PURPOSE_SKY_REST = 3213;       // + 0, 1, 2: what a law departs from its closed form
    inline constexpr std::uint64_t PURPOSE_LATTICE_PICK = 3100;   // which line of a lobe's lattice goes on
    inline constexpr std::uint64_t PURPOSE_LATTICE_LAMPS = 3101;  // through which the lamps are asked
    inline constexpr std::uint64_t PURPOSE_BRANCH_PICK = 3102;    // which branch goes on alone
    inline constexpr std::uint64_t SHELL_DRAW = 0x84dbaac326a905bfULL;  // the control of a continued line
    inline constexpr std::uint64_t KEY_STEP = 0x51ed2701f3a5c2b7ULL;
    inline constexpr std::uint64_t KEY_LINE = 0x2545f4914f6cdd1dULL;
    inline constexpr std::uint64_t KEY_LATTICE = 0x9e6c63d0876a9a99ULL;
    inline constexpr std::uint64_t KEY_TRIAL = 0xd1b54a32d192ed03ULL;

    // The two numbers of source k at an event. The ranges above hold 500 sources; those beyond have a range of their
    // own, far from every other purpose.
    inline constexpr std::uint64_t SOURCES_IN_RANGE = 500, PURPOSE_FAR_SOURCES = std::uint64_t{1} << 32;
    inline constexpr std::uint64_t purpose_connection(std::uint64_t k) {
        return k < SOURCES_IN_RANGE ? PURPOSE_CONNECTION + 2 * k : PURPOSE_FAR_SOURCES + 4 * k;
    }
    inline constexpr std::uint64_t purpose_points(std::uint64_t k) {
        return k < SOURCES_IN_RANGE ? PURPOSE_POINTS + 2 * k : PURPOSE_FAR_SOURCES + 4 * k + 2;
    }

    inline Real largest(Colour c) {
        return std::max({c.x, c.y, c.z});
    }

    // num / den per channel, 0 where den is 0: a weight relative to another.
    inline Colour ratio(Colour num, Colour den) {
        return {den.x > 0.0 ? num.x / den.x : Real(0.0), den.y > 0.0 ? num.y / den.y : Real(0.0),
                den.z > 0.0 ? num.z / den.z : Real(0.0)};
    }

    // The lattice point a of g, shifted by the offset o (wrapped into [0, 1)).
    inline Real shifted(int a, int g, Real o) {
        const Real x = (static_cast<Real>(a) + 0.5) / static_cast<Real>(g) + o;
        return x - std::floor(x);
    }

    // The j-th point of a lattice of the unit square turned by `shift` on the torus: j steps of the pair (1/rho,
    // 1/rho^2), rho the plastic number. The steps are irrational, so no run of points repeats one phase of a
    // periodic order (the first coordinate of a connection picks a triangle of a source's list, and a mesh lists
    // its triangles in a symmetric order: equal steps of 1/4 pick four turned copies of one triangle), and the
    // first n points are spread evenly for every n. With a uniform shift each point is uniform and the mean of n is
    // unbiased; point 0 is the shift itself. The steps are exact (whole numbers modulo 2^32).
    inline Vec2 lattice_point(int j, Vec2 shift) {
        constexpr std::uint32_t A = 3242174889u, B = 2447445414u;  // 2^32 / rho and 2^32 / rho^2
        const Real scale = Real(1) / Real(4294967296);
        const std::uint32_t n = static_cast<std::uint32_t>(j);
        const Real x = static_cast<Real>(n * A) * scale + shift.x, y = static_cast<Real>(n * B) * scale + shift.y;
        return {x - std::floor(x), y - std::floor(y)};
    }

    // The j-th of `n` points whose first numbers are even steps, moved by `shift`, and whose second are the lattice's:
    // a draw that picks a part of a law by its first number gives each part its share of the n, to within one.
    inline Vec2 even_point(int j, int n, Vec2 shift) {
        return {(static_cast<Real>(j) + shift.x - std::floor(shift.x)) / static_cast<Real>(n),
                lattice_point(j, shift).y};
    }

    // `n` draws at even steps, moved by `shift`, along the chances of `count` things, which add to 1: calls `take`
    // with the draw's number, the thing it falls on, and where inside the thing's own it falls. That is as good as
    // a number of its own, and even over the thing for the draws that share it.
    template <class Chance, class Take>
    void at_even_steps(std::size_t count, const Chance& chance_of, int n, Real shift, const Take& take) {
        std::size_t k = 0, last = 0;
        Real before = 0, chance = chance_of(0);
        for (int j = 0; j < n; ++j) {
            const Real u = (static_cast<Real>(j) + shift) / static_cast<Real>(n);
            while (k + 1 < count && !(u < before + chance)) {
                last = chance > 0 ? k : last;
                before += chance;
                chance = chance_of(++k);
            }
            // (Rounding may leave the last draw behind the last thing that has a chance.)
            if (chance > 0) {
                take(j, k, std::clamp((u - before) / chance, Real(0), Real(1)));
            } else {
                take(j, last, Real(1));
            }
        }
    }

    // The j-th of `n` places in golden steps: the first few are spread evenly whatever n.
    inline std::size_t golden_step(int j, std::size_t n) {
        constexpr std::uint32_t STEP = 2654435769u;  // 2^32 over the golden ratio
        const std::uint32_t at = STEP / 2 + static_cast<std::uint32_t>(j) * STEP;
        return static_cast<std::size_t>((static_cast<std::uint64_t>(at) * n) >> 32);
    }

    // At the common budgets use good short-dual rules. Otherwise g+1 is coprime
    // to g^2 and avoids every fixed nonzero dual frequency as g grows.
    inline int rank_stride(int g) {
        switch (g) {
            case 2:
                return 3;
            case 4:
                return 3;
            case 8:
                return 27;
            case 16:
                return 27;
            default:
                return g + 1;
        }
    }

}  // namespace bolt::line_keys
