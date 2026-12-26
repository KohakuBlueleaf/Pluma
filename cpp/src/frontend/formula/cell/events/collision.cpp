#include "collision.hpp"

#include <cmath>
#include <cstring>

#include "bolt/core/keyed.hpp"

namespace bolt::detail {

    namespace {

        constexpr Real OCTA_SCALE = 2147483647.0;
        constexpr std::uint64_t OCTA_MASK = 0x7fffffffULL;

        Real sign_of(Real v) {
            return v >= 0.0 ? 1.0 : -1.0;
        }

        Real real_of(std::uint64_t w) {
            Real r = 0.0;
            std::memcpy(&r, &w, sizeof(Real));
            return r;
        }

    }  // namespace

    std::uint64_t bits_of(Real r) {
        std::uint64_t w = 0;
        std::memcpy(&w, &r, sizeof(Real));
        return w;
    }

    Handle collision_handle(Vec3 point, Vec3 along) {
        Handle h;
        h.collision = true;
        const Real l1 = std::abs(along.x) + std::abs(along.y) + std::abs(along.z);
        Real u = along.x / l1, v = along.y / l1;
        if (along.z < 0.0) {
            const Real ou = u;
            u = (1.0 - std::abs(v)) * sign_of(ou);
            v = (1.0 - std::abs(ou)) * sign_of(v);
        }
        const auto q = [](Real c) { return static_cast<std::uint64_t>(std::llround((c * 0.5 + 0.5) * OCTA_SCALE)); };
        h.word[0] = bits_of(point.x);
        h.word[1] = bits_of(point.y);
        h.word[2] = bits_of(point.z);
        h.word[3] = (q(v) << 31) | q(u);
        return h;
    }

    Vec3 collision_point(const Handle& h) {
        return {real_of(h.word[0]), real_of(h.word[1]), real_of(h.word[2])};
    }

    Vec3 collision_along(const Handle& h) {
        const auto d = [](std::uint64_t q) { return (static_cast<Real>(q) / OCTA_SCALE - 0.5) * 2.0; };
        Real u = d(h.word[3] & OCTA_MASK), v = d((h.word[3] >> 31) & OCTA_MASK);
        const Real z = 1.0 - std::abs(u) - std::abs(v);
        if (z < 0.0) {
            const Real ou = u;
            u = (1.0 - std::abs(v)) * sign_of(ou);
            v = (1.0 - std::abs(ou)) * sign_of(v);
        }
        return normalize({u, v, z});
    }

    std::uint64_t flight_key(const Line& line, Vec3 origin, Real unit) {
        std::uint64_t h = mix64(line.key);
        for (const Real r : {origin.x / unit, origin.y / unit, origin.z / unit, line.direction.x, line.direction.y,
                             line.direction.z}) {
            h = mix64(h ^ keyed_word(r));
        }
        return h;
    }

}  // namespace bolt::detail
