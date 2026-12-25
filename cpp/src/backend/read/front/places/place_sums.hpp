// The two sums over directions with which an event reads its places, on arrays.
#pragma once

#include <cstddef>
#include <vector>
#include "bolt/core/colour.hpp"

namespace bolt::front {

    // A colour a direction, by channel.
    struct LightArrays {
        std::vector<Real> r, g, b;
        explicit LightArrays(std::size_t n = 0) : r(n), g(n), b(n) {}
        std::size_t size() const { return r.size(); }
        void clear();
        void set(std::size_t k, Colour c) {
            r[k] = c.x;
            g[k] = c.y;
            b[k] = c.z;
        }
    };

    // to[begin + k] += weight * from[k] for all of `from`.
    void add_weighted(const LightArrays& from, Real weight, std::size_t begin, LightArrays* to);

    // sum_k part_k values_k light_k, and sum_k part_k values_k.
    struct ResponseSums {
        Colour light{}, response{};
    };
    ResponseSums response_sums(const std::vector<Real>& part, const std::vector<Colour>& values,
                               const LightArrays& light);

}  // namespace bolt::front
