#include "place_sums.hpp"
#include <algorithm>
#include "bolt/core/by_width.hpp"

namespace bolt::front {

    namespace {

        BOLT_BY_WIDTH void add(const Real* __restrict from, Real weight, Real* __restrict to, int n) {
#pragma omp simd
            for (int k = 0; k < n; ++k) {
                to[k] += weight * from[k];
            }
        }

        BOLT_BY_WIDTH void sums(const Real* __restrict part, const Colour* __restrict values, const Real* __restrict r,
                                const Real* __restrict g, const Real* __restrict b, int n, ResponseSums* out) {
            Real lr = 0, lg = 0, lb = 0, sr = 0, sg = 0, sb = 0;
#pragma omp simd reduction(+ : lr, lg, lb, sr, sg, sb)
            for (int k = 0; k < n; ++k) {
                const Real x = part[k] * values[k].x, y = part[k] * values[k].y, z = part[k] * values[k].z;
                lr += x * r[k];
                lg += y * g[k];
                lb += z * b[k];
                sr += x;
                sg += y;
                sb += z;
            }
            *out = {{lr, lg, lb}, {sr, sg, sb}};
        }

    }  // namespace

    void LightArrays::clear() {
        std::fill(r.begin(), r.end(), Real(0));
        std::fill(g.begin(), g.end(), Real(0));
        std::fill(b.begin(), b.end(), Real(0));
    }

    void add_weighted(const LightArrays& from, Real weight, std::size_t begin, LightArrays* to) {
        const int n = static_cast<int>(from.size());
        add(from.r.data(), weight, to->r.data() + begin, n);
        add(from.g.data(), weight, to->g.data() + begin, n);
        add(from.b.data(), weight, to->b.data() + begin, n);
    }

    ResponseSums response_sums(const std::vector<Real>& part, const std::vector<Colour>& values,
                               const LightArrays& light) {
        ResponseSums out;
        sums(part.data(), values.data(), light.r.data(), light.g.data(), light.b.data(), static_cast<int>(part.size()),
             &out);
        return out;
    }

}  // namespace bolt::front
