// The mean and the standard error of a picture whose repetitions are finished one after the other, each over all its
// lines.
#pragma once

#include <algorithm>
#include <cmath>

#include "bolt/backend/read/camera/camera_read.hpp"

namespace bolt {

    // Adds repetition `rep`; `line(q)` gives the value and the tally of line q of the fine lattice, as `.value` and
    // `.tally`. The last one turns the sums of squares into the error.
    template <class OfLine> void add_repetition(LookupPicture& out, int rep, const OfLine& line) {
        const int n = out.width * out.height, lat = out.lattice;
        const Real inv = Real(1) / (lat * lat), weight = inv / out.reps;
#pragma omp parallel for schedule(static)
        for (int p = 0; p < n; ++p) {
            Colour sum{};
            for (int v = 0; v < lat; ++v) {
                for (int u = 0; u < lat; ++u) {
                    const auto s = line(((p / out.width) * lat + v) * out.width * lat + (p % out.width) * lat + u);
                    const LookupTally& t = s.tally;
                    sum = sum + s.value;
                    if (t.random) {
                        out.path[static_cast<std::size_t>(p)] |= LookupPicture::RANDOM;
                    }
                    for (int c = 0; c < 3; ++c) {
                        const auto k = static_cast<std::size_t>(3 * p + c);
                        out.delta[k] += weight * t.delta[c];
                        out.span[k] += weight * t.span[c];
                        out.value[k] += weight * t.value[c];
                        out.carried[k] += weight * t.carried[c];
                        out.row_sum[k] += weight * t.row_sum[c];
                        out.unknown[k] += weight * t.unknown[c];
                    }
                }
            }
            for (int c = 0; c < 3; ++c) {
                const auto k = static_cast<std::size_t>(3 * p + c);
                const Real x = inv * sum[c], delta = x - out.mean[k];
                out.mean[k] += delta / (rep + 1);
                out.error[k] += delta * (x - out.mean[k]);
                if (rep > 0 && rep + 1 == out.reps) {
                    out.error[k] = std::sqrt(std::max(Real(0), out.error[k]) / rep / out.reps);
                }
            }
        }
    }

}  // namespace bolt
