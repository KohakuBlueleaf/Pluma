#include "fit.hpp"

#include <array>
#include <limits>
#include <new>
#include <vector>

#include "lattice_fit.hpp"

namespace bolt {
    using namespace spatial_detail;

    bool fit_spatial(std::span<FitSample> samples, FitWork& work) {
        if (samples.empty()) {
            return false;
        }
        Grid grid;
        std::vector<Colour> output;
        try {
            if (!grid.prepare(samples, work)) {
                return false;
            }
            output.resize(samples.size());
        } catch (const std::bad_alloc&) {
            return false;
        }
        if (!fit_nodes(grid, samples, work, [](std::size_t, const Triple& offset) { return offset; })) {
            return false;
        }
        for (std::size_t i = 0; i < samples.size(); ++i) {
            Triple value{};
            grid.visit(samples[i].position, work, [&](const Node& node, const Triple& x, Real weight) {
                work.operations += 42;  // As above, plus 12 to limit and blend.
                for (int j = 0; j < 3; ++j) {
                    value[j] += weight * (node.mean[j] + node.limit[j] * node.delta(x, j));
                }
            });
            for (Real v : value) {
                if (!(v >= 0 && v <= std::numeric_limits<Real>::max())) {
                    return false;
                }
            }
            output[i] = {static_cast<Real>(value[0]), static_cast<Real>(value[1]), static_cast<Real>(value[2])};
        }
        for (std::size_t i = 0; i < samples.size(); ++i) {
            samples[i].value = output[i];
        }
        return true;
    }
}  // namespace bolt
