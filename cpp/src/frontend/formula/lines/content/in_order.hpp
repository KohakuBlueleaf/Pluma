// The lines of many elements, followed by many threads and added up in the elements' order.
#pragma once

#include <algorithm>
#include <functional>
#include <omp.h>
#include <vector>

#include "bolt/core/for_all.hpp"
#include "../collector.hpp"

namespace bolt::detail::tables {

    // Where what each element found stays (null: nowhere); with `densities` it is there already, and only what
    // `again` names is found anew, the rest weighed by the densities as they are now.
    struct Standing {
        std::vector<Collector>* found = nullptr;
        const std::vector<Real>* densities = nullptr;
        std::function<bool(long)> again;
    };

    // The elements whose lines one thread follows at a time.
    constexpr std::size_t ELEMENTS_TOGETHER = 8;

    // Runs `find(k, collector)` for k below n on all threads and adds up what each found in the order of k.
    // What does not stay is found and added up so many at a time that little stands in memory.
    template <class Find> void in_order(long n, Collector* total, const Standing& kept, const Find& find) {
        const long together = kept.found != nullptr ? std::max(n, 1L) : 32L * omp_get_max_threads();
        for (long begin = 0; begin < n; begin += together) {
            const long end = std::min(n, begin + together);
            std::vector<Collector> found(kept.found != nullptr ? 0 : static_cast<std::size_t>(end - begin));
            const auto of = [&](long k) -> Collector& {
                return kept.found != nullptr ? (*kept.found)[static_cast<std::size_t>(k)]
                                             : found[static_cast<std::size_t>(k - begin)];
            };
            for_all(static_cast<std::size_t>(end - begin), ELEMENTS_TOGETHER, [&](std::size_t number) {
                const long k = begin + static_cast<long>(number);
                if (kept.densities != nullptr && !kept.again(k)) {
                    of(k).weigh_by(*kept.densities);
                    return;
                }
                of(k) = Collector{};
                find(k, of(k));
            });
            if (kept.found != nullptr) {
                total->take(*kept.found, 0, static_cast<std::size_t>(n));
            } else {
                total->take(found, 0, found.size());
            }
        }
    }

}  // namespace bolt::detail::tables
