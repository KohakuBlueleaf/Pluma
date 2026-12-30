// Passes over the elements of a table, by one thread or by all; what they give does not depend on which.
#pragma once

#include <algorithm>
#include <cstddef>
#include <vector>

#include "../slots.hpp"
#include "bolt/core/for_all.hpp"
#include "bolt/core/real.hpp"

namespace bolt::detail::tables {

    // Calls each(k) for k below `count`; `shared`: by all threads.
    template <class Each> void pass(std::size_t count, bool shared, const Each& each) {
        if (shared) {
            for_all(count, ROWS_TOGETHER, each);
            return;
        }
        for (std::size_t k = 0; k < count; ++k) {
            each(k);
        }
    }

    // of(k) for k below `count` joined block by block, and the blocks in their order, from 0 on.
    template <class Of, class Join> Real joined(std::size_t count, bool shared, const Of& of, const Join& join) {
        const std::size_t blocks = (count + ROWS_TOGETHER - 1) / ROWS_TOGETHER;
        const auto block = [&](std::size_t b) {
            const std::size_t end = std::min(count, (b + 1) * ROWS_TOGETHER);
            Real sum = 0;
            for (std::size_t k = b * ROWS_TOGETHER; k < end; ++k) {
                sum = join(sum, of(k));
            }
            return sum;
        };
        Real all = 0;
        if (shared) {
            std::vector<Real> sums(blocks);
            for_all(blocks, 1, [&](std::size_t b) { sums[b] = block(b); });
            for (const Real v : sums) {
                all = join(all, v);
            }
        } else {
            for (std::size_t b = 0; b < blocks; ++b) {
                all = join(all, block(b));
            }
        }
        return all;
    }

    template <class Of> Real sum_of(std::size_t count, bool shared, const Of& of) {
        return joined(count, shared, of, [](Real a, Real b) { return a + b; });
    }

    // The largest of 0 and of(k).
    template <class Of> Real largest_of(std::size_t count, bool shared, const Of& of) {
        return joined(count, shared, of, [](Real a, Real b) { return std::max(a, b); });
    }

}  // namespace bolt::detail::tables
