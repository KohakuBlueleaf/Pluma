// How far the logarithms of a table's elements lie from 0, by many threads.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "bolt/core/for_all.hpp"
#include "bolt/core/real.hpp"

namespace bolt::detail::tables {

    // How far a logarithm of the nodes lies from 0: the least and the greatest of `of(node)` and 0, not a
    // number where one is not finite. (The nodes' rows are independent.)
    struct Span {
        Real least = 0.0, greatest = 0.0;
        // The largest |e^x - 1| in it: at one of its ends, for e^x only rises.
        Real factor() const { return std::max(std::abs(std::expm1(least)), std::abs(std::expm1(greatest))); }
    };

    template <class Of> Span span_of_nodes(int nodes, std::size_t together_least, const Of& of) {
        const std::size_t together = std::max(together_least, static_cast<std::size_t>(nodes) / 16);
        std::vector<Span> spans((static_cast<std::size_t>(nodes) + together - 1) / together);
        std::vector<char> faulty(spans.size(), 0);
        for_all(spans.size(), 1, [&](std::size_t block) {
            const std::size_t begin = block * together;
            const std::size_t end = std::min(static_cast<std::size_t>(nodes), begin + together);
            Span span;
            bool finite = true;
            for (std::size_t s = begin; s < end; ++s) {
                const Real x = of(s);
                finite = finite && std::isfinite(x);
                span.least = std::min(span.least, x);
                span.greatest = std::max(span.greatest, x);
            }
            spans[block] = span;
            faulty[block] = finite ? 0 : 1;
        });
        Span all;
        for (std::size_t block = 0; block < spans.size(); ++block) {
            if (faulty[block]) {
                const Real none = std::numeric_limits<Real>::quiet_NaN();
                return Span{none, none};
            }
            all.least = std::min(all.least, spans[block].least);
            all.greatest = std::max(all.greatest, spans[block].greatest);
        }
        return all;
    }

}  // namespace bolt::detail::tables
