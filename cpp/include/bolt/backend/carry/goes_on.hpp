// The lines of an event that go on (docs/implementation/read.md 7.1, empty_space.md 4): the one rule of every walk and
// read.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "bolt/core/real.hpp"

namespace bolt {

    inline constexpr std::uint64_t BRANCH_DRAW = 0xb407dc984c63fba2ULL;

    // Only a split into multiple non-lattice ray branches grows the sharp
    // tree. Never roulette a lone mirror line or a lobe's quadrature here.
    inline bool sharp_split(int lines, int lattice, int index) {
        const int branches = lines - std::clamp(lattice, 0, lines);
        return branches > 1 && index < branches;
    }

    // Only thin sharp children, after the cell has answered. The absolute
    // weight used by callbacks and by the hard cut stays unchanged. A survivor
    // multiplies the SAMPLE, not the line, by 1/p. Re-use the cumulative gain
    // in subsequent decisions so a long unit-transmission chain is not thinned
    // again. A zero target requests complete enumeration.
    inline Real branch_survival(Real weight, Real gain, Real target, Real cut) {
        if (!(weight > cut && weight * gain < target)) {
            return 1;
        }
        // keyed_uniform is discrete. Compensate with the actual fraction of
        // representable draws below p, including when p is below one bin.
        constexpr int bits = std::numeric_limits<Real>::digits;
        constexpr Real bins = static_cast<Real>(std::uint64_t{1} << bits);
        return std::max<Real>(1, std::ceil((weight * gain / target) * bins)) / bins;
    }

    // A line an event gives that goes on: its index (the cell's `line(handle, i, u)`), the factor its weight
    // is multiplied by, and whether it is a line of a lobe's lattice (Handle::lattice).
    struct GoesOn {
        int index = 0;
        Real factor = 1.0;
        bool of_lattice = false;
    };

    // The lines of an event of `lines` ray lines, `lattice` of them (the last ones) the lines of the lobes'
    // regular lattices, that go on: every branch; the lines of the lattices all of them the first time a chain
    // meets one, and afterwards (or for a walk by lines alone) ONE of them, drawn by the number `u` in [0, 1),
    // with the lattice's count as its factor (the same expectation). The field-law line (index `lines`) is
    // not among them.
    inline std::vector<GoesOn> lines_that_go_on(int lines, int lattice, bool one_of_lattice, Real u) {
        std::vector<GoesOn> out;
        const int in_lattice = std::clamp(lattice, 0, lines);
        const int branches = lines - in_lattice;
        for (int i = 0; i < branches; ++i) {
            out.push_back({i, 1.0, false});
        }
        if (in_lattice == 0) {
            return out;
        }
        if (!one_of_lattice) {
            for (int i = branches; i < lines; ++i) {
                out.push_back({i, 1.0, true});
            }
            return out;
        }
        const int pick = std::min(in_lattice - 1, static_cast<int>(u * static_cast<Real>(in_lattice)));
        out.push_back({branches + pick, static_cast<Real>(in_lattice), true});
        return out;
    }

    // Of the `count` lines from `begin` on `n` picks at even steps along their weights, moved by the number `u`: calls
    // `take` with each line picked, whose factor is what all weigh together over n, times its picks, over its own
    // weight. None where none weighs anything.
    template <class Weight, class Take>
    void by_weight(int begin, int count, int n, Real u, const Weight& weight_of, const Take& take) {
        thread_local std::vector<Real> up_to;
        up_to.clear();
        Real all = 0;
        for (int j = 0; j < count; ++j) {
            all += weight_of(begin + j);
            up_to.push_back(all);
        }
        if (!(all > 0)) {
            return;
        }
        const std::vector<Real> bounds = up_to;  // (`take` may come here again)
        std::size_t last = bounds.size();
        int times = 0;
        const auto send = [&] {
            const Real own = bounds[last] - (last > 0 ? bounds[last - 1] : Real(0));
            take(GoesOn{begin + static_cast<int>(last), static_cast<Real>(times) * all / (static_cast<Real>(n) * own),
                        true});
        };
        for (int k = 0; k < n; ++k) {
            const Real at = (static_cast<Real>(k) + u) / static_cast<Real>(n) * all;
            const auto first = std::upper_bound(bounds.begin(), bounds.end(), at);
            // (Where rounding runs past the end, the last that weighs anything.)
            const auto found = first != bounds.end() ? first : std::lower_bound(bounds.begin(), bounds.end(), all);
            const auto j = static_cast<std::size_t>(found - bounds.begin());
            if (j != last && times > 0) {
                send();
                times = 0;
            }
            last = j;
            ++times;
        }
        send();
    }

    // One of them: times its factor it weighs what they do together. Factor 0: none weighs anything.
    template <class Weight> GoesOn one_by_weight(int begin, int count, Real u, const Weight& weight_of) {
        GoesOn one{begin, 0.0, true};
        by_weight(begin, count, 1, u, weight_of, [&](const GoesOn& g) { one = g; });
        return one;
    }

}  // namespace bolt
