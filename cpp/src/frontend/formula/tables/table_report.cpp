#include "table_report.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

#include "bolt/frontend/formula/formula_constants.hpp"

namespace bolt::detail::tables {

    using formula_constants::ZERO_FURNACE;

    namespace {

        // The percentile of a sample (the sample is sorted by the call).
        Real percentile(std::vector<Real>* v, Real p) {
            if (v->empty()) {
                return 0.0;
            }
            std::sort(v->begin(), v->end());
            return (*v)[std::min(v->size() - 1, static_cast<std::size_t>(p * static_cast<Real>(v->size())))];
        }

    }  // namespace

    std::string table_report(const SlotGraph& g, const std::vector<Real>& exact, const std::vector<Real>& ratio,
                             const std::vector<long>& segments, const std::vector<Real>& largest,
                             const std::vector<char>& klass, const std::vector<Real>& transfer,
                             const std::vector<Real>& lost, const std::vector<Real>& sink_share, long unmatched) {
        const int nodes = static_cast<int>(exact.size());
        std::vector<Real> furnace(static_cast<std::size_t>(nodes), 0.0);
        for (int a = 0; a < nodes; ++a) {
            for (int slot = g.start[static_cast<std::size_t>(a)]; slot < g.start[static_cast<std::size_t>(a) + 1];
                 ++slot) {
                furnace[static_cast<std::size_t>(g.to[static_cast<std::size_t>(slot)])] +=
                    exact[static_cast<std::size_t>(a)] * transfer[static_cast<std::size_t>(slot)];
            }
        }
        std::ostringstream out;
        out << std::scientific << std::setprecision(3);
        static const char* const names[3] = {"in-entries", "surface states", "boxes"};
        for (int c = 0; c < 3; ++c) {
            std::vector<Real> r, f, gaps;
            // The elements that receive nothing (furnace 0): why (all their lines end in the
            // geometric sink, all their measure is loss, no line at all, else).
            long zero = 0, zero_sink = 0, zero_loss = 0, zero_empty = 0;
            int worst = -1, worst_f = -1, best_f = -1;
            Real total = 0.0, refused = 0.0, own_loss = 0.0;
            long count = 0;
            for (int a = 0; a < nodes; ++a) {
                if (klass[static_cast<std::size_t>(a)] != c || !(exact[static_cast<std::size_t>(a)] > 0.0)) {
                    continue;
                }
                ++count;
                total += exact[static_cast<std::size_t>(a)];
                own_loss += lost[static_cast<std::size_t>(a)];
                const Real ra = ratio[static_cast<std::size_t>(a)];
                r.push_back(ra);
                if (worst < 0 || ra > ratio[static_cast<std::size_t>(worst)]) {
                    worst = a;
                }
                const Real fa = furnace[static_cast<std::size_t>(a)] / exact[static_cast<std::size_t>(a)];
                f.push_back(fa);
                if (fa <= ZERO_FURNACE) {
                    ++zero;
                    const bool empty = g.start[static_cast<std::size_t>(a)] == g.start[static_cast<std::size_t>(a) + 1];
                    zero_empty += empty ? 1 : 0;
                    zero_sink += sink_share[static_cast<std::size_t>(a)] >= 1.0 - ZERO_FURNACE ? 1 : 0;
                    zero_loss +=
                        lost[static_cast<std::size_t>(a)] >= (1.0 - ZERO_FURNACE) * exact[static_cast<std::size_t>(a)]
                            ? 1
                            : 0;
                }
                if (worst_f < 0 ||
                    fa > furnace[static_cast<std::size_t>(worst_f)] / exact[static_cast<std::size_t>(worst_f)]) {
                    worst_f = a;
                }
                if (best_f < 0 ||
                    fa < furnace[static_cast<std::size_t>(best_f)] / exact[static_cast<std::size_t>(best_f)]) {
                    best_f = a;
                }
                for (int slot = g.start[static_cast<std::size_t>(a)]; slot < g.start[static_cast<std::size_t>(a) + 1];
                     ++slot) {
                    const int b = g.to[static_cast<std::size_t>(slot)];
                    const int back = g.rev[static_cast<std::size_t>(slot)];
                    if (b <= a) {
                        continue;  // each pair once
                    }
                    const Real dab = exact[static_cast<std::size_t>(a)] * transfer[static_cast<std::size_t>(slot)];
                    const Real dba = back >= 0
                                         ? exact[static_cast<std::size_t>(b)] * transfer[static_cast<std::size_t>(back)]
                                         : Real(0.0);
                    if (dab + dba > 0.0) {
                        gaps.push_back(std::abs(dab - dba) / (dab + dba));
                        refused += std::abs(dab - dba);
                    }
                }
            }
            if (count == 0) {
                continue;
            }
            out << "  " << names[c] << " (" << count << ") furnace 0: " << zero << " (all lines to the sink "
                << zero_sink << ", all loss " << zero_loss << ", no line " << zero_empty << "): r/e min "
                << percentile(&r, 0.0) << " p50 " << percentile(&r, 0.5) << " p95 " << percentile(&r, 0.95) << " p99 "
                << percentile(&r, 0.99) << " max " << percentile(&r, 1.0);
            if (worst >= 0) {
                out << " [element " << worst << " measure " << exact[static_cast<std::size_t>(worst)] << " segments "
                    << segments[static_cast<std::size_t>(worst)] << " largest line / e "
                    << largest[static_cast<std::size_t>(worst)] / exact[static_cast<std::size_t>(worst)] << "]";
            }
            out << "; furnace F min " << percentile(&f, 0.0) << " p50 " << percentile(&f, 0.5) << " p95 "
                << percentile(&f, 0.95) << " p99 " << percentile(&f, 0.99) << " max " << percentile(&f, 1.0);
            if (worst_f >= 0) {
                out << " [max at element " << worst_f << " measure " << exact[static_cast<std::size_t>(worst_f)] << "]";
            }
            out << "; pair gap max " << percentile(&gaps, 1.0) << " p50 " << percentile(&gaps, 0.5) << " p95 "
                << percentile(&gaps, 0.95) << " (" << gaps.size() << " pairs); refused / sum e "
                << (total > 0.0 ? refused / total : Real(0.0)) << "; loss / sum e "
                << (total > 0.0 ? own_loss / total : Real(0.0)) << "\n";
        }
        out << "  pairs with no reverse slot: " << unmatched << "\n";
        return out.str();
    }

}  // namespace bolt::detail::tables
