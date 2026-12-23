#include "bolt/backend/read/front/control.hpp"

#include <algorithm>

#include "../line_keys.hpp"

namespace bolt::front {

    Control::Verdict Control::at(const Crossing& x, ReadStats& stats) const {
        using line_keys::largest;
        Verdict v;
        if (solution_.d_pos.empty() || solution_.d_dir.empty()) {
            return v;
        }
        ReadStats::ShellWork& count = x.incoming ? stats.shell_in : stats.shell_out;
        ++count.locate;
        const auto c = static_cast<std::size_t>(x.cell), e = static_cast<std::size_t>(x.entry);
        const std::vector<int>& entries = x.incoming ? scene_.numbering.in_global[c] : scene_.numbering.out_global[c];
        if (x.entry < 0 || e >= entries.size()) {
            return v;
        }
        const auto global = static_cast<std::size_t>(entries[e]);
        if (global >= solution_.d_dir.size() || global >= solution_.d_pos.size()) {
            return v;
        }
        ++count.valid;
        const CellEntries& cell = scene_.cell_entries[c];
        const Real measure = x.incoming ? cell.in_measure[e] : cell.out_measure[e];
        v.stands_for = x.weight * ((1.0 / measure) * (x.incoming ? solution_.xu : solution_.u)[global]);
        const Real light = largest(v.stands_for);
        const Real variation = largest(x.weight * (solution_.d_pos[global] + solution_.d_dir[global]));
        if (!(light > 0 && variation >= 0 && 2 * variation < light)) {
            return v;
        }
        v.probability = std::max(Real(1) / gain_, 2 * variation / light);
        v.tested = true;
        v.goes_on = !(x.draw >= v.probability);
        ++count.trials;
        count.skipped += v.goes_on ? 0 : 1;
        return v;
    }

}  // namespace bolt::front
