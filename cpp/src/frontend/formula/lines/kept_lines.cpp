#include "kept_lines.hpp"

#include <algorithm>
#include <utility>

namespace bolt::detail {

    KeptLines::KeptLines() : lines_(std::make_unique<Lines>()) {
    }
    KeptLines::~KeptLines() = default;

    void KeptLines::stand() {
        std::fill(lines_->again.begin(), lines_->again.end(), char(0));
        lines_->again.resize(lines_->places.size(), 0);
    }

    KeptLines::Asked KeptLines::ask(const Tau& tau, Real part, bool places) {
        Lines& k = *lines_;
        const std::size_t entries = tau.in_columns.size(), all = entries + tau.leave_columns.size();
        k.again.assign(all, 0);
        std::vector<std::pair<Real, std::size_t>> losers;  // what an element loses, the most first
        Real lost = 0.0;
        for (std::size_t e = 0; e < all; ++e) {
            const Column& column = e < entries ? tau.in_columns[e] : tau.leave_columns[e - entries];
            if (column.nu > 0 && column.loss > 0) {
                losers.push_back({column.loss * column.nu, e});
                lost += column.loss * column.nu;
            }
        }
        std::sort(losers.begin(), losers.end(), [](const auto& a, const auto& b) {
            return a.first != b.first ? a.first > b.first : a.second < b.second;
        });
        Asked out;
        out.of = static_cast<long>(all);
        Real held = 0.0;
        for (const auto& [loss, e] : losers) {
            if (held >= part * lost) {
                break;
            }
            held += loss;
            k.again[e] = 1;
            (places ? k.places : k.directions)[e] *= 2;
            ++out.elements;
        }
        return out;
    }

}  // namespace bolt::detail
