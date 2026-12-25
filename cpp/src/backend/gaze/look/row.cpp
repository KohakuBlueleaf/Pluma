#include "bolt/backend/gaze/row.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <tuple>

namespace bolt::gaze {

    namespace {

        auto place(const Unknown& u) {
            return std::tuple(static_cast<int>(u.set.kind), u.set.index, u.index);
        }

        bool is_weight(Real w) {
            return w >= 0 && std::isfinite(w);
        }

        // One item an unknown, in order.
        RowItems gathered(RowItems items) {
            for (const auto& [unknown, weight] : items) {
                if (!is_weight(weight.x) || !is_weight(weight.y) || !is_weight(weight.z)) {
                    throw std::runtime_error("gaze: a row holds a weight that is negative or not finite");
                }
                if (unknown.set.kind != SetKind::IN && unknown.set.kind != SetKind::PRIVATE) {
                    throw std::runtime_error("gaze: a row of a line that carries RADIANCE is on in-entries and private "
                                             "unknowns");
                }
            }
            std::stable_sort(items.begin(), items.end(),
                             [](const auto& a, const auto& b) { return place(a.first) < place(b.first); });
            RowItems row;
            for (const auto& [unknown, weight] : items) {
                if (!row.empty() && place(row.back().first) == place(unknown)) {
                    row.back().second = row.back().second + weight;
                } else {
                    row.push_back({unknown, weight});
                }
            }
            return row;
        }

        // Adds `weight` times the element of the product `unknown` names.
        void say(const Callbacks& callbacks, const Unknown& unknown, Colour weight, RowReceiver* to) {
            int before = 0;
            for (const auto& [name, item] : callbacks.items) {
                const int at = unknown.set.index - before;
                if (at >= 0 && at < static_cast<int>(item.products.size())) {
                    if (item.row && item.row(at, unknown.index, weight, *to)) {
                        return;
                    }
                    throw std::runtime_error("gaze: a row reads the product '" +
                                             item.products[static_cast<std::size_t>(at)] +
                                             "', which the cell does not say on its unknowns");
                }
                before += static_cast<int>(item.products.size());
            }
            throw std::runtime_error("gaze: a row reads a product the cell does not have");
        }

    }  // namespace

    EventRow row_on_unknowns(const UnifiedCell& cell, const Asset& asset, const RowItems& items) {
        RowReceiver said;
        for (const auto& [unknown, weight] : items) {
            if (unknown.set.kind == SetKind::PRODUCT) {
                say(cell.callbacks, unknown, weight, &said);
            } else {
                said.add(unknown, weight);
            }
        }
        for (const auto& [unknown, weight] : said.laid) {
            const auto set = static_cast<std::size_t>(unknown.set.index);
            if (set >= asset.turned_incident.size() || asset.turned_incident[set].start.empty()) {
                continue;
            }
            const RowTable& turned = asset.turned_incident[set];
            const auto k = static_cast<std::size_t>(unknown.index);
            for (auto at = static_cast<std::size_t>(turned.start.at(k));
                 at < static_cast<std::size_t>(turned.start.at(k + 1)); ++at) {
                said.items.push_back({{{SetKind::IN, 0}, turned.cols[at]}, weight * turned.vals[at]});
            }
        }
        return {gathered(std::move(said.items)), gathered(std::move(said.laid))};
    }

}  // namespace bolt::gaze
