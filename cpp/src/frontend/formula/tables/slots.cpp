#include "slots.hpp"

#include <algorithm>
#include <numeric>

#include "bolt/core/for_all.hpp"

namespace bolt::detail::tables {

    SlotGraph slot_graph(const Tau& tau, const TabledCell& cell) {
        SlotGraph g;
        const int nodes = cell.elements();
        g.start.assign(static_cast<std::size_t>(nodes) + 1, 0);
        for (int s = 0; s < nodes; ++s) {
            const Column& col = column_of(tau, s);
            g.start[static_cast<std::size_t>(s) + 1] =
                g.start[static_cast<std::size_t>(s)] + static_cast<int>(col.arrive.size() + col.out.size());
        }
        g.to.assign(static_cast<std::size_t>(g.start.back()), 0);
        const auto each_node = [&](const auto& each) {
            for_all(static_cast<std::size_t>(nodes), ROWS_TOGETHER, [&](std::size_t s) { each(static_cast<int>(s)); });
        };
        each_node([&](int s) {
            const Column& col = column_of(tau, s);
            int slot = g.start[static_cast<std::size_t>(s)];
            for (const int d : col.arrive) {
                g.to[static_cast<std::size_t>(slot++)] = cell.node_of(d);
            }
            for (const int o : col.out) {
                g.to[static_cast<std::size_t>(slot++)] = cell.node_of(o + cell.nA);
            }
        });
        std::vector<int> by_to(g.to.size());
        each_node([&](int s) {
            const auto first = by_to.begin() + g.start[static_cast<std::size_t>(s)];
            const auto last = by_to.begin() + g.start[static_cast<std::size_t>(s) + 1];
            std::iota(first, last, g.start[static_cast<std::size_t>(s)]);
            std::sort(first, last, [&](int a, int b) {
                return g.to[static_cast<std::size_t>(a)] < g.to[static_cast<std::size_t>(b)];
            });
        });
        g.rev.assign(g.to.size(), -1);
        each_node([&](int s) {
            for (int slot = g.start[static_cast<std::size_t>(s)]; slot < g.start[static_cast<std::size_t>(s) + 1];
                 ++slot) {
                const int t = g.to[static_cast<std::size_t>(slot)];
                const auto first = by_to.begin() + g.start[static_cast<std::size_t>(t)];
                const auto last = by_to.begin() + g.start[static_cast<std::size_t>(t) + 1];
                const auto at = std::lower_bound(
                    first, last, s, [&](int x, int value) { return g.to[static_cast<std::size_t>(x)] < value; });
                if (at != last && g.to[static_cast<std::size_t>(*at)] == s) {
                    g.rev[static_cast<std::size_t>(slot)] = *at;
                }
            }
        });
        return g;
    }

}  // namespace bolt::detail::tables
