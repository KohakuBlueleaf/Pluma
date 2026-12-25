#include "demand_links.hpp"

namespace bolt::gaze {

    namespace {

        // Calls each(part, to, demand) for all that is passed on; part(d) gives the unknowns it goes to.
        template <class Each> void over(const DemandLinks& links, const std::vector<Colour>& from, Each&& each) {
            const auto demand = [&](int k) { return from[static_cast<std::size_t>(k)]; };
            const auto out = [](auto& d) -> auto& { return d.out; };
            const auto through = [](auto& d) -> auto& { return d.through; };
            const auto in = [](auto& d) -> auto& { return d.in; };
            for (const DemandLinks::Seen& l : links.seen) {
                each(out, l.to, l.weight * demand(l.from));
            }
            for (const DemandLinks::Seen& l : links.field) {
                const Colour w = l.weight * demand(l.from);
                each(out, l.to, w);
                each(through, l.to, w);
            }
            for (const DemandLinks::Read& l : links.read) {
                const Colour w = l.weight * demand(l.from);
                if (l.set < 0) {
                    each(in, l.to, w);
                } else {
                    each([&l](auto& d) -> auto& { return d.sets[static_cast<std::size_t>(l.set)]; }, l.to, w);
                }
            }
        }

    }  // namespace

    void DemandLinks::pass(const std::vector<Colour>& from, CellDemand* to) const {
        over(*this, from, [&](auto&& part, int k, Colour w) {
            Colour& sum = part(*to)[static_cast<std::size_t>(k)];
            sum = sum + w;
        });
    }

    Colour DemandLinks::pass(const std::vector<Colour>& from, const CellDemand& measure, CellDemand* to) const {
        Colour brought{};
        over(*this, from, [&](auto&& part, int k, Colour w) {
            Colour& sum = part(*to)[static_cast<std::size_t>(k)];
            sum = sum + w;
            brought = brought + part(measure)[static_cast<std::size_t>(k)] * w;
        });
        return brought;
    }

}  // namespace bolt::gaze
