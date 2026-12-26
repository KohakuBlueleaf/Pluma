#include "wave_links.hpp"

#include <algorithm>
#include <map>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include "../../in_parallel.hpp"

namespace bolt::gaze {

    namespace {

        // The places of the cells in Region::cells; -1 for a cell that is not in the solve.
        class Places {
        public:
            explicit Places(const std::vector<int>& cells) {
                for (std::size_t k = 0; k < cells.size(); ++k) {
                    place_[cells[k]] = static_cast<int>(k);
                }
            }
            int operator()(int cell) const {
                const auto found = place_.find(cell);
                return found == place_.end() ? -1 : found->second;
            }

        private:
            std::unordered_map<int, int> place_;
        };

        // The rows in the order of the unknowns read, one link for the many lines of an entry that read
        // the same unknown.
        void gather(std::vector<RowLink>* rows) {
            const auto place = [](const RowLink& r) { return std::tuple(r.set, r.from, r.to, r.met); };
            std::stable_sort(rows->begin(), rows->end(),
                             [&](const RowLink& a, const RowLink& b) { return place(a) < place(b); });
            std::size_t kept = 0;
            for (std::size_t k = 0; k < rows->size(); ++k) {
                if (kept > 0 && place((*rows)[kept - 1]) == place((*rows)[k])) {
                    (*rows)[kept - 1].weight = (*rows)[kept - 1].weight + (*rows)[k].weight;
                } else {
                    (*rows)[kept++] = (*rows)[k];
                }
            }
            rows->resize(kept);
            rows->shrink_to_fit();
        }

        // The links of the entries of one receiving cell, by sender.
        class Gathered {
        public:
            Gathered(const std::vector<const Asset*>& assets, const Places& places)
                : assets_(assets), places_(places) {}

            void add(const Relation& relation) {
                const bool through = relation.by == Through::FIELD;
                for (const Seen& seen : relation.seen) {
                    const int sender = places_(seen.out.cell);
                    if (sender >= 0 && seen.measure > 0) {
                        const Real nu = assets_[static_cast<std::size_t>(sender)]
                                            ->entries.out_measure[static_cast<std::size_t>(seen.out.entry)];
                        SenderLinks& links = from(sender);
                        links.looks.push_back({seen.out.entry, relation.in.entry, seen.measure / nu, through});
                        links.passes = links.passes || through;
                    }
                }
                for (const LineEnd& end : relation.ends) {
                    const int sender = places_(end.cell);
                    if (sender < 0) {
                        continue;
                    }
                    SenderLinks& links = from(sender);
                    for (const auto& [unknown, weight] : end.row) {
                        if (unknown.set.kind != SetKind::IN && unknown.set.kind != SetKind::PRIVATE) {
                            throw std::logic_error(
                                "gaze: the row of a line's end reads an in-entry or a private unknown");
                        }
                        const int set = unknown.set.kind == SetKind::IN ? -1 : unknown.set.index;
                        links.rows.push_back(
                            {set, unknown.index, relation.in.entry, weight, set < 0 && end.laid.empty()});
                    }
                    for (const auto& [unknown, weight] : end.laid) {
                        if (unknown.set.kind != SetKind::PRIVATE) {
                            throw std::logic_error("gaze: what sources laid is read by private unknown");
                        }
                        links.laid.push_back({unknown.set.index, unknown.index, relation.in.entry, weight, false});
                    }
                }
            }

            std::vector<SenderLinks> take() {
                std::vector<SenderLinks> out;
                for (auto& [sender, links] : by_sender_) {
                    std::stable_sort(links.looks.begin(), links.looks.end(),
                                     [](const LookLink& a, const LookLink& b) { return a.from < b.from; });
                    gather(&links.rows);
                    gather(&links.laid);
                    out.push_back(std::move(links));
                }
                return out;
            }

        private:
            SenderLinks& from(int sender) {
                SenderLinks& links = by_sender_[sender];
                links.sender = sender;
                return links;
            }

            const std::vector<const Asset*>& assets_;
            const Places& places_;
            std::map<int, SenderLinks> by_sender_;
        };

    }  // namespace

    std::vector<std::vector<SenderLinks>> links_of(const std::vector<const Asset*>& assets, const Region& region) {
        const Places places(region.cells);
        // The relations of a cell lie together in the map.
        std::vector<std::vector<const Relation*>> of(region.cells.size());
        for (const auto& [in, relation] : region.relations) {
            const int receiver = places(in.cell);
            if (receiver < 0) {
                throw std::logic_error("gaze: an asked entry of a cell that is not in the solve");
            }
            of[static_cast<std::size_t>(receiver)].push_back(&relation);
        }
        std::vector<std::vector<SenderLinks>> links(region.cells.size());
        in_parallel(links.size(), [&](std::size_t k) {
            Gathered receiver(assets, places);
            for (const Relation* relation : of[k]) {
                receiver.add(*relation);
            }
            links[k] = receiver.take();
        });
        return links;
    }

    void gather(SenderLinks* links) {
        const auto place = [](const LookLink& l) { return std::tuple(l.from, l.to, l.through); };
        std::vector<LookLink>& looks = links->looks;
        std::sort(looks.begin(), looks.end(),
                  [&](const LookLink& a, const LookLink& b) { return place(a) < place(b); });
        std::size_t kept = 0;
        for (std::size_t k = 0; k < looks.size(); ++k) {
            if (kept > 0 && place(looks[kept - 1]) == place(looks[k])) {
                looks[kept - 1].weight += looks[k].weight;
            } else {
                looks[kept++] = looks[k];
            }
        }
        looks.resize(kept);
        gather(&links->rows);
        gather(&links->laid);
    }

}  // namespace bolt::gaze
