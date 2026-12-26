#include "drive_blocks.hpp"

#include "../in_parallel.hpp"
#include "../world/asset/world_rings.hpp"

namespace bolt::gaze {

    std::vector<Standing> standing_of(const std::vector<const Asset*>& assets, const Region& region) {
        std::vector<Standing> cells(assets.size());
        in_parallel(cells.size(), [&](std::size_t k) {
            cells[k] = {assets[k], &levels_of(*assets[k]), region.cuts.at(region.cells[k])};
        });
        return cells;
    }

    void to_blocks(const std::vector<Standing>& cells, std::vector<std::vector<SenderLinks>>* links) {
        in_parallel(links->size(), [&](std::size_t k) {
            const Standing& receiver = cells[k];
            const auto to = [&](int entry) {
                if (receiver.at->by_unknown) {
                    return entry;  // the first of its block: EntryGroups deals it
                }
                Colour share{};
                return receiver.at->in.find(receiver.levels->in, entry, &share);
            };
            for (SenderLinks& from : (*links)[k]) {
                const Standing& sender = cells[static_cast<std::size_t>(from.sender)];
                const bool by_unknown = sender.at->by_unknown;
                Colour share{1, 1, 1};
                for (LookLink& l : from.looks) {
                    l.from = by_unknown ? l.from : sender.at->out.find(sender.levels->out, l.from, &share);
                    l.to = to(l.to);
                    l.weight *= share.x;
                }
                for (std::vector<RowLink>* rows : {&from.rows, &from.laid}) {
                    for (RowLink& l : *rows) {
                        const auto set = static_cast<std::size_t>(l.set);
                        l.from = by_unknown  ? l.from
                                 : l.set < 0 ? sender.at->in.find(sender.levels->in, l.from, &share)
                                             : sender.at->sets[set].find(sender.levels->sets[set], l.from, &share);
                        l.to = to(l.to);
                        l.weight = share * l.weight;
                    }
                }
                gather(&from);
            }
        });
    }

    CellSource to_blocks(const Standing& cell, const CellSource& source) {
        const CellCut& cut = cell.at->cut;
        const OperatorLevels& levels = *cell.levels;
        CellSource out;
        out.in = gathered(levels.in, cut.in, source.in);
        out.onward = gathered(levels.in, cut.in, source.onward);
        out.met = gathered(levels.in, cut.in, source.met);
        out.out = gathered(levels.out, cut.out, source.out);
        std::vector<std::vector<Colour>> sets = source.sets;
        sets.resize(levels.sets.size());
        sum_rings(cell.asset->rings, &sets);
        for (std::size_t s = 0; s < sets.size(); ++s) {
            out.sets.push_back(gathered(levels.sets[s], cut.sets[s], sets[s]));
        }
        for (std::size_t s = 0; s < source.incident.size(); ++s) {
            out.incident.push_back(gathered(levels.sets[s], cut.sets[s], source.incident[s]));
        }
        return out;
    }

    CellLight to_unknowns(const Asset& asset, const AtCut& at, const CellLight& light) {
        const CellCut& cut = at.cut;
        const OperatorLevels& levels = levels_of(asset);
        CellLight out;
        out.in = dealt(levels.in, cut.in, light.in);
        out.out = dealt(levels.out, cut.out, light.out);
        out.through = dealt(levels.out, cut.out, light.through);
        for (std::size_t s = 0; s < light.sets.size(); ++s) {
            out.sets.push_back(dealt(levels.sets[s], cut.sets[s], light.sets[s]));
        }
        for (std::size_t h = 0; h < light.apart.size(); ++h) {
            out.apart[h] = dealt(levels.in, cut.in, light.apart[h]);
        }
        return out;
    }

}  // namespace bolt::gaze
