#include "bolt/backend/fused/lamp_maps.hpp"

#include <utility>

#include "bolt/backend/lamp/emitter_points.hpp"

namespace bolt::fused {

    LampMaps::LampMaps(const std::vector<gaze::OwnLamp>& lamps, Real lines, const PieceScale& pieces,
                       const MapCounts& counts, std::vector<const UnifiedCell*>* cells)
        : pieces_(pieces), counts_(counts) {
        if (counts.side < 1) {
            return;
        }
        for (const gaze::OwnLamp& lamp : lamps) {
            std::vector<UnifiedCell> one{*(*cells)[static_cast<std::size_t>(lamp.cell)]};
            EmitterPointCounts points;
            points.points =
                map_side(one.front(), pieces, counts.side, static_cast<Real>(lamp.events) * lines, counts.price);
            sides_[points.points] += 1;
            if (points.points > 0) {
                refine_emitter_points(one, points);
                cells_.push_back(lamp.cell);
                lamps_.push_back(std::move(one.front()));
            }
        }
        for (std::size_t k = 0; k < lamps_.size(); ++k) {
            (*cells)[static_cast<std::size_t>(cells_[k])] = &lamps_[k];
        }
    }

    void LampMaps::make(const Carrier& carrier) {
        if (cells_.empty()) {
            return;
        }
        std::vector<SourceCarrier> of(static_cast<std::size_t>(carrier.count()), SourceCarrier::NONE);
        for (const int lamp : cells_) {
            of[static_cast<std::size_t>(lamp)] = SourceCarrier::FIELD;
        }
        LampCounts counts;
        counts.stream = counts_.stream;
        maps_ = read_light_maps(carrier, pieces_, counts, of, {}, &made_);
    }

    std::vector<ReadLightMap> LampMaps::given() const {
        std::vector<ReadLightMap> out;
        for (const LampSide::LightMap& l : maps_) {
            out.push_back({l.cell, &l.map});
        }
        return out;
    }

    std::string LampMaps::report(std::size_t taken) const {
        std::string text = "lamps' maps: " + std::to_string(maps_.size()) + " for " + std::to_string(cells_.size()) +
                           " of the " + std::to_string(taken) + " lamps the solve took, " +
                           std::to_string(made_.lattice_points) + " lattice points; lamps taken each for itself:";
        for (const auto& [side, count] : sides_) {
            text += " " + std::to_string(count) +
                    (side > 0 ? " with " + std::to_string(side) + " a side" : std::string(" without"));
        }
        return text + "\n";
    }

}  // namespace bolt::fused
