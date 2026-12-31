// The light that arrives at the surfaces of the cells, joined across their patches: by cell the charts of its surface
// quadrature, each with the fit of S over its nodes. A cell's are made when they are first asked for.
#pragma once

#include <memory>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/front/scattered.hpp"
#include "bolt/backend/read/stats.hpp"

namespace bolt {

    class SurfaceCharts {
    public:
        // The light of a cell that its charts are fitted to, by arriving state; it must outlive them. Null `arriving`:
        // the cell has none, and nothing is answered there.
        struct OfCell {
            const std::vector<Colour>* arriving = nullptr;
            const std::vector<Colour>* slopes = nullptr;
            // The mean that leaves by the diffuse part, or null.
            const std::vector<Colour>* mean = nullptr;
            // 1 where the light is not known, or null: it all is.
            const std::vector<char>* open = nullptr;
        };

        // `cells` must outlive it; `light` is by cell.
        SurfaceCharts(const Carrier& cells, const std::vector<OfCell>& light);
        ~SurfaceCharts();

        // The irradiance at x (the cell's frame) on the surface of the arriving state. NO_CHART: none holds the state;
        // NO_NODE: its chart has no light about the point. The operations of the fit and of the question are counted,
        // not the question itself.
        enum class Answer { NO_CHART, NO_NODE, GIVEN };
        Answer value(int cell, int arriving, Vec3 x, Colour* irradiance, ReadStats& stats) const;
        // The spacing of a chart's nodes; 0: there is no such chart.
        Real pitch(int cell, int chart, ReadStats& stats) const;

        // The charts of the cells that were asked, fitted, for whoever holds another realisation against them.
        std::vector<KeptChart> kept() const;

    private:
        struct Made;
        // The charts of the cell, fitted; null: it has none.
        const Made* fitted(int cell, ReadStats& stats) const;

        const Carrier& cells_;
        std::vector<std::unique_ptr<Made>> made_;
    };

}  // namespace bolt
