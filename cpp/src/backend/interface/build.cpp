#include "bolt/backend/interface/interface.hpp"

#include <stdexcept>

#include "build_stages.hpp"

namespace bolt {

    Interface build_interface(const std::vector<AssemblyCell>& cells, int cut_side) {
        if (cut_side < 1) {
            throw std::invalid_argument("assembly: the raster of the cuts has 1 square a side or more");
        }
        Interface itf;
        interface_build::place_cells(itf, cells);
        interface_build::grids(itf, cells);
        interface_build::shared_parts(itf, cells);
        interface_build::exposed_parts(itf, cells);
        interface_build::open_supports(itf, cells, cut_side);
        std::vector<std::vector<FaceCut>> cuts = interface_build::cut_lines(itf);
        interface_build::pieces(itf, cuts);
        interface_build::twins(itf);
        for (const auto& c : cuts) {
            itf.counts.cut_lines += static_cast<long>(c.size());
        }
        for (const Part& p : itf.parts) {
            itf.counts.shared += p.shared ? 1 : 0;
        }
        itf.face_cuts = std::move(cuts);
        itf.number_entries();
        return itf;
    }

}  // namespace bolt
