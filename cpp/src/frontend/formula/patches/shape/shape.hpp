// The geometry of a formula cell's patches (PatchShape), made from its pieces and entries.
#pragma once

#include <memory>
#include <vector>

#include "../../formula_patches.hpp"

namespace bolt::detail {

    // From the pieces and entries alone; `with_boxes`: with the medium's boxes. Adds to `probes` what the boxes asked
    // of the solids.
    std::shared_ptr<const PatchShape> build_shape(const Scene& scene, const std::vector<Piece>& pieces,
                                                  const CellGeometry& geometry, const CellEntries& entries,
                                                  bool with_boxes, long& probes);

    // The meshes that are opaque matter (no light inside): every mesh but one with a
    // transmitting piece.
    std::map<int, char> opaque_meshes(const Scene& scene, const std::vector<Piece>& pieces);

}  // namespace bolt::detail
