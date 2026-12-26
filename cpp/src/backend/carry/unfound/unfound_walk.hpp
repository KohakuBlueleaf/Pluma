// What the lines of the sources without extent lay of the light no line of a read finds, in their order. Not a header
// of the module's interface.
#pragma once

#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/unfound/unfound_beam.hpp"
#include "bolt/backend/carry/unfound/unfound_light.hpp"

namespace bolt::carry_detail {

    // Each cell of a sheet has a line of its own, drawn in it, which is followed through every branch and carries all
    // the cell's light; where the four lines of the cell's corners go the same way, that light is laid between them.
    UnfoundDeposits follow_unfound(const Carrier& carrier, const AssembledScene& scene,
                                   const std::vector<UnfoundSheet>& sheets, const UnfoundCounts& counts,
                                   UnfoundWork* work);

}  // namespace bolt::carry_detail
