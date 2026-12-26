// A draw of an event's law as a whole (private to the frontends: the kind of cell that owns the law gives it, the
// formula kind draws an event's wide response with it).
#pragma once

#include <functional>

#include "bolt/core/vec.hpp"
#include "bolt/unified/ray_part.hpp"

namespace bolt {

    // For the event `handle`: a direction by the law whose reflections are line 0 and whose diffuse base is the
    // field-law line, each part of it in proportion to its albedo at this arrival. The first number picks the part and
    // goes on within it: of numbers laid evenly each part takes its share of the draws, to within one. The density is
    // that of line 0 (LobeKernelFn), and no weight is given. False: the event's law has no such parts, whatever `u`.
    using WholeLineFn = std::function<bool(const Handle& handle, Vec2 u, LineDraw* out)>;

}  // namespace bolt
