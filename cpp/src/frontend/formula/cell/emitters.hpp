// The emitting surfaces of a formula cell as sources of its field and as pencils.
#pragma once

#include "formula_state.hpp"

namespace bolt::detail {

    // A lobe the cell sends on by lines and not by its row (respond_by_scale's NARROW lines) is a branch for
    // this purpose, and the cell is asked by the lines its table is made by: at an event of each material that
    // has a law of lobes, for every one of the K x K squares of directions an arrival can come from (nine points
    // of the square, the most slanting included: a lobe's projected angle shrinks toward the grazing), by a probe
    // from above a piece of the material along that direction.
    bool sends_narrow_lines(const FormulaState& state);

    // The emitters of the region are the `e` of the kind's equation (EXT-SYS) where every
    // surface that emits is a uniform side (the field form holds the whole source). They are
    // carried by regular PENCILS (a source is regular pencils wherever it can declare them):
    // each emitting piece a lattice of HEMISPHERE pencils about its normal with the cosine law, the
    // groups and the least count ALWAYS declared (the read's maps are one pencil a face bin of the
    // lamp, whichever way the lamp's light enters the solve); the field vectors (`express_source`)
    // and the ray form (`emit`) stay beside them, and the declaration states no preference for
    // either. Any other emitter is carried by its lines.
    void declare_pencils(const FormulaState& state, UnifiedCell* cell);

}  // namespace bolt::detail
