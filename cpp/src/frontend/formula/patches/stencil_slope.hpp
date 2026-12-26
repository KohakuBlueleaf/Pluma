// The least-squares slope over a patch's neighbours (stencil_slope: formula_patches.hpp).
#pragma once

#include <array>
#include <vector>

#include "../formula_patches.hpp"

namespace bolt::detail {

    // The least-squares slope over the offsets d_r (in the patch's two axes) of the neighbours
    // whose values differ from the patch's by the values v_r: g = A^-1 sum d_r v_r, A the sum
    // of d d^T, which is g = sum c_r v_r with c_r = A^-1 d_r; by the symmetric 2 x 2's
    // eigenvectors, a direction whose eigenvalue is below SLOPE_EIGENVALUE_FLOOR of the
    // largest has no neighbours along it (its coefficient is 0). A neighbour off the axes is
    // counted by its own offset in both.
    std::vector<std::array<Real, 2>> fit_coefficients(const std::vector<std::array<Real, 2>>& d);

}  // namespace bolt::detail
