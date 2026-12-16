#pragma once

#include "oos/elements/core/ElementBatchView.hpp"
#include "oos/elements/core/ElementMatrixBlock.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace oos::elements
{

// The surface of an element a normal pressure acts on, by its grid points: its corners, then its mid-side nodes in the
// order of SurfaceShapeFunctions.
struct PressureSurface
{
    static constexpr std::int32_t ABSENT = -1; // a mid-side node the element does not have

    std::size_t cornerCount = 0;
    std::size_t nodeCount = 0;
    std::array<std::int32_t, 8> gridRows{};
    // The side a positive pressure pushes to: 1 along a₁ × a₂, the tangents of the parameters (the normal of a shell),
    // −1 against it.
    double side = 1.0;
};

// Appends the load stiffness of a pressure that stays normal to its surface as it moves, −∂f/∂u. The loads are
//     f_i = s ∫ p N_i (x,a × x,b) da db,
// and a displacement u of the surface changes x,a × x,b by u,a × x,b + x,a × u,b, so that
//     K_ij·u_j = −s ∫ p N_i (N_j,a u_j × x,b + N_j,b x,a × u_j) da db
// (H. D. Hibbitt, "Some follower forces and load stiffness", Int. J. Numer. Meth. Engng 14, 1979, pp. 937-941). The
// matrix is symmetric up to a term on the outline of the loaded surface, which vanishes where the outline is held or
// the surface closed (K. Schweizerhof and E. Ramm, "Displacement dependent pressure loads in nonlinear finite element
// analyses", Computers & Structures 18, 1984, pp. 1099-1114): its symmetric part is taken. On the translations of the
// grid points, in their displacement systems. A missing mid-side node moves with the middle of its corners.
void appendFollowerStiffness(const ElementBatchView& view, std::int64_t elementRow, const PressureSurface& surface,
                             const std::array<double, 4>& cornerPressures, ElementMatrixBlock& block);

} // namespace oos::elements
