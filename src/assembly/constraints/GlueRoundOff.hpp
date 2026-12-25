#pragma once

#include <algorithm>
#include <cmath>

namespace oos::assembly
{

// The share of the largest coefficient of a row on the face of an element of a formulation with unknowns besides its
// grid points under which a coefficient is dropped. These coefficients are sums over the points of a rule (the moments
// of the edges and of the interiors) and over the functions of the element under each point, and many of them are zero
// (a function of the primary element that vanishes on the edge a point lies on, a moment the rule makes orthogonal to a
// function); computed, they are rounding errors. On two plates glued face to face cell on cell, of 8 × 6, 12 × 10 and
// 20 × 16 cells, these were 88 % of the terms, all below 1e-11 of the largest of their row, and every other term was
// above 1e-6 of it. Kept, they coupled every dependent DOF to hundreds of others, and the elimination of the dependent
// DOFs filled the matrices (the normal modes of the plates of 20 × 16 cells took 24.7 s, 5.7 s without them, against
// 0.86 s for the plate in one shell). Every DOF these rows name is a length (a grid translation or an unknown of such
// an element, whose functions are dimensionless on its reference element), so the coefficients of a row are of one
// unit, and one dropped weighs less than this share of the largest in its relation. Cells that do not lie on one
// another leave fewer zeros (an edge crosses primary elements whose functions do not vanish on it) and true terms as
// small as the rounding errors (at a point near the line where a function vanishes): on the meshes of
// docs/mixed-hybrid-formulation-spec.md section 5.10, 46 % to 73 % of the terms are dropped and the results move by at
// most 5e-10.
inline constexpr double ROUND_OFF_SHARE = 1.0e-10;

// The largest magnitude of the values `valueOf` gives for `items`.
template <typename Items, typename ValueOf>
double largestMagnitude(const Items& items, ValueOf valueOf)
{
    double largest = 0.0;
    for (const auto& item : items)
        largest = std::max(largest, std::fabs(valueOf(item)));
    return largest;
}

} // namespace oos::assembly
