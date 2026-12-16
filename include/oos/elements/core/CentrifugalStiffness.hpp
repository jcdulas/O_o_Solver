#pragma once

#include "oos/base/math/Mat3.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace oos::elements
{

// Three unknowns of an element matrix that are the components of one displacement vector: their places in the matrix
// (ABSENT for a component the matrix does not have) and the gradient of the acceleration field in their axes.
struct TranslationUnknowns
{
    static constexpr std::int32_t ABSENT = -1;

    std::array<std::int32_t, 3> places{ABSENT, ABSENT, ABSENT};
    base::Mat3 gradient{};
};

// The load stiffness −∂f/∂u of an acceleration field that varies with the position, a(x) = G·x + c, on an element of
// mass matrix M. The load M·a(x) becomes M·a(x + u) when the structure moves by u, so that
//     K = −M·A,   A = G on each displacement vector of the unknowns, zero on the other unknowns (the rotations).
// For a rotation ω about an axis, the force of the field on the mass has G = ω² (I − n nᵀ) and K is −ω²·M across the
// axis: the softening of a rotating structure, by which a mass moved away from the axis is pulled further (R. D. Cook,
// D. S. Malkus, M. E. Plesha and R. J. Witt, "Concepts and Applications of Finite Element Analysis", 4th edition,
// Wiley, 2002, section 18.6). Where M couples a displacement and a rotation the product is not symmetric: its
// symmetric part −½ (M·A + Aᵀ·M) is given. `mass` and the result are `size` × `size`, row-major; `gradient` of each
// vector is symmetric (an angular acceleration, its skew part, does no work in a lumped mass and is left out).
[[nodiscard]] std::vector<double> centrifugalStiffness(std::span<const double> mass, std::size_t size,
                                                       std::span<const TranslationUnknowns> translations);

} // namespace oos::elements
