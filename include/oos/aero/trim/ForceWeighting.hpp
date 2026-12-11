#pragma once

#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/trim/ReferenceCoefficients.hpp"
#include "oos/base/math/Vec3.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace oos::aero
{

// The loads of the boxes at their centers, the aerodynamic k set, two a box: a force along the normal, and the moment
// that works in the slope ∂h/∂x of the box (x the flow in its plane). A force F along the normal at the force point of
// a box is the pair (F, F·a) at its center, a the distance from the center to the force point along the flow (negative:
// the force point is ahead).
struct CenterLoads
{
    std::vector<double> forces;  // one per box
    std::vector<double> moments; // one per box
};

// One term of a weighting matrix of the k set: row and column 2·b for the force of the box at position b of
// AeroBoxes, 2·b + 1 for its moment.
struct WeightTerm
{
    std::size_t row = 0;
    std::size_t column = 0;
    double value = 0.0;
};

// The terms of W·B: the loads a map B gives (the forces of the slender bodies, SlenderBodyTheory::forceTerms), weighted
// by W (AeroWeightingMatrix), both as terms of the k set. A term of the product is w·b for each term w of W whose
// column is the row of a term b of B; a product without a term is given one of zero (no load, not the identity).
[[nodiscard]] std::vector<WeightTerm> weightedMap(std::span<const WeightTerm> weighting,
                                                  std::span<const WeightTerm> map);

// The weighting of the theoretical aerodynamic forces (the matrix AeroWeightingMatrix, or AeroWeightingFactor, of the
// direct matrix input): the forces and moments the lattice gives at the centers of the boxes, P_k, are replaced by
// W_kk·P_k before they load the structure and before they are summed, so that measured or computed corrections of the
// lift and of the moment of each box, or of one box by another, enter the trim, its derivatives and the divergence.
// The pressures themselves are not changed. Without a matrix, or with the identity, nothing is weighted. The forces
// of pressures given beside the lattice's (AeroPressureMatrix, AeroPressureVector) are not theoretical: they are not
// passed through it.
//
// The moment of a box as a vector: a rotation ω about the axis s = n × f (n the normal, f the flow in the plane of the
// box) lowers the slope, ∂h/∂x = −ω, so that the moment M that works in the slope is the vector −M·s.
//
// Thread-safety: immutable. Ownership: owns its terms; borrows the boxes, which must outlive it.
class ForceWeighting
{
public:
    // `terms`: the stored terms of W_kk (TrimCorrections::weightTerms); empty: the identity.
    ForceWeighting(const AeroBoxes& boxes, std::vector<WeightTerm> terms);

    [[nodiscard]] bool isIdentity() const noexcept { return m_terms.empty(); }
    // The weighted loads at the centers of the boxes for forces along their normals at their force points (one per
    // box).
    [[nodiscard]] CenterLoads centerLoadsOf(std::span<const double> boxForces) const;
    // The resultant about `origin` (aerodynamic frame) of loads at the centers of the boxes.
    [[nodiscard]] AeroResultant resultantOf(const CenterLoads& loads, const base::Vec3& origin) const;

    // The distance from the center of a box to its force point along the flow in its plane, and the vector of a unit
    // moment of its center load, −(n × f).
    [[nodiscard]] static double armOf(const AeroBox& box);
    [[nodiscard]] static base::Vec3 momentVectorOf(const AeroBox& box);

private:
    const AeroBoxes* m_boxes;
    std::vector<WeightTerm> m_terms; // bounded by the terms of the matrix
};

} // namespace oos::aero
