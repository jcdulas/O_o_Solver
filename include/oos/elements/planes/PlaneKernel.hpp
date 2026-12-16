#pragma once

// The kernel of the plane elements (PlaneStressTria3 ... PlaneStrainQuad8): the isoparametric membrane of a plane
// stress or plane strain state, on the grid points of one coordinate plane of the basic system. The formulation and
// its sources are in docs/plane-elements.md:
//
// - PlaneTria3: the constant strain triangle, one point (Zienkiewicz & Taylor, The Finite Element Method, vol. 1,
// §4.2);
// - PlaneQuad4: the bilinear quadrilateral with the two incompatible modes 1 − ξ², 1 − η² of Wilson, Taylor, Doherty &
//   Ghaboussi (1973), their derivatives taken at the centre and scaled by det J0 / det J so that a constant strain is
//   represented (Taylor, Beresford & Wilson 1976, "QM6"), 2 × 2 Gauss points, the modes condensed per element;
// - PlaneTria6: the quadratic triangle, the seven-point rule;
// - PlaneQuad8: the serendipity quadrilateral, the full 3 × 3 rule (no spurious mode on one element).
//
// The mass is the consistent ∫ (ρ t + NSM) Nᵀ N dA, or its HRZ diagonal (Hinton, Rock & Zienkiewicz 1976) when lumped.
// The states are recovered at the centre (every shape) and at the corners (all but PlaneTria3): extrapolated from the
// 2 × 2 Gauss points for the quadrilaterals, the strains of the displacements at the corners of the PlaneTria6.

#include "oos/base/math/Mat3.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/elements/planes/PlaneShapes.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace oos::elements
{

// The state through the thickness: σ_n = 0 (plane stress) or ε_n = 0 (plane strain).
enum class PlaneState : unsigned char
{
    Stress,
    Strain
};

// The coordinate plane of the basic system an element lies in: its first in-plane axis is X, its second Z or Y; the
// other axis is the normal, along which the element has no stiffness.
enum class BasicPlane : unsigned char
{
    XZ,
    XY
};

// What the kernel needs of one element: its shape, state and plane, the in-plane coordinates (a along X, b along the
// second axis) of its grid points in the order of the card (corners first), the thickness at each corner, and the
// constants of its IsoMat.
struct PlaneElementData
{
    PlaneShape shape = PlaneShape::Quad4;
    PlaneState state = PlaneState::Stress;
    BasicPlane plane = BasicPlane::XZ;
    std::vector<double> a;
    std::vector<double> b;
    std::vector<double> cornerThickness;
    double youngModulus = 0.0;
    double poissonRatio = 0.0;
    double density = 0.0;
    double nonStructuralMass = 0.0; // per unit area
    double expansion = 0.0;         // IsoMat A, and its TREF
    double referenceTemperature = 0.0;

    // The unit vectors of the in-plane axes in basic.
    [[nodiscard]] base::Vec3 firstAxis() const noexcept { return {1.0, 0.0, 0.0}; }
    [[nodiscard]] base::Vec3 secondAxis() const noexcept
    {
        return plane == BasicPlane::XZ ? base::Vec3{0.0, 0.0, 1.0} : base::Vec3{0.0, 1.0, 0.0};
    }
};

// What a geometry check finds wrong with an element.
enum class PlaneGeometryProblem : unsigned char
{
    None,
    ZeroArea,      // a Jacobian that is zero at a point of the rule
    Distorted,     // a Jacobian that changes sign within the element (a re-entrant corner, a mid-side node too far)
    NegativeRadius // a grid point of an axisymmetric element at a negative radius
};

// The sign of the Jacobian at every point of the stiffness rule (and at the corners): one sign, not zero.
[[nodiscard]] PlaneGeometryProblem checkPlaneGeometry(const PlaneElementData& element);

// A dense row-major square matrix of the in-plane DOFs (u_a, u_b of each grid point, node by node: 2 N rows).
struct PlaneMatrix
{
    std::size_t size = 0;
    std::vector<double> values;

    explicit PlaneMatrix(std::size_t n) : size(n), values(n * n, 0.0) {}
    [[nodiscard]] double operator()(std::size_t i, std::size_t j) const { return values[i * size + j]; }
    [[nodiscard]] double& operator()(std::size_t i, std::size_t j) { return values[i * size + j]; }
};

// The stiffness of the element in its in-plane DOFs.
[[nodiscard]] PlaneMatrix planeStiffness(const PlaneElementData& element);

// The mass of the element on its in-plane DOFs (the same on both directions), consistent or lumped (HRZ).
[[nodiscard]] PlaneMatrix planeMass(const PlaneElementData& element, double addedNonStructuralMass, bool lumped);

// The total mass (ρ t + NSM) A of the element.
[[nodiscard]] double planeTotalMass(const PlaneElementData& element, double addedNonStructuralMass);

// The state at one place of an element: the in-plane strains ε_a, ε_b, γ_ab (engineering shear) and the normal strain
// ε_n, the in-plane stresses σ_a, σ_b, τ_ab and the normal stress σ_n.
struct PlaneState3D
{
    double strainA = 0.0;
    double strainB = 0.0;
    double shearStrain = 0.0;
    double strainN = 0.0;
    double stressA = 0.0;
    double stressB = 0.0;
    double shearStress = 0.0;
    double stressN = 0.0;
};

// The equivalent loads (2 N values, node by node) of the temperature changes ΔT_i of its grid points:
// f = ∫ Bᵀ D ε₀ t dA with the free strain ε₀ = α ΔT (1, 1, 0) in plane stress and (1 + ν) α ΔT (1, 1, 0) in plane
// strain (the normal strain held), ΔT = Σ N_i ΔT_i; the incompatible modes of the PlaneQuad4 condensed,
// f = f_u − K_uα K_αα⁻¹ f_α. A uniform change of a free element gives no stress.
[[nodiscard]] std::vector<double> planeThermalLoads(const PlaneElementData& element,
                                                    const std::vector<double>& changes);

// The states of the element under the in-plane displacements q (2 N values, node by node): the centre first, then
// each corner in the order of the card (none for PlaneTria3). `changes`: the temperature changes of its grid points,
// whose free strains the stresses leave out (σ = D (ε − ε₀)), the strains being the total ones; empty: none.
[[nodiscard]] std::vector<PlaneState3D> planeStates(const PlaneElementData& element, const std::vector<double>& q,
                                                    const std::vector<double>& changes = {});

// The von Mises stress of a state, √(½((σ_x − σ_y)² + (σ_y − σ_z)² + (σ_z − σ_x)²) + 3 τ²), and its counterpart of
// the strains, (√2 / 3) √((ε_x − ε_y)² + (ε_y − ε_z)² + (ε_z − ε_x)² + 3/2 γ²) (the octahedral form of the solids).
[[nodiscard]] double planeVonMisesStress(const PlaneState3D& state) noexcept;
[[nodiscard]] double planeVonMisesStrain(const PlaneState3D& state) noexcept;

} // namespace oos::elements
