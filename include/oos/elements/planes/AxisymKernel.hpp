#pragma once

// The kernel of the axisymmetric solids (AxisymTria6InlineMat, AxisymQuad4, AxisymQuad8): the isoparametric solid of
// revolution under loads symmetric about its axis, on the grid points of a coordinate plane of the basic system (the
// X-Z plane, Z the axis, or the X-Y plane, Y the axis; the radius r = X ≥ 0). The formulation and its sources are in
// docs/axisymmetric-elements.md:
//
// - strains (ε_r, ε_z, γ_rz, ε_θ) with ε_θ = u_r / r, the stresses of the isotropic material in three dimensions;
// - the whole ring: K = 2π ∫ Bᵀ D B r dA, M = 2π ∫ ρ Nᵀ N r dA, so that a force at a grid point is the force on the
//   whole circle of its radius (Zienkiewicz & Taylor, The Finite Element Method, vol. 1, chapter 6);
// - the rules of PlaneShapes.hpp (three points for the three-node triangle, whose hoop strain is not constant);
// - the states at the centre and at the corners: the strains of the displacements at the centre and at the corners of
//   the triangles (ε_θ = ∂u_r/∂r on the axis, its limit), extrapolated from the 2 × 2 Gauss points at the corners of
//   the quadrilaterals.

#include "oos/elements/planes/PlaneKernel.hpp"
#include "oos/elements/planes/PlaneShapes.hpp"
#include "oos/elements/planes/PlaneSides.hpp"

#include <vector>

namespace oos::elements
{

// What the kernel needs of one element: its shape and plane, the radius and the axial coordinate of its grid points
// (the corners first), the constants of its IsoMat.
struct AxisymElementData
{
    PlaneShape shape = PlaneShape::Tria6;
    BasicPlane plane = BasicPlane::XZ;
    std::vector<double> r;
    std::vector<double> z;
    double youngModulus = 0.0;
    double poissonRatio = 0.0;
    double density = 0.0;
    double expansion = 0.0; // IsoMat A, and its TREF
    double referenceTemperature = 0.0;

    // The unit vectors of the radial axis (X) and of the axis of revolution (Z or Y) in basic.
    [[nodiscard]] base::Vec3 radialAxis() const noexcept { return {1.0, 0.0, 0.0}; }
    [[nodiscard]] base::Vec3 axialAxis() const noexcept
    {
        return plane == BasicPlane::XZ ? base::Vec3{0.0, 0.0, 1.0} : base::Vec3{0.0, 1.0, 0.0};
    }
};

// The checks of the geometry of a plane element, and a grid point at a negative radius.
[[nodiscard]] PlaneGeometryProblem checkAxisymGeometry(const AxisymElementData& element);

// The stiffness and the mass of the whole ring in the DOFs (u_r, u_z) of the grid points, node by node.
[[nodiscard]] PlaneMatrix axisymStiffness(const AxisymElementData& element);
[[nodiscard]] PlaneMatrix axisymMass(const AxisymElementData& element, bool lumped);
// The mass of the whole ring, 2π ∫ ρ r dA.
[[nodiscard]] double axisymTotalMass(const AxisymElementData& element);

// The state at one place: the strains ε_r, ε_θ, ε_z, γ_rz (engineering shear) and the stresses σ_r, σ_θ, σ_z, τ_rz.
struct AxisymState
{
    double strainR = 0.0;
    double strainTheta = 0.0;
    double strainZ = 0.0;
    double shearStrain = 0.0;
    double stressR = 0.0;
    double stressTheta = 0.0;
    double stressZ = 0.0;
    double shearStress = 0.0;
};

// The equivalent loads (2 N values, node by node, of the whole ring) of the temperature changes ΔT_i of its grid
// points: f = 2π ∫ Bᵀ D ε₀ r dA, ε₀ = α ΔT on the three normal strains, ΔT = Σ N_i ΔT_i.
[[nodiscard]] std::vector<double> axisymThermalLoads(const AxisymElementData& element,
                                                     const std::vector<double>& changes);

// The equivalent loads (2 N values, of the whole ring) of a traction on a side, per unit area of the surface of
// revolution (planeSideTractionLoads, the width 2π r).
[[nodiscard]] std::vector<double> axisymTractionLoads(const AxisymElementData& element, const PlaneSide& side,
                                                      const std::array<double, 2>& tractions, double angle);

// The states under the displacements q = (u_r, u_z) of the grid points: the centre, then each corner. `changes`: the
// temperature changes of the grid points, whose free strains the stresses leave out; empty: none.
[[nodiscard]] std::vector<AxisymState> axisymStates(const AxisymElementData& element, const std::vector<double>& q,
                                                    const std::vector<double>& changes = {});

// The derived values of a state, stresses or strains: the principal value of largest magnitude among the two of the
// r-z plane and the hoop value, the largest shear ((largest − smallest) / 2 for the stresses, largest − smallest for
// the engineering strains) and the von Mises value (planeVonMisesStress, planeVonMisesStrain).
struct AxisymDerived
{
    double largestPrincipal = 0.0;
    double largestShear = 0.0;
    double vonMises = 0.0;
};
[[nodiscard]] AxisymDerived axisymStressValues(const AxisymState& state) noexcept;
[[nodiscard]] AxisymDerived axisymStrainValues(const AxisymState& state) noexcept;

} // namespace oos::elements
