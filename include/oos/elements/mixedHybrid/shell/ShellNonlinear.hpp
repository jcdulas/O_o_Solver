#pragma once

#include "oos/elements/mixedHybrid/core/HessianScalar.hpp"
#include "oos/elements/mixedHybrid/core/Matrix.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElement.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElementDefinition.hpp"
#include "oos/elements/mixedHybrid/shell/ShellGeometry.hpp"
#include "oos/elements/mixedHybrid/shell/ShellReferenceElement.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace oos::elements::mixedHybrid
{

// The nonlinear shell element of the mixed hybrid formulation (document 34 of the reference, section 2.5; M.
// Neunteufel, J. Schöberl, The Hellan-Herrmann-Johnson method for nonlinear shells, Computers & Structures 225 (2019)
// 106109), total Lagrangian on the unknowns of the linear element (ShellElement.hpp), φ = X + u:
// - membrane: the Green strain E_αβ = ½ (∂_α φ · ∂_β φ − a_αβ), interpolated in the Regge space by the same functionals
//   as the linear strain;
// - bending: −(∂_αβ φ · d̂ − b_αβ) + sym ∂γ, d̂ the director of the deformed piece (shellDirector: the unit vector
//   whose products with the tangents φ_,α are the shear γ_α, to second order);
// - kink: on each side of an edge, the angle of d̂ about the deformed tangent t̂, measured from the normal carried by
//   the minimal rotation that takes the tangent to t̂; the angle is followed from the last accepted state (the minimal
//   rotation from the reference tangent is singular when the edge has turned back on itself); the hybrid unknown is
//   the rotation of the edge frame;
// - shear: linear in γ.
// The first and second derivatives of the point measures are computed by forward differentiation (HessianScalar over
// the 17 variables (φ_,1, φ_,2, φ_,11, φ_,22, φ_,12, γ_1, γ_2) of a surface point, the 8 variables (φ_,1, φ_,2, γ_1,
// γ_2) of an edge point). The linear element is the first variation at u = 0: the tangent at the reference equals
// the linear stiffness. The geometric stiffness of a buckling analysis is the second variation of the measures at
// u = 0 with the stresses of the linear solution (membrane, moments in the element and at the kinks).
//
// The reference measures the bending and the kinks with the normal ν̂ of the deformed surface and adds the shear
// linearly: a first variation the same as here, but its second variation pairs the moments with the slope of the
// deflection, which a shear deformable shell turns without turning its fibres. On cells smaller than the thickness
// the moments of a preload then buckled the shell in modes of the size of a cell (spec section 9).
//
// Reference: tdnns/nonlinear.rs (bending_measure, edge_angle, NlPre, EdgePt, prepare, evaluate, accept; the director
// is not in the reference).
//
// Thread-safety: pure functions, except acceptNonlinearState which updates the preparation it is given (one owner).

// The variables of a surface point: φ_,1, φ_,2, φ_,11, φ_,22, φ_,12 (three components each), then the covariant
// components γ_1, γ_2 of the shear; those of an edge point: φ_,1, φ_,2, γ_1, γ_2.
inline constexpr std::size_t SHELL_POINT_VARIABLES = 17;
inline constexpr std::size_t SHELL_EDGE_VARIABLES = 8;

// The director of a piece of shell with tangents a_1, a_2 and covariant shear γ_1, γ_2:
//   d̂ = unit(ν̂ + γ_λ a^λ),  ν̂ = unit(a_1 × a_2),  a^λ the contravariant basis of a_1, a_2,
// the unit vector with a_α · d̂ = γ_α / |ν̂ + γ_λ a^λ|, which is γ_α to second order: the shear γ is the cosine of the
// angle between the fibre and the tangents (the shear strain of a director shell, linear in this element). A piece
// whose fibres keep their direction (d̂ = ν, the surface turning under them by its shear) has the director of the
// reference to second order, and no change of curvature.
template <std::size_t N>
[[nodiscard]] HessianVec3<N> shellDirector(const HessianVec3<N>& a1, const HessianVec3<N>& a2,
                                           const HessianScalar<N>& gamma1, const HessianScalar<N>& gamma2)
{
    const HessianVec3<N> nu = hessianUnit(hessianCross(a1, a2));
    const HessianScalar<N> g11 = hessianDot(a1, a1);
    const HessianScalar<N> g12 = hessianDot(a1, a2);
    const HessianScalar<N> g22 = hessianDot(a2, a2);
    const HessianScalar<N> inverseDeterminant = reciprocal(g11 * g22 - g12 * g12);
    // γ_λ a^λ = c_1 a_1 + c_2 a_2 with a^1 = (g_22 a_1 − g_12 a_2) / det, a^2 = (g_11 a_2 − g_12 a_1) / det
    const HessianScalar<N> c1 = (gamma1 * g22 - gamma2 * g12) * inverseDeterminant;
    const HessianScalar<N> c2 = (gamma2 * g11 - gamma1 * g12) * inverseDeterminant;
    HessianVec3<N> sum;
    for (std::size_t c = 0; c < 3; ++c)
        sum[c] = nu[c] + c1 * a1[c] + c2 * a2[c];
    return hessianUnit(sum);
}

// The bending measure (covariant 11, 22, 12) at a point without the derivatives of the shear, −(φ_,αβ · d̂ − b_αβ)
// (shellDirector), with its gradient and Hessian over the variables of the point; `b` the reference curvature
// (b_11, b_22, b_12). Its first variation in γ is −Γ^λ_αβ γ_λ, the Christoffel part of the covariant derivative of
// the shear.
// Reference: tdnns/nonlinear.rs::bending_measure (there with ν̂ and without the shear)
[[nodiscard]] std::array<HessianScalar<SHELL_POINT_VARIABLES>, 3>
bendingMeasure(const std::array<double, SHELL_POINT_VARIABLES>& variables, const std::array<double, 3>& b);

// The angle of the director of a side about its deformed edge tangent, from the reference normal `nu` carried by the
// minimal rotation taking the reference tangent `t` to the deformed one:
//   t̂ = unit(φ_,α t̂^α),  d̂ = shellDirector(φ_,1, φ_,2, γ_1, γ_2),  s = t + t̂,  r = ν − s (s · ν) / (1 + t · t̂),
//   angle = atan2((r × d̂) · t̂, r · d̂),
// over the variables of the edge point; `tv` = dξ / dτ (the reference edge vector). Its first variation in γ is γ · μ.
// Reference: tdnns/nonlinear.rs::edge_angle (there with ν̂, and γ · μ added linearly)
[[nodiscard]] HessianScalar<SHELL_EDGE_VARIABLES> edgeAngle(const std::array<double, SHELL_EDGE_VARIABLES>& variables,
                                                            const std::array<double, 2>& tv, const SpaceVector& t,
                                                            const SpaceVector& nu);

// An edge point of the nonlinear element.
// Reference: tdnns/nonlinear.rs::EdgePt (t_prev, nu_prev, theta_prev, g, xt, tv, len, t, mmu, te, we; its mc, the
// conormal components of the shear, is the first variation of the angle of the director here)
struct NonlinearEdgePoint
{
    // The tangent, the director of the side and the angle of the side about the edge at the last accepted state (the
    // reference at first): the angle is followed from there, so that the edge may turn by any amount.
    SpaceVector previousTangent{};
    SpaceVector previousNormal{};
    double previousAngle = 0.0;
    PointGeometry g;
    // X_τ and the reference edge vector.
    SpaceVector xt{};
    std::array<double, 2> tv{};
    // |X_τ| and X_τ / |X_τ|.
    double length = 0.0;
    SpaceVector tangent{};
    // m_μμ of every moment function.
    std::vector<double> normalMoments;
    // The canonical edge parameter τ_e and W there.
    double canonicalParameter = 0.0;
    double weight = 0.0;
};

// The data of an element that do not change with its unknowns.
// Reference: tdnns/nonlinear.rs::NlPre (geos, x2, bref, edge, kr, cr, ks)
struct NonlinearPreparation
{
    std::vector<PointGeometry> geometries;
    // X_,11, X_,22, X_,12 at the surface points.
    std::vector<std::array<SpaceVector, 3>> secondDerivatives;
    // b_11, b_22, b_12 at the surface points.
    std::vector<std::array<double, 3>> referenceCurvature;
    // [k][g]
    std::vector<std::vector<NonlinearEdgePoint>> edges;
    // ∫ Rᵀ Ā R (reggeCount²), ∫ Sᵀ D⁻¹ Bᵀ R (momentCount × reggeCount), ∫ γᵀ H γ (unknownCount²), and on a coupled
    // section ∫ Rᵀ B D⁻¹ Bᵀ R (reggeCount², ShellCouplingRemainder.hpp; empty otherwise).
    Matrix kr;
    Matrix cr;
    Matrix ks;
    Matrix kb;
};

// The precomputed data of an element.
// Reference: tdnns/nonlinear.rs::prepare
[[nodiscard]] NonlinearPreparation prepareNonlinear(const ShellReferenceElement& re, const ShellElementDefinition& def);

// The energy, the internal forces and the tangent of the element at its unknowns x.
// Reference: the tuple of tdnns/nonlinear.rs::evaluate
struct NonlinearEvaluation
{
    double energy = 0.0;
    Vector forces;
    Matrix tangent;
};

// The preload of an element whose material is off the surface of its grid points (an offset, or a laminate whose
// bottomOffset puts it off its reference surface): at each surface point, the membrane force about the surface of the
// grid points (local N11, N22, N12; membraneForces of ShellElementStresses.hpp) and the distance z from that surface
// to the middle of the material.
struct MiddlePrestress
{
    std::vector<Voigt3> forces;
    std::vector<double> distances;
};

// The energy, internal forces and tangent of the element at its unknowns x; `momentTerm` (h) and `membraneTerm` (f_R)
// the thermal terms of the moments and of the membrane (null: no temperature). With `geometric` the result is the
// geometric stiffness instead (in `tangent`; energy and forces zero): the second variation of the measures at the
// reference with the stresses of the state x read as a linear solution.
//
// With `middle` (geometric only) it is formed on the middle surface of the material, as that of the other shells
// (shell-quad4-formulation.md, section 12): the membrane term on the displacement u_m of that surface,
// N : (∂_α u_m · ∂_β u_m), and the bending and kink terms with the moments about it, m − z N (z N carried to the moment
// space by the compliance: m_N = M_σ⁻¹ ∫ Sᵀ D⁻¹ z N dA, exact where z N is a moment field of the element). The gradient
// of u_m is the one the element measures: its tangential strain the strain e + z κ̃ that the energy holds (e the Regge
// interpolation of the membrane strain, κ̃ the curvature of the moments), its rotation about the normal that of u with
// the rotation compatible with what that strain adds to the strain of u, and its normal part that of u + z β, β the
// change of the director (pointKinematics). About the surface of the grid points, the moment z N of the membrane
// force over the second variation of the bending measure and of the kinks is not the work of that force on the
// displacement of the middle surface: on a C0 surface their difference is a sum over the edges, which made a laminate
// whose reference surface is 1.5 thicknesses off its middle buckle at 20 % of its load.
//
// On a coupled section the element holds the remainder of the coupling (ShellCouplingRemainder.hpp, without free
// strains) on the Regge interpolation of the Green strain: its tangent at the reference is the linear stiffness. With
// `geometric` its membrane forces join those of the moments: B D⁻¹ r of the moments r of the remainder of the preload
// given by `remainder` (at the surface points, with the free strains of the preload case), or those of the state x
// without free strains when `remainder` is empty.
// Reference: tdnns/nonlinear.rs::evaluate (the middle surface and the remainder are not in the reference)
[[nodiscard]] NonlinearEvaluation evaluateNonlinear(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                                    const ShellElementMatrices& matrices,
                                                    const NonlinearPreparation& preparation, std::span<const double> x,
                                                    const Vector* momentTerm, const Vector* membraneTerm,
                                                    bool geometric, const MiddlePrestress* middle = nullptr,
                                                    std::span<const Voigt3> remainder = {});

// The gradient of φᵀ·K(x)·φ with respect to the preload unknowns x, K(x) the geometric stiffness evaluateNonlinear
// gives with `geometric`: entry k is φᵀ·K(e_k)·φ, the thermal terms (constant in x) left out. K is linear in the
// stresses of x and they are linear in x, so the gradient is the transpose of the stress maps applied to the products
// of φ with the second variations of the measures: one pass over the points instead of one K per unknown. Used by the
// derivative of a buckling factor through its preload.
[[nodiscard]] Vector geometricStiffnessGradient(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                                const ShellElementMatrices& matrices,
                                                const NonlinearPreparation& preparation, std::span<const double> phi);

// Takes the state x as the new start of the angles of the edges (after a converged step).
// Reference: tdnns/nonlinear.rs::accept
void acceptNonlinearState(const ShellReferenceElement& re, const ShellElementDefinition& def,
                          NonlinearPreparation& preparation, std::span<const double> x);

} // namespace oos::elements::mixedHybrid
