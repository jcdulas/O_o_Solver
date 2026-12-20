#pragma once

#include "oos/elements/mixedHybrid/core/Matrix.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElement.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElementDefinition.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElementLoads.hpp"
#include "oos/elements/mixedHybrid/shell/ShellPointLaw.hpp"
#include "oos/elements/mixedHybrid/shell/ShellReferenceElement.hpp"

#include <span>
#include <vector>

namespace oos::elements::mixedHybrid
{

// The remainder of the membrane-bending coupling of a shell element of the mixed hybrid formulation (spec section
// 3.8; not in the reference).
//
// The partially mixed form (ShellElement.hpp) writes the energy of a section (A, B, D) on the membrane strain e and
// the curvature κ as
//   ½ e · Ā e + ½ (Bᵀ e + D κ) · D⁻¹ (Bᵀ e + D κ),   Ā = A − B D⁻¹ Bᵀ,
// and the moments of the element hold only the projection P of Bᵀ e + D κ on the moment space (P orthogonal in the
// compliance D⁻¹). The two spaces are not the same (the Regge space of the strains and the Hellan-Herrmann-Johnson
// space of the moments, mapped covariantly and by the Piola map). Where the moment Bᵀ e of a membrane strain has a
// pattern the moment space lacks, that part of the moment is lost with its energy and the strain keeps the stiffness
// Ā alone. On a section far from the surface of the grid points Ā is a small part of A (A h² / (h² + 12 z²) for a
// homogeneous section of thickness h at z from it), and in buckling the membrane of the grid surface gives way before
// the plate does.
//
// The element keeps that energy: the remainder of the coupling
//   r = (I − P) Bᵀ (e − e0)
// (e0 the free membrane strain) adds ½ ∫ r · D⁻¹ r dA to the energy. With R the membrane basis, I the interpolation
// of the membrane strain, K_b = ∫ Rᵀ B D⁻¹ Bᵀ R dA, C_R = ∫ Sᵀ D⁻¹ Bᵀ R dA and H = C_R I
// (ShellElementMatrices::remainderPairing):
//   K_r = Iᵀ K_b I − Hᵀ M_σ⁻¹ H,
//   r = Bᵀ (R I x − e0) − S M_σ⁻¹ (H x − h_r),   h_r = ∫ Sᵀ D⁻¹ Bᵀ e0 dA,
//   f_r = Iᵀ ∫ Rᵀ B D⁻¹ Bᵀ e0 dA − Hᵀ M_σ⁻¹ h_r (the load of the free strains).
// A membrane strain without curvature then has its whole stiffness A = Ā + B D⁻¹ Bᵀ. A section without coupling
// (B = 0) adds nothing, and the constant states are in the moment space, so the patch tests do not change. The
// moments of the section are m + r and its membrane forces Ā (e − e0) + B D⁻¹ (m + r). r is orthogonal to the moment
// space, so the projection of m + r is m.
//
// The curvature is left out of the remainder. In a bending about the middle of the section, e + A⁻¹ B κ = 0, the part
// of Bᵀ e that the moment space lacks matches one of D κ, which the moments lack by design; the remainder counts it
// with the stiffness B D⁻¹ Bᵀ in place of the bending about the middle. That part vanishes as the mesh is refined,
// and the curvature at the points of an element is not the curvature the moments read (they read the kinks too):
// with it the remainder took the errors of the curvature of distorted elements into the membrane (spec section 3.8).
//
// Thread-safety: pure functions.

// h_r = ∫ Sᵀ D⁻¹ Bᵀ e0 dA for the temperatures (momentCount values, zero without temperature or coupling).
[[nodiscard]] Vector remainderMomentTerm(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                         const TemperaturesAt& temperatures);

// M_σ⁻¹ (H x − h_r): the projection of Bᵀ (e − e0) on the moment space. Empty when the section is not coupled.
[[nodiscard]] Vector remainderCoefficients(const ShellElementMatrices& matrices, std::span<const double> x,
                                           const Vector& remainderTerm);

// r = Bᵀ (e − e0) − S c at a point, from the membrane strain less its free part (`strain`), the moment basis there
// (`moments`, 3 × momentCount) and the coefficients c of remainderCoefficients.
[[nodiscard]] Voigt3 remainderMoment(const SectionLaws& laws, const Voigt3& strain, const Matrix& moments,
                                     const Vector& coefficients);

// r at the surface points of the element for the unknowns x and the temperatures (empty temperatures: none). Empty
// when the section is not coupled.
[[nodiscard]] std::vector<Voigt3> remainderMoments(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                                   const ShellElementMatrices& matrices, std::span<const double> x,
                                                   const TemperaturesAt& temperatures);

} // namespace oos::elements::mixedHybrid
