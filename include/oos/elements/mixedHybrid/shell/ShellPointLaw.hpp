#pragma once

#include "oos/elements/mixedHybrid/core/Matrix.hpp"
#include "oos/elements/mixedHybrid/shell/ShellGeometry.hpp"
#include "oos/elements/mixedHybrid/shell/ShellSection.hpp"
#include "oos/elements/mixedHybrid/shell/ShellTypes.hpp"

#include <array>
#include <optional>
#include <utility>

namespace oos::elements::mixedHybrid
{

// The section law of a shell element of the mixed hybrid formulation at a point: the section moved to the surface of
// the grid points (offset), the matrices of the partially mixed form, the free thermal strains, and the maps between
// covariant, contravariant and local components (document 34 of the reference, section 3.2).
//
// Components: covariant strains (11, 22, 12) are ε_αβ in the reference coordinates; local Voigt strains (11, 22,
// 2 × 12) are in the local frame (e1, e2) with engineering shear; local moments (m11, m22, m12) are plain components.
// The formulation's bending strain is κ = −δb, the change of the second fundamental form (the curvature operator).
//
// On a curved surface the law follows the Kirchhoff kinematics of the parallel surfaces X + z ν, which move with
// u + z δν (docs/mixed-hybrid-formulation-spec.md, section 3.7), about the middle of the material, at z = z0 + z_m
// from the surface of the grid points (z0 the offset, z_m the middle of a laminate whose bottomOffset puts it off its
// reference surface):
// - the section, moved to the middle of its material, acts on the strain ε of that surface and the change
//   κ* = κ_m − (K_m ε + ε K_m) of its curvature tensor K_m: the strain at ζ from it is
//   ε + ζ κ* − ζ²/2 (K_m κ* + κ* K_m), and the area there is 1 + ζ tr K_m times its own, to first order in ζ K_m
//   (middleSectionAt);
// - the strains (ε, κ*) of the middle surface are G (e, κ) of those of the surface of the grid points, exact for any
//   z (middleStrainMap), and its area is μ = det(I + z K) times theirs;
// - about the surface of the grid points the section is then [A' B'; B'ᵀ D'] = μ Gᵀ [A* B*; B*ᵀ D*] G, the thermal
//   resultants μ Gᵀ (N_T*, M_T*), the inertia that of the plate about the middle,
//   μ (I0, I1 + z I0, I2 + 2 z I1 + z² I0);
// - a free uniform rise is the homothety of the middle surface (freeStrains).
// On a flat element G is the shift (e + z κ, κ), μ = 1, and the section the plate's (sectionAt). The temperatures
// (T0, T1) are those of the reference surface of the section and the gradient through it.
//
// Reference: tdnns/element.rs (section_at, Laws, laws, free_strains, cov_to_voigt, voigt_to_cov, con_to_local); the
// law of a curved surface is not in the reference.
//
// Thread-safety: pure functions.

// The section at a point of a flat element, moved to the surface of the grid points by the shift of an offset z0:
// B' = B + z0 A, D' = D + 2 z0 B + z0² A, the moments of the thermal forces and the inertia shifted the same way.
// Reference: tdnns/element.rs::section_at
[[nodiscard]] SectionPoint sectionAt(const ShellSection& section, double offset, double xi, double eta,
                                     const SurfaceFrame& frame);

// The section at a point about the middle of its material (at the offset and the middle z_m from the surface of the
// grid points), on the strains of that surface and the change of its curvature: (A*, B*, D*) and (N_T*, M_T*) of the
// header comment for a section with both parts on a curved element, the plate's moved to the middle otherwise; the
// inertia of the plate about the middle; the homothety terms of its free strains; its `middle` is z_m.
[[nodiscard]] SectionPoint middleSectionAt(const ShellSection& section, double offset, double xi, double eta,
                                           const PointGeometry& g);

// G (6 × 6): the strains (ε, κ*) of the parallel surface at `distance` from the surface of the grid points per unit
// strain (e, κ) of that surface, local Voigt with engineering shear (the change of curvature κ_m of that surface for a
// section that lacks a part, whose law has no curvature terms). Throws SolverError when the distance reaches a
// centre of curvature.
[[nodiscard]] Matrix middleStrainMap(const PointGeometry& g, double distance, SectionParts parts);

// The section at a point of an element whose section lies at z0 from the surface of the grid points, about that
// surface: μ Gᵀ [A* B*; B*ᵀ D*] G, the thermal resultants and the inertia of the header comment; sectionAt on a flat
// element. Its third moments and its middle are zero (used in the law of the middle).
[[nodiscard]] SectionPoint sectionAtGeometry(const ShellSection& section, double offset, double xi, double eta,
                                             const PointGeometry& g);

// μ0: the area of the offset surface at z0 over that of the surface of the grid points.
// Reference: tdnns/element.rs::offset_area
[[nodiscard]] double offsetArea(const PointGeometry& g, double offset);

// Whether the surface is flat at the point (no derivative of the normal there): the section law is the plate's.
[[nodiscard]] bool isFlatPoint(const PointGeometry& g);

// The matrices of the section used by the mixed form: Ā = A − B D⁻¹ Bᵀ, D⁻¹, D⁻¹ Bᵀ, B and H; whether membrane and
// bending are coupled (B ≠ 0) and B D⁻¹ Bᵀ, which the remainder of the coupling reads (spec section 3.8; not in the
// reference).
// Reference: tdnns/element.rs::Laws
struct SectionLaws
{
    Matrix33 abar{};
    Matrix33 dinv{};
    Matrix33 dinvBt{};
    Matrix33 b{};
    Matrix22 h{};
    bool coupled = false;
    Matrix33 bDinvBt{};
};

// A membrane-only section on the surface of the grid points (D = 0, spec section 4.1; not in the reference) has no
// moments: D⁻¹ = 0, D⁻¹ Bᵀ = 0 and Ā = A. Throws InternalError when D is singular otherwise (a section without
// bending stiffness, which the element family refuses before building an element).
// Reference: tdnns/element.rs::laws
[[nodiscard]] SectionLaws sectionLaws(const SectionPoint& point);

// Whether a section carries moments about the surface of the grid points: every section but a membrane-only one
// without offset. An offset membrane bends about that surface (B' = z0 A, D' = z0² A: the strain of the membrane is
// e + z0 κ), and a bending-only section has D. Not in the reference (spec section 4.1).
[[nodiscard]] bool sectionCarriesMoments(SectionParts parts, double offset);

// The compliance of the membrane and bending part of a section point (6 × 6): [A B; Bᵀ D]⁻¹ for a section with both
// parts (InternalError when it is singular); for a membrane-only or bending-only section, whose matrix is singular, a
// generalised inverse C (M C M = M): with the scaling S = diag(1/√M_ii) (0 where M_ii = 0) and the eigenpairs
// (λ_k, v_k) of S M S, C = S (Σ_{λ_k > 1e-10 λ_max} v_k v_kᵀ / λ_k) S. On a block-diagonal section (no offset) it is
// the inverse of the block given and zero elsewhere: the strains of the part a section lacks are zero; on an offset
// membrane it gives one of the strains (e, κ) of the same e + z0 κ.
[[nodiscard]] Matrix membraneBendingCompliance(const SectionPoint& point);

// The free strains (e0, κ0) of the section for the temperatures (T0, T1), local Voigt with engineering shear:
// (e0, κ0) = [A B; Bᵀ D]⁻¹ (N_T, M_T) (membraneBendingCompliance) plus its homothety terms (T0 homothetyPerRise +
// T1 homothetyPerGradient), which a section of a curved element has: there a uniform rise is the homothety of the
// middle surface of the material, without stress. Throws InternalError when the section is singular.
// Reference: tdnns/element.rs::free_strains (whose homothety is that of the surface of the grid points)
[[nodiscard]] std::pair<Voigt3, Voigt3> freeStrains(const SectionPoint& point,
                                                    const std::array<double, 2>& temperatures);

// T: covariant strain (11, 22, 12) to local Voigt (11, 22, 2 × 12), from c[α][I] = e_I · a^α:
//   ε_IJ = Σ_αβ c[α][I] c[β][J] ε_αβ.
// Reference: tdnns/element.rs::cov_to_voigt
[[nodiscard]] Matrix33 covariantToVoigt(const Matrix22& c);

// Local Voigt strain (11, 22, 2 × 12) to covariant (11, 22, 12), from d[α][I] = e_I · a_α: ε_αβ = d[α][I] d[β][J] ε_IJ.
// Reference: tdnns/element.rs::voigt_to_cov
[[nodiscard]] Voigt3 voigtToCovariant(const Matrix22& d, const Voigt3& v);

// Reference contravariant (S^11, S^22, S^12) to local moments (m11, m22, m12): the double contravariant Piola map
// m^IJ = d[α][I] d[β][J] S^αβ / j², from d[α][I] = e_I · a_α.
// Reference: tdnns/element.rs::con_to_local
[[nodiscard]] Matrix33 contravariantToLocal(const Matrix22& d, double j);

// ---- small fixed-size algebra used by the shell kernel ----------------------------------------------------------

// The inverse of a 3 × 3 matrix by its adjugate; empty when the determinant is zero.
[[nodiscard]] std::optional<Matrix33> inverse33(const Matrix33& m);
// m · v.
[[nodiscard]] Voigt3 times33(const Matrix33& m, const Voigt3& v);
// mᵀ · v.
[[nodiscard]] Voigt3 transposeTimes33(const Matrix33& m, const Voigt3& v);
// a · b.
[[nodiscard]] Matrix33 product33(const Matrix33& a, const Matrix33& b);

} // namespace oos::elements::mixedHybrid
