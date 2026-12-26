#pragma once

// GlueLayer: one element of the interface layer of a glued contact (the model parameter GlueMethod = InterfaceLayer).
// No deck holds it: the solver makes one for every two faces of the glued bodies that meet (input::GlueLayerTable).
//
// The two surfaces are held together by an elastic layer without thickness. Its energy is that of the gap between the
// motions u_1 and u_2 the two bodies give to one point x of space,
//
//     W = ½ ∫ ( k_t |g − (g·n) n|² + k_n (g·n)² ) dA,      g = u_2(x) − u_1(x),
//
// n the normal of the surface, over the common area of the two surfaces (input/tables/GlueLayerGeometry gives the
// points and their areas). Each body gives the motion of x from its own surface with its rotation there,
// u(x) = u(X) + θ(X) × (x − X), X its point facing x: a rigid motion of the two bodies has no gap, whatever the
// distance between the surfaces, so the layer resists none. Nothing is eliminated and no body is the master: the two
// may be exchanged, and neither needs the finer mesh.
//
// Stiffness. The compliance of the layer is a small share of that of the material beside it, the two bodies in series
// (c the length of material each stands for, E and G its moduli: 1/k_n = Σ c/E, 1/k_t = Σ c/G):
//   - a shell: c = SHELL_SHARE · t/2, a hundredth of its half thickness;
//   - a solid: c = SOLID_SHARE · H, H the mean side of its glued faces (a solid of linear displacement cannot follow a
//     stiffer layer: the layer would lock it to the mesh of the other body);
//   - an edge of a shell on a face or on another edge: that of the half thickness of the shell it meets.
// Between two shells glued face to face each stiffness has a bound,
//     k_n ≤ BENDING_BOUND · E·h³/H⁴,      k_t ≤ MEMBRANE_BOUND · E·h/H²,
// h the sum of their thicknesses and H the larger of the two mean sides. A cell of side H cannot bend within itself
// into the shape of the other mesh; a layer much stiffer than the bending E·h³/H⁴ (or the stretching E·h/H²) of the
// cell would forbid the bending of both sheets instead of holding them together. The bound is a multiple of the
// stiffness of a cell, so the layer still transmits what a cell can carry, and it grows without limit as the mesh is
// refined. One value holds for a whole pair, so that a few small cells do not harden their part of it.
//
// Motion of a surface at its point X, in the ClassicFormulation (grid points i, shape functions N_i of the face):
//   - a shell: u = Σ N_i u_i + n b, θ = (I − n nᵀ) Σ N_i θ_i + n ω, ω = Σ ½ (n × ∇N_i)·u_i, the rotation of the sheet
//     in its plane. b is the deflection the rotations of the ends of each edge give between them on a linear shell,
//     b = Σ_edges ½ q_ab (θ_a − θ_b)·((x_b − x_a) × n), q_ab the function of the edge (N_a N_b on it): a plate element
//     bends between its grid points although its shape functions do not say it, and two meshes of different sides
//     would otherwise be held flat against each other;
//   - a solid: u = Σ N_i u_i and θ the rotation of its surface, −Σ (n × ∇N_i)(n·u_i) + n Σ ½ (n × ∇N_i)·u_i.
// In a formulation with its own unknowns, that of the element itself (FormulationModel::facePointMotion).
//
// Facets: stiffness, and its derivatives with respect to a design. The layer has no mass, no thermal expansion, no
// output, and, as the fasteners, no differential stiffness.
//
// Design. The layer has no field of its own: it follows those of the elements it joins, by the thickness, the offset
// and the moduli of their sections, read in the snapshot it is computed in. Where the bodies meet does not change with
// a design (input::GlueLayerTable), nor the sides H of the cells: the grid points glued cannot be moved by a shape.
//
// Problem reported by check(): a face whose element has no section to take the moduli from.

#include "oos/elements/core/ElementFamily.hpp"

#include <string_view>

namespace oos::elements
{

inline constexpr double GLUE_LAYER_SHELL_SHARE = 0.01;
inline constexpr double GLUE_LAYER_SOLID_SHARE = 0.05;
inline constexpr double GLUE_LAYER_BENDING_BOUND = 100.0;
inline constexpr double GLUE_LAYER_MEMBRANE_BOUND = 100.0;

// The element family of the interface layer. Thread-safety: immutable; facets may run concurrently on distinct ranges.
class GlueLayerElement final : public ElementFamily
{
public:
    [[nodiscard]] std::string_view card() const noexcept override;
    [[nodiscard]] FacetSet facets() const noexcept override { return {Facet::Stiffness, Facet::Derivatives}; }
    [[nodiscard]] bool isThermallyInert() const noexcept override { return true; }
    [[nodiscard]] bool isDifferentiallyInert() const noexcept override { return true; }
    // An element between two shells of the mixed hybrid formulation couples a few hundred unknowns.
    [[nodiscard]] std::size_t elementsPerAssemblyPiece() const noexcept override { return 32; }
    void check(const ElementBatchView& view, base::DiagnosticSink& sink) const override;
    void computeStiffness(const ElementBatchView& view, ElementRange range, ElementMatrixBlock& block) const override;
    [[nodiscard]] FieldUse designFieldUse(const DesignedField& field) const override;
    // The stiffness of the element of a row with its first face read in the snapshot of one view and its second face in
    // that of the other, two designs of one model: the derivative with respect to a field of one of the two elements
    // joined, the other left as it is (design/aids/SensitivityMap).
    static void computeStiffnessBetween(const ElementBatchView& firstSide, const ElementBatchView& secondSide,
                                        std::int64_t row, ElementMatrixBlock& block);
};

} // namespace oos::elements
