#pragma once

// The plane elements: plane stress (PlaneStressTria3, PlaneStressQuad4, PlaneStressTria6, PlaneStressQuad8) and plane
// strain (PlaneStrainTria3, PlaneStrainQuad4, PlaneStrainTria6, PlaneStrainQuad8), each with a PlaneProp:
//
//   | PlaneStressQuad4 | EID | PID | G1 | G2 | G3 | G4 | THETA | ... | TFLAG | T1 | T2 | T3 | T4 |
//   | PlaneStrainQuad8 | EID | PID | G1 | ... | G8 | THETA |
//   | PlaneProp | PID | MID | T | NSM |
//
// The corners first in the order of the card, then the mid-side nodes (G4 on G1-G2, G5 on G2-G3, G6 on G3-G1 for a
// six-node triangle; G5 on G1-G2 ... G8 on G4-G1 for an eight-node quadrilateral). Formulation: PlaneKernel.hpp and
// docs/plane-elements.md.
//
// Geometry: the grid points of an element lie in the X-Z or the X-Y plane of the basic system (any constant Y or Z),
// as the input format allows; the element stiffens the two translations of that plane and nothing else (the
// automatic constraint of singular DOFs holds the others). Its first axis is X, its second Z or Y.
//
// Section: the IsoMat of the PlaneProp (E, NU, RHO). The thickness: PlaneProp T; on a PlaneStressTria3 or a
// PlaneStressQuad4 the corner thicknesses T1-T4 of the card replace it (TFLAG 0: the values; TFLAG 1: factors of T),
// a blank one taking T. A plane strain element without T takes a unit thickness (the depth of the slice).
//
// Recovery (the stresses and the strains, no forces): at the centre (grid point 0) and at the corners (their IDs),
// but the PlaneStressTria3 and PlaneStrainTria3 at the centre only. Columns: the normal components along X, Y and Z of
// the basic system (one of them the normal to the plane: σ_n = 0 in plane stress, ν (σ_a + σ_b) in plane strain;
// ε_n = −ν/(1 − ν) (ε_a + ε_b) in plane stress, 0 in plane strain), the in-plane shear (τ, and the engineering shear
// strain γ) and the von Mises value of the state.
//
// Facets: stiffness, mass (consistent, or the HRZ diagonal; NSM of the PlaneProp and of the NonStructMass cards),
// recovery, thermal loads, derivatives (differenced). Not yet: pressures on the edges, differential stiffness (each
// refused with its diagnostic).
//
// Refused by check(): an unknown or repeated grid point, a PID that is not a PlaneProp, a material other than IsoMat,
// E not positive, NU outside (−1, 1) (plane stress) or (−1, ½) (plane strain), an element off the X-Z and X-Y planes,
// a zero or not positive thickness, a degenerate or distorted element (a Jacobian zero or changing sign), a THETA or
// TFLAG the element cannot use.

#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/core/IsotropicMaterial.hpp"
#include "oos/elements/core/PropertyLookup.hpp"
#include "oos/elements/planes/PlaneKernel.hpp"
#include "oos/elements/shells/ShellConnectivity.hpp"

#include <string>
#include <vector>

namespace oos::elements
{

// The element family of one plane card. Thread-safety: immutable; facets may run concurrently on distinct ranges.
class PlaneElement final : public ElementFamily
{
public:
    PlaneElement(std::string card, PlaneShape shape, PlaneState state)
        : m_card(std::move(card)), m_shape(shape), m_state(state)
    {
    }

    [[nodiscard]] std::string_view card() const noexcept override { return m_card; }
    [[nodiscard]] FacetSet facets() const noexcept override
    {
        return {Facet::Stiffness, Facet::Mass, Facet::Recovery, Facet::Derivatives};
    }
    [[nodiscard]] FieldUse designFieldUse(const DesignedField& field) const override;
    [[nodiscard]] std::vector<std::string> propertyCards() const override { return {"PlaneProp", "IsoMat"}; }

    void check(const ElementBatchView& view, base::DiagnosticSink& sink) const override;
    void computeStiffness(const ElementBatchView& view, ElementRange range, ElementMatrixBlock& block) const override;
    void computeMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                     ElementMatrixBlock& block) const override;
    [[nodiscard]] std::vector<std::string> outputColumns(ElementOutput output) const override;
    void recover(const ElementBatchView& view, ElementRange range, ElementOutput output,
                 const NodalDisplacements& displacements, ElementResultBlock& block) const override;
    // The free strains of the temperatures at the grid points (planeThermalLoads, axisymThermalLoads); element-wise
    // temperatures (PlateTemperatureLoad) are refused: these elements take those of their grid points.
    void checkThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                           base::DiagnosticSink& sink) const override;
    void computeThermalLoads(const ElementBatchView& view, ElementRange range, const ElementTemperatures& temperatures,
                             ElementVectorBlock& block) const override;
    // AxisymTractionLoad on a side, per unit area of the edge (the thickness times the length).
    void checkPressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                            base::DiagnosticSink& sink) const override;
    void computePressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                              ElementVectorBlock& block) const override;

    // Everything the facets need about one element.
    struct Data
    {
        PlaneElementData element;
        std::vector<std::int32_t> gridRows;
        std::vector<std::int32_t> gridIds;
        std::vector<base::Mat3> cdFrames;

        // The translations of the grid points (components 1-3), node by node.
        [[nodiscard]] std::vector<ElementDof> dofs() const;
        // A matrix of the in-plane DOFs carried to the translations of the displacement systems: K_CD(i, j) =
        // T_iᵀ K(i, j) T_j, T_i = [e_aᵀ; e_bᵀ] R_i (2 × 3) with R_i the displacement frame of grid point i.
        [[nodiscard]] std::vector<double> toDisplacementSystems(const PlaneMatrix& local) const;
        // The in-plane displacements q = T_i u_i of the grid points (2 N values).
        [[nodiscard]] std::vector<double> inPlaneDisplacements(const NodalDisplacements& displacements) const;
    };

private:
    struct Columns
    {
        ShellConnectivity connectivity;
        PropertyRows properties;
        IsotropicMaterialColumns materials;
        std::span<const std::int32_t> matId;
        std::span<const double> thickness, nonStructMass;
        base::ValidityView isThicknessGiven, isNonStructMassGiven;
        // The corner thicknesses of the card (PlaneStressTria3, PlaneStressQuad4): empty spans for the others.
        std::span<const std::int32_t> thicknessFlag;
        base::ValidityView isThicknessFlagGiven;
        std::vector<std::span<const double>> cornerThickness;
        std::vector<base::ValidityView> isCornerThicknessGiven;
        std::span<const double> materialAngle;
        base::ValidityView isMaterialAngleGiven;

        Columns(const ElementBatchView& view, std::size_t cornerCount);
    };

    [[nodiscard]] Resolution<Data> resolve(const ElementBatchView& view, const Columns& columns,
                                           std::int64_t row) const;
    [[nodiscard]] Columns columnsOf(const ElementBatchView& view) const
    {
        return Columns(view, planeCornerCount(m_shape));
    }

    std::string m_card;
    PlaneShape m_shape;
    PlaneState m_state;
};

} // namespace oos::elements
