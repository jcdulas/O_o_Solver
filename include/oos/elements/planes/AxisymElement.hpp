#pragma once

// The axisymmetric solids under loads symmetric about their axis: AxisymTria6InlineMat (its material on the card) and
// AxisymQuad4, AxisymQuad8 (a SolidProp):
//
//   | AxisymTria6InlineMat | EID | MID | G1 | G2 | G3 | G4 | G5 | G6 | THETA |
//   | AxisymQuad4 | EID | PID | G1 | G2 | G3 | G4 | THETA |
//   | AxisymQuad8 | EID | PID | G1 | ... | G8 | THETA |
//
// The AxisymTria6InlineMat has its corners at G1, G3 and G5 and the grid points at the middle of its sides at G2, G4
// and G6, all of them or none (a three-node triangle then); the quadrilaterals have their corners first. Formulation:
// AxisymKernel.hpp and docs/axisymmetric-elements.md.
//
// Geometry: the grid points lie in the X-Z plane (Z the axis) or the X-Y plane (Y the axis) of the basic system, at a
// radius X ≥ 0. The element stiffens the radial and the axial translations; a force at a grid point is the force on
// the whole circle of its radius.
//
// Section: the IsoMat of the card or of the SolidProp (E, NU, RHO).
//
// Recovery (the stresses and the strains, no forces): at the centre (grid point 0) and at the corners (their IDs).
// Columns: radial, azimuthal (hoop), axial, the shear of the r-z plane, the principal value of largest magnitude, the
// largest shear and the von Mises value.
//
// Facets: stiffness, mass (consistent, or the HRZ diagonal), recovery, derivatives (differenced). Not yet: thermal
// loads, pressures, differential stiffness (each refused with its diagnostic).
//
// Refused by check(): an unknown or repeated grid point, some of the mid-side nodes of an AxisymTria6InlineMat and not
// all, a material other than IsoMat, a PID that is not a SolidProp, E not positive, NU outside (−1, ½), an element off
// the X-Z and X-Y planes, a grid point at a negative radius, a degenerate or distorted element, a material angle.

#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/core/IsotropicMaterial.hpp"
#include "oos/elements/core/PropertyLookup.hpp"
#include "oos/elements/planes/AxisymKernel.hpp"
#include "oos/elements/shells/ShellConnectivity.hpp"

#include <optional>
#include <string>
#include <vector>

namespace oos::elements
{

// The element family of one axisymmetric card. Thread-safety: immutable; facets may run concurrently on distinct
// ranges.
class AxisymElement final : public ElementFamily
{
public:
    // `shape` the shape of the card with all its grid points (Tria6, Quad4, Quad8); `hasProperty` false for the
    // AxisymTria6InlineMat, whose material is on the card.
    AxisymElement(std::string card, PlaneShape shape, bool hasProperty)
        : m_card(std::move(card)), m_shape(shape), m_hasProperty(hasProperty)
    {
    }

    [[nodiscard]] std::string_view card() const noexcept override { return m_card; }
    [[nodiscard]] FacetSet facets() const noexcept override
    {
        return {Facet::Stiffness, Facet::Mass, Facet::Recovery, Facet::Derivatives};
    }
    [[nodiscard]] std::vector<std::string> propertyCards() const override
    {
        if (m_hasProperty)
            return {"SolidProp", "IsoMat"};
        return {"IsoMat"};
    }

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
    // AxisymTractionLoad: a traction on a side of the element, named by its two corners (axisymTractionLoads). Other
    // pressures have no face here.
    void checkPressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                            base::DiagnosticSink& sink) const override;
    void computePressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                              ElementVectorBlock& block) const override;

    // Everything the facets need about one element: the grid points in the order of the shape (the corners first).
    struct Data
    {
        AxisymElementData element;
        std::vector<std::int32_t> gridRows;
        std::vector<std::int32_t> gridIds;
        std::vector<base::Mat3> cdFrames;
    };

private:
    struct Columns
    {
        ShellConnectivity connectivity;
        std::optional<PropertyRows> properties;
        IsotropicMaterialColumns materials;
        std::span<const std::int32_t> matId; // of the SolidProp, or of the card
        std::span<const double> materialAngle;
        base::ValidityView isMaterialAngleGiven;

        Columns(const ElementBatchView& view, bool hasProperty);
    };

    [[nodiscard]] Resolution<Data> resolve(const ElementBatchView& view, const Columns& columns,
                                           std::int64_t row) const;

    std::string m_card;
    PlaneShape m_shape;
    bool m_hasProperty;
};

} // namespace oos::elements
