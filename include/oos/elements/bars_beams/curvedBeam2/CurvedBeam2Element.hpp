#pragma once

// CurvedBeam2 — the curved beam, a circular arc between two grid points (CurvedBeam2, CurvedBeamProp of the section
// form):
//
//   | CurvedBeam2    | EID | PID | GA  | GB  | X1/G0 | X2 | X3 | GEOM |
//   | CurvedBeamProp | PID | MID | A   | I1  | I2    | J  | RB | THETAB |
//   |                | C1  | C2  | D1  | D2  | E1    | E2 | F1 | F2 |
//   |                | K1  | K2  | NSM | RC  | ZC    | DELTAN |
//
// The arc and its formulation: CurvedBeam2Arc.hpp and docs/curved-beam.md. The orientation vector is X1-X3 in the
// displacement system of GA, or from GA to G0.
//
// Recovery (the layouts of the O_o_Model data contract), at the two ends A and B (their grid points): the forces
// bendingMoment1 (in the plane of the arc), bendingMoment2, shear1 (radial), shear2 (normal), axial, torque; the
// stresses of the points C, D, E, F, their largest and smallest, the margins of safety in tension and compression
// (ST, SC of the IsoMat) and a first column `angle`, 0; the strains the same divided by E, with the margins of the
// stresses.
//
// Facets: stiffness, mass (lumped: half the mass of the arc at the translations of each end, the coupled mass the same:
// a design choice of this project), recovery, derivatives (differenced). Not yet: thermal loads, line loads,
// differential stiffness (each refused with its diagnostic).
//
// Refused by check(): an unknown grid point, A and B the same, a PID that is not a CurvedBeamProp, the pipe form of the
// property (FSI: the flexibility factors of elbows), RC or ZC not zero (offsets of the centroid), A, I1, I2, J, E or G
// not positive, a material other than IsoMat, a GEOM not 1 to 4, an orientation vector that gives no plane or no
// centre, GEOM 3 without RB or with RB below half the chord, GEOM 4 without THETAB or with THETAB outside (0, 360).

#include "oos/elements/bars_beams/curvedBeam2/CurvedBeam2Arc.hpp"
#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/core/IsotropicMaterial.hpp"
#include "oos/elements/core/PropertyLookup.hpp"

#include <string>
#include <vector>

namespace oos::elements
{

// The element family of CurvedBeam2. Thread-safety: immutable; facets may run concurrently on distinct ranges.
class CurvedBeam2Element final : public ElementFamily
{
public:
    [[nodiscard]] std::string_view card() const noexcept override { return "CurvedBeam2"; }
    [[nodiscard]] FacetSet facets() const noexcept override
    {
        return {Facet::Stiffness, Facet::Mass, Facet::Recovery, Facet::Derivatives};
    }
    [[nodiscard]] std::vector<std::string> propertyCards() const override { return {"CurvedBeamProp", "IsoMat"}; }

    void check(const ElementBatchView& view, base::DiagnosticSink& sink) const override;
    void computeStiffness(const ElementBatchView& view, ElementRange range, ElementMatrixBlock& block) const override;
    void computeMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                     ElementMatrixBlock& block) const override;
    [[nodiscard]] std::vector<std::string> outputColumns(ElementOutput output) const override;
    void recover(const ElementBatchView& view, ElementRange range, ElementOutput output,
                 const NodalDisplacements& displacements, ElementResultBlock& block) const override;

    // Everything the facets need about one element.
    struct Data
    {
        CurvedBeamArc arc;
        CurvedBeamSection section;
        std::array<std::int32_t, 2> gridRows{};
        std::array<std::int32_t, 2> gridIds{};
        std::array<base::Mat3, 2> cdFrames{};

        // The six DOFs of each grid point, A then B.
        [[nodiscard]] std::array<ElementDof, 12> dofs() const;
        // A matrix in basic (DOFs u_A, θ_A, u_B, θ_B) carried to the displacement systems: Tᵀ K T, T the rotations
        // R_A, R_A, R_B, R_B from the displacement systems to basic.
        [[nodiscard]] base::MatN<12> toDisplacementSystems(const base::MatN<12>& basic) const;
        // The displacements of the two grid points in basic.
        [[nodiscard]] std::array<double, 12> basicDisplacements(const NodalDisplacements& displacements) const;
    };

private:
    struct Columns
    {
        std::span<const std::int32_t> nodeA, nodeB, orientationNode, geometryOption;
        base::FixedListView<double> orientation;
        base::ValidityView isOrientationNodeGiven, isGeometryOptionGiven;
        PropertyRows properties;
        IsotropicMaterialColumns materials;
        std::span<const std::int32_t> matId;
        std::span<const std::uint8_t> form;
        base::FixedListView<double> sectionValues, stressPoints, shearFactor;
        std::span<const double> neutralAxisOffset, bendRadius, arcAngle, nonStructMass, centroidRadialOffset, centerZ;
        base::ValidityView isNeutralAxisOffsetGiven, isBendRadiusGiven, isArcAngleGiven, isNonStructMassGiven,
            isCentroidRadialOffsetGiven, isCenterZGiven;

        explicit Columns(const ElementBatchView& view);
    };

    [[nodiscard]] static Resolution<Data> resolve(const ElementBatchView& view, const Columns& columns,
                                                  std::int64_t row);
};

} // namespace oos::elements
