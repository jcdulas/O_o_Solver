#pragma once

#include "oos/elements/core/ElementFamily.hpp"
#include "oos/elements/shells/HigherOrderGeometry.hpp"
#include "oos/elements/shells/MindlinShell.hpp"
#include "oos/elements/shells/ShellConnectivity.hpp"
#include "oos/elements/shells/ShellDirectors.hpp"
#include "oos/elements/shells/ShellNodeFrames.hpp"
#include "oos/elements/shells/ShellRecovery.hpp"
#include "oos/elements/shells/ShellSection.hpp"

#include <array>
#include <cstdint>
#include <optional>
#include <span>

namespace oos::elements
{

// The facets shared by the higher-order shells ShellQuad8 and ShellTria6, on MindlinShell:
//
//   | ShellQuad8 | EID | PID | G1 | G2 | G3 | G4 | G5 | G6 | G7 | G8 | T1 | T2 | T3 | T4 | THETA or MCID | ZOFFS | TFLAG
//   | | ShellTria6 | EID | PID | G1 | G2 | G3 | G4 | G5 | G6 | THETA or MCID | ZOFFS | T1 | T2 | T3 | TFLAG |
//
// The element frame is that of the corners: z along the cross product of the diagonals of a ShellQuad8 (the normal of
// the corners of a ShellTria6), x along the edge G1→G2 projected on the plane normal to z, the origin at the mean of
// the corners. The material axis, the x axis of the results, ZOFFS, the corner thicknesses and the sections are as for
// the ShellQuad4 and the ShellTria3 (the material angle measured from G1→G2 in the element plane, or the MCID x axis
// projected on it, not along the lines of constant ξ of the element: a design choice of this project).
//
// Flat and curved elements: an element whose nodes are all within HIGHER_ORDER_SHELL_FLATNESS of its size from the
// mean plane of its corners is flat, its nodes projected on that plane (HigherOrderGeometry); any other is curved,
// MindlinShell then the degenerated shell of its nodes as given. The director of each node is the normal its grid
// point shares with the other ShellQuad4, ShellTria3, ShellQuad8 and ShellTria6 of its smooth group there, or is given
// by a ShellNormal card (ShellDirectors: the mean of their own normals within PARAM ShellNormalAngle, separate across
// a fold, a T-junction or a stiffener), or the element's own normal (that of its isoparametric surface, n on a flat
// element) where it is alone in its group or where the group's normals agree to round-off: a flat mesh is then the
// Mindlin plate of the shape. The stresses, strains and forces of a
// place are in its tangent frame: e3 the normal of the surface there, e1 the element x axis projected on the tangent
// plane, e2 = e3 × e1 (the element frame on a flat element); the material axis is at the material angle from e1. ZOFFS
// moves each node along its director (u_ref = u + θ × ZOFFS·ν_i: ShellNodeFrames::buildWithNodeOffsets), and the
// reference surface with it (X_i + ZOFFS·ν_i), unless every director is n (ShellNodeFrames::build).
//
// The rotation about a node's director is held by the drilling term of the element (MindlinShell), c_d = 1e-6 × PARAM
// ShellDrillingStiffness (ShellDirectors), as for the ShellQuad4 and the ShellTria3: a stabilisation, so that an
// inertia or a moment about the normal put on one grid point of a shell is held by it alone (a modal analysis points
// out the PointMassInertia in that case: solutions::AnalysisModel). With ShellDrillingStiffness zero or negative, or
// a section without MID1 or without MID2, that rotation has no stiffness where the elements of a grid point share one
// director (a flat mesh, a smooth curved mesh), and the automatic constraint of singular DOFs (AutoSingularityConstr)
// removes it, along a component axis or, when the director is skewed in the displacement system, by constraining the
// component best aligned with it (assembly::GridPointSingularities; exact, the direction having no stiffness). Where
// elements of different directions meet (a fold, a stiffener), each holds the others' rotation by its bending.
//
// An edge node the card leaves blank is absent: the element places it at the middle of its edge and ties its local DOFs
// (in the element frame, on the reference surface) to the mean of those of the two corners of the edge,
// q_m = ½(q_a + q_b). The edge is then straight and the displacement linear along it: the element of a variable number
// of nodes (Bathe, Finite Element Procedures, 1996, §5.3: the shape function of the missing node dropped, the corner
// functions no longer corrected for it), which the substitution gives exactly. Its matrices, loads and recovery are
// those of the element of every node reduced to the grid points it has, K' = Pᵀ K P and f' = Pᵀ f, P the map from their
// DOFs to the local DOFs of every node; its lumped mass is the HRZ lumping of the reduced consistent mass.
//
// Not supported (refused with a diagnostic): a map whose Jacobian on the element plane is not positive (an edge node
// far from the middle third of its edge, or a surface folding over the plane of its corners), a curved element whose
// surface normal turns by more than 45° from the element normal (HIGHER_ORDER_SHELL_MIN_NORMAL_COSINE: one quadratic
// element cannot follow so curved a surface), and everything the ShellQuad4 refuses.

// The columns of a ShellQuad8 or ShellTria6 batch, read once per facet call.
struct HigherOrderShellColumns
{
    ShellConnectivity connectivity;
    ShellSectionColumns sections;
    std::span<const double> theta;
    std::span<const std::int32_t> matFrameId;
    std::span<const double> offset;
    std::span<const std::int32_t> thicknessFlag;
    base::FixedListView<double> cornerThickness;
    const ShellDirectors* directors; // the normals shared at the grid points of the snapshot, the drilling factor

    explicit HigherOrderShellColumns(const ElementBatchView& view);
};

// Everything the facets need about one element.
template <typename Shape>
struct HigherOrderShellData
{
    static constexpr std::size_t N = Shape::NODES;
    static constexpr std::size_t C = Shape::CORNERS;

    base::Mat3 axes = base::Mat3::identity(); // columns x, y, n of the element frame in basic
    bool isCurved = false;
    // The nodes on the reference surface (moved by ZOFFS along their directors on a curved element), in the element
    // frame from its origin; z = 0 on a flat element.
    std::array<base::Vec3, N> position{};
    // The nodes at their grid points: `position` without the offset. The pressure loads act there unless ModelParams
    // OffsetDefinition puts them on the offset. The free dilatation is the homothety of `position`, the reference
    // surface itself, which the rigid arms of the offset carry: a free shell with an offset expands without stress.
    std::array<base::Vec3, N> gridPosition{};
    std::array<base::Vec3, N> director{}; // unit, in the element frame; n on a flat element
    ShellSection section;                 // in the element frame
    std::array<double, C> thickness{};
    std::array<std::int32_t, N> gridIds{}; // 0 for an absent edge node
    std::array<bool, N> isPresent{};       // false for an absent edge node, tied to the corners of its edge
    ShellNodeFrames<N> frames;             // those of the absent nodes are not used
    double materialAngle = 0.0;
    double drillingFactor = 0.0; // c_d of the model (ShellDirectors)
    // The element on the middle surface of its section, kept when a laminate is off its reference surface (its
    // bottomOffset): its nodes and frames at the offset plus ShellSection::middleOffset. The mass is formed there, and
    // the membrane forces of a preload turn its translations (as EdgeShearShellFamily::Data::atMiddle).
    struct Placement
    {
        std::array<base::Vec3, N> position{};
        ShellNodeFrames<N> frames;
    };
    std::optional<Placement> atMiddle;

    // The element placed on the middle surface of its section (itself when that is its reference surface).
    [[nodiscard]] HigherOrderShellData atMiddleSurface() const
    {
        HigherOrderShellData placed = *this;
        if (atMiddle)
        {
            placed.position = atMiddle->position;
            placed.frames = atMiddle->frames;
            placed.atMiddle.reset();
        }
        return placed;
    }

    [[nodiscard]] MindlinShell<Shape> shell() const
    {
        return MindlinShell<Shape>(position, director, section, thickness, drillingFactor);
    }
    // The shell of the mass and of the pressure loads (`isOnOffset`: taken on the offset).
    [[nodiscard]] MindlinShell<Shape> shellOfLoads(bool isOnOffset) const
    {
        return MindlinShell<Shape>(isOnOffset ? position : gridPosition, director, section, thickness, drillingFactor);
    }
};

template <typename Shape>
[[nodiscard]] Resolution<HigherOrderShellData<Shape>> resolveHigherOrderShell(const ElementBatchView& view,
                                                                              const HigherOrderShellColumns& columns,
                                                                              std::int64_t row);

// The facet loops (each as its ElementFamily facet).
template <typename Shape>
void checkHigherOrderShells(const ElementBatchView& view, base::DiagnosticSink& sink);
template <typename Shape>
void appendHigherOrderShellStiffness(const ElementBatchView& view, ElementRange range, ElementMatrixBlock& block);
template <typename Shape>
void appendHigherOrderShellMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                                ElementMatrixBlock& block);
// The energy of the drilling term of each element of the range (MindlinShell::drillingEnergy), one value per row.
template <typename Shape>
void higherOrderShellStabilisationEnergies(const ElementBatchView& view, ElementRange range,
                                           const NodalDisplacements& displacements, std::span<double> energies);
template <typename Shape>
void appendHigherOrderShellPressures(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                     ElementVectorBlock& block);
template <typename Shape>
void checkHigherOrderShellThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                                       base::DiagnosticSink& sink);
template <typename Shape>
void appendHigherOrderShellThermalLoads(const ElementBatchView& view, ElementRange range,
                                        const ElementTemperatures& temperatures, ElementVectorBlock& block);
template <typename Shape>
void appendHigherOrderShellDifferential(const ElementBatchView& view, ElementRange range,
                                        const NodalDisplacements& preload, ElementMatrixBlock& block);
template <typename Shape>
void recoverHigherOrderShells(const ElementBatchView& view, ElementRange range, ElementOutput output,
                              const NodalDisplacements& displacements, ElementResultBlock& block);
// The rows of several element and layer outputs from one resolution and one shell per element (recoverOutputs).
template <typename Shape>
void recoverHigherOrderShellOutputs(const ElementBatchView& view, ElementRange range,
                                    std::span<const RecoveryOutput> outputs, const NodalDisplacements& displacements,
                                    std::span<ElementResultBlock> blocks);
// The axes of the rows of each element at its centre then at its corners, in the basic system
// (ElementFamily::recoverRowAxes): the tangent frame of each place.
template <typename Shape>
void higherOrderShellRowAxes(const ElementBatchView& view, ElementRange range, std::vector<ElementRowAxes>& axes);
template <typename Shape>
void recoverHigherOrderShellLayers(const ElementBatchView& view, ElementRange range, LayerOutput output,
                                   const NodalDisplacements& displacements, ElementResultBlock& block);
// The recovery slopes of several element and layer outputs of the element of batch row `row`
// (ElementFamily::recoverySlopesOfOutputs): the shell built once, its place states at the unit local
// displacements (shellRecoverySlopesOfOutputs), as the ShellQuad4's.
template <typename Shape>
void higherOrderShellSlopes(const ElementBatchView& view, std::int64_t row, std::span<const RecoveryOutput> outputs,
                            std::span<RecoverySlopes> slopes);
// The closed forms in an AnisoMat2D stiffness term of the ShellProp (ShellSectionRate): dK
// (MindlinShell::stiffnessSectionRate), dK_d at a fixed preload (the differential stiffness of the centre's membrane
// resultants' rate) and the rows' rates at fixed displacements (placeStateSectionRates, appendShellRowRates); false
// for another field, a section whose rate shellSectionRate does not give, or a temperature change of the preload or
// state (its thermal resultants move with G1).
template <typename Shape>
[[nodiscard]] bool higherOrderShellStiffnessRate(const ElementBatchView& view, std::int64_t row,
                                                 const DesignedField& field, ElementMatrixBlock& block);
template <typename Shape>
[[nodiscard]] bool higherOrderShellDifferentialRate(const ElementBatchView& view, std::int64_t row,
                                                    const DesignedField& field, const NodalDisplacements& preload,
                                                    ElementMatrixBlock& block);
template <typename Shape>
[[nodiscard]] bool higherOrderShellRecoveryRates(const ElementBatchView& view, std::int64_t row,
                                                 const DesignedField& field, ElementOutput output,
                                                 const NodalDisplacements& displacements, ElementResultBlock& rates);
// And in a ply thickness of a CompProp or CompPropGlobal: the same, from the rates of the section's products
// (LaminateSectionRate::ofProducts; refused with a direction rigid in transverse shear), the forces only, and the ply
// rows' rates (appendLaminateRowRates).
template <typename Shape>
[[nodiscard]] bool higherOrderShellLayerRates(const ElementBatchView& view, std::int64_t row,
                                              const DesignedField& field, LayerOutput output,
                                              const NodalDisplacements& displacements, ElementResultBlock& rates);
// The failure index rows, or the strength ratio rows (`output`), of the blocks from the ply states
// (completeLaminateFailureRows), each element resolved once.
template <typename Shape>
void completeHigherOrderShellFailureRows(const ElementBatchView& view, LayerOutput output,
                                         std::span<const ElementResultBlock> sources,
                                         std::span<ElementResultBlock> blocks);

} // namespace oos::elements
