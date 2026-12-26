#pragma once

#include "oos/assembly/constraints/FastenerConstraints.hpp"
#include "oos/assembly/constraints/GlueBoundaryRows.hpp"
#include "oos/assembly/constraints/GluedContactPairs.hpp"
#include "oos/assembly/constraints/MpcEquations.hpp"
#include "oos/assembly/constraints/RigidElementEquations.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/input/tables/RigidTable.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace oos::assembly
{

// The other constraints of the subcase, which a glued grid point must not meet (GlueConstraints, "points left out").
struct GlueContext
{
    const input::RigidTable* rigidElements = nullptr; // null: no rigidElementsTable
    const MpcEquations* mpc = nullptr;
    const FastenerConstraints* fasteners = nullptr;
    std::span<const base::DofIndex> spcDofs;       // the sb set of the subcase (SpcSet::sbDofs)
    std::span<const base::DofIndex> permanentDofs; // the sg set (SpcSet::sgDofs: GRID PS)
    // The element formulation with unknowns besides the grid points (null: none): a primary face of one of its
    // elements gives the translations of the tied point over the DOFs of that element.
    const elements::FormulationModel* formulation = nullptr;
    // The index of the snapshot, which keeps the rows of the edges and faces for the other sets of constraints of the
    // model (GlueBoundaryRows); null: a set apart (a perturbed model), which makes its own.
    const elements::SnapshotIndex* index = nullptr;
    base::ThreadPool* pool = nullptr; // the search and the rows, the same bits for any number of threads; null: one
};

// What the glue did with one glued pair: its tolerances, the grid points it ties and those it does not.
struct GluedPairReport
{
    GluedPair pair;
    double typicalElementSize = 0.0;      // the mean edge length of the primary faces
    double positionTolerance = 0.0;       // ERROR when given, else the default tolerance
    double inPlaneTolerance = 0.0;        // the default tolerance, DEFAULT_TOLERANCE_FRACTION of the typical size
    std::int64_t candidatePointCount = 0; // the secondary grid points of contactNodePairs
    std::int64_t primaryFaceCount = 0;    // the primary faces of contactNodePairs
    std::int64_t tiedPointCount = 0;
    std::int64_t rotationTiedPointCount = 0; // of them, those whose rotations are tied too (IGLUE 3, 4 on a shell)
    std::int64_t outsidePointCount = 0;      // no face within the tolerances: not tied
    std::int64_t leftOutPointCount = 0; // already dependent or held, glued twice, a loop of glue
    std::int64_t faceCornerCount = 0;   // the distinct face corners the tied points depend on (the mesh ratio)
    // The mean distance from a grid point to the nearest one of the same element: over the tied points, among the
    // points of the glued surface, and over the points of the primary faces. 0: not measured (no two tied points of
    // one element).
    double secondarySpacing = 0.0;
    double primarySpacing = 0.0;
    // With an element formulation that has unknowns along its edges and over its faces: the edges of the glued
    // surface (between two of its grid points that lie on a face) tied along their length, the faces of solids tied
    // over their extent, the edges tied by their rotation too, and the edges and faces left to their own unknowns
    // (a point of theirs is off the primary faces).
    std::int64_t tiedEdgeCount = 0;
    std::int64_t tiedFaceCount = 0; // the faces of solids and the interiors of shells tied over their extent
    std::int64_t rotationTiedEdgeCount = 0;
    std::int64_t freeBoundaryCount = 0;
};

// The glue equations of the glued contact of a subcase: the node-to-surface tie of the open-source solver CalculiX
// (G. Dhondt, CalculiX CrunchiX User's Manual, version 2.21, 2023, section 7.132 *TIE, "tied contact"), eliminated
// exactly as the MPCs and the rigid elements are (the dependent DOFs into the m set through Gm: no penalty, no stiff
// spring). For each glued pair of bodies (GluedContactPairs; the secondary body is the slave surface, the primary body
// the master surface):
//
// - The surfaces. O_o_Model's contactNodePairs, taken with the reader's own rule (rule="components"), gives the
//   grid points of the secondary surface near the primary surface and, for each, a face of the primary surface near
//   it. The glue reads those rows as the two surfaces near each other: the candidate points are the distinct grid
//   points of the rows searched from the secondary body, the primary faces the distinct faces of those rows (the rows
//   of the search from the primary body are not read: the tie is one way, slave to master). Nothing else of the rows
//   is read (not their choice of face, projection, local coordinates nor gap): the projection is made here.
// - The search (GlueSearch): every candidate point is projected on the primary faces near it; it is tied to the face
//   whose nearest point is nearest, when its orthogonal distance to that face is at most the position tolerance and
//   its projection lies within the face or no farther outside, parallel to the face, than the default tolerance (the
//   manual's rule). The orthogonal distance is that between the surfaces of the shells on either side: their
//   thicknesses, their offsets and those of their laminates counted (GlueSearch.hpp). A point no face takes is not tied
//   ("glue-points-outside-tolerance").
// - A design. On an overlay of the model (a design point, a side of a sensitivity) the search reads the thicknesses and
//   the offsets of the model given (input::ModelSnapshot::contactModel), as the interface layer finds its faces once:
//   each point stays tied to its face when the design thins a sheet, whose grid points do not move and whose skin
//   leaves the other one, and none is added when it thickens one. The arms of the tie are those of the shells as they
//   are now.
// - The tolerances. The default tolerance is DEFAULT_TOLERANCE_FRACTION (2.5 %, the manual's default) of the typical
//   element size, which the manual does not define further: here the mean length of the corner-to-corner edges of the
//   pair's primary faces (this project's choice). The position tolerance is the pair's ERROR when the deck gives one
//   (the distance within which the format pairs a grid point with a face of the other body, read here as the tie's
//   POSITION TOLERANCE: this project's choice), else the default tolerance.
// - The tie on the face of a solid: u_s = R_sᵀ·Σ_i N_i(ξ, η)·R_i·u_i on the translations (components 1 2 3), N_i the
//   shape functions of the face (faceShapeFunctions: linear or quadratic, quadrilateral or triangular) at the tied
//   point, R the rotation from the displacement system CD of a grid point to the basic system. Σ N_i = 1, so a rigid
//   translation gives no tie force; a rigid rotation gives none where the point lies on its face (a point kept off
//   the face of a solid by a gap feels the rotation times the gap, as with the manual's ADJUST=NO: a solid has no
//   rotation to carry the point with).
// - The tie on the face of a shell: the point follows the normal fibre of the shell at the tied point, as the
//   kinematics of the shell elements give it (docs/shell-quad4-formulation.md, section 3: a point at the distance z
//   from the reference surface moves by u + z·θ × n, the rotation about the normal being that of the sheet in its
//   plane, section 8). With P the tied point of the face, n its normal there and d the vector from P to the
//   secondary point,
//       θ_P = (I − n·nᵀ)·Σ_i N_i·R_i·θ_i + n·ω,      ω = ½·n·(∇ × u) = Σ_i ½·(n × ∇N_i)·R_i·u_i,
//       u_s = R_sᵀ·(Σ_i N_i·R_i·u_i + θ_P × d).
//   The rotation of the grid points is read about the axes of the plane of the face only (about the normal it is not
//   a motion of the shell: its stiffness is the drilling stabilisation), and ∇N_i is the gradient of N_i on the face
//   (faceShapeDerivatives and the tangents of the face). A rigid motion of the shell gives no tie force, whatever the
//   gap: two sheets glued face to face have their mid-surfaces half the sum of their thicknesses apart. This is the
//   tie of every glue option. The faces of the shells are those of the elements of the shell cards
//   (input::PIERCED_SHELL_CARDS) that contactNodePairs names as the element of the face.
// - An offset shell glued on a shell: its grid points are off its material, and the point tied
//   is that of its middle surface, on its own fibre. With o the way from the grid point to that surface,
//       u_s = R_sᵀ·(u_P + θ_P × (d + o) − (R_s·θ_s) × o):
//   the joint is the one the shell has without an offset, wherever its grid points are. Tied by its grid points, it
//   slips by (θ_s − θ_P) × o, the difference of the rotations of the two sheets times the offset. A point whose
//   rotations another relation makes dependent is tied by itself: it slips, and the pair is warned when the point is
//   farther from the glued surface than the middle of its shell ("glue-offset-secondary"). IGLUE 3 and 4, which tie
//   the rotations, have no such slip. The shells of a formulation with unknowns besides the grid points do not read
//   their rotations: θ_s is then the rotation of their own fibre (FormulationModel::fibreRotationAt), whatever IGLUE;
//   on the face of a solid too, u_s = R_sᵀ·(u(P) + θ_s × (S − P)), S the grid point: the shell stands half its
//   thickness off that face.
// - The rotations. IGLUE 1 and 2 tie the translations of the secondary grid point: its rotations are left free (its
//   own shells hold them), a shell edge tied along one line is a hinge about that line, and a moment passes only
//   through tie forces at points apart (an overlap of two rows of tied points or more). IGLUE 3 and 4 ask for a glue
//   of the shell rotations too: on the face of a shell the rotations of the secondary grid point that are free are
//   tied as well, θ_s = R_sᵀ·θ_P, so that a single line of glued points carries a moment (a strip glued end to end,
//   a web glued on a skin: wasm/test/validation/glue.test.mjs). On the face of a solid, which has no rotation, they
//   get the translations and a warning ("glue-rotations-not-tied").
// - A face of an element of a formulation with unknowns besides its grid points (GlueContext::formulation) gives
//   the motion of that element at the point the shape functions place on it, over its DOFs
//   (FormulationModel::facePointMotion, docs/mixed-hybrid-formulation-spec.md section 5.10): u_s = R_sᵀ·(u(P) +
//   θ(P) × d) for a shell (its own rotation field, d from the point of its surface), u_s = R_sᵀ·u(P) for a solid.
//   The rotations of the secondary grid point are neither tied nor read there (the elements of such a formulation do
//   not read them). A term of these rows, and of those of the edges and faces below, under
//   ROUND_OFF_SHARE of the largest of its row is dropped: most are the rounding errors of sums whose exact value is
//   zero, and none weighs more than that share in its relation (GlueConstraints.cpp;
//   docs/mixed-hybrid-formulation-spec.md section 5.10).
// - The edges and faces of such a formulation. Its elements have unknowns along their edges and over their faces,
//   which the grid points do not hold: an edge or the interior of a shell, or an edge or a face of the skin of
//   solids, whose grid
//   points are grid points of the glued surface that lie on a face (tied, or left to a support or to another
//   relation that holds their translations) is tied over its extent. Each of its unknowns is a function of the
//   motion of its points (FormulationModel::boundaryTraces: points of the edge or face, the weights of each
//   unknown on the motion there, and what the grid points and the edges of a face of solids carry, taken out); it
//   is made that function of the motion of the face under it, every point projected on the primary faces as a grid
//   point is:
//       q = Σ_g w_g·(u(P_g) + θ(P_g) × d_g) + terms   for a displacement unknown,
//       q = Σ_g w_g·θ(P_g)                           for the rotation of an edge of shells about itself (IGLUE 3
//                                                    and 4, on the face of a shell),
//   P_g the point of the face under the point g and d_g the arm between them; under an offset shell, or a shell on a
//   solid, the points move with their own fibre as the grid points above do (BoundaryTrace::fibres). An edge or a face
//   one of whose points no face takes keeps its own unknowns, as does an unknown a support holds. These rows are not
//   rows of this glue for RigidElimination: they are relations of the formulation, as the edges that follow a support
//   are (boundaryRowCount; FormulationConstraints takes them). With them a single line of tied grid points of shells
//   carries a moment under IGLUE 3 and 4: the rotation of the edges along the line is that of the face.
// - The translation tie of the manual, for solids: it ties the displacements of three-dimensional elements only,
//   shells and beams being expanded into them (section 7.132, first paragraph), and "the connection between 3D
//   elements and all other elements (1D or 2D) is always hinged" (section 6.2.11). The tie of a shell above is this
//   project's: a shell is not expanded here, and its normal fibre carries what the expanded solid would.
// - The finer surface is the secondary one. The glue holds the primary surface through the grid points of the
//   secondary one only (its edges and faces too with such a formulation): between points far apart, a primary surface
//   of smaller elements gives way, and the more it is refined the more it does. Two plates of two plies each, glued
//   face to face over their whole extent, lose this share of the first frequency of the plates glued cell on cell, by
//   the ratio of the size of the secondary cells to that of the primary ones: 1 to 2 % up to 1.7, 4 to 17 % at 2, 6
//   to 26 % at 3; with the two bodies exchanged, 0 to 3 %. A stack of three plates loses more, up to 36 and 48 %. A
//   pair whose ratio is above COARSE_SECONDARY_RATIO is warned ("glue-coarse-secondary").
// - The grid points are not moved. The manual moves a tied slave node onto the master surface by default
//   (ADJUST=YES), but the model snapshot and its geometry are shared and immutable here, so the tie is that of
//   ADJUST=NO; a pair whose tied points lie off the faces of solids is reported with the largest distance kept
//   ("glue-gap-kept"; on the face of a shell the gap is followed, and counted in the report of the pair). IGLUE 1
//   or 3 (move) and 2 or 4 (keep) make no difference. Every tied point is within the position tolerance of its
//   face.
// - JGLUE (permanent in a linear analysis), ICOORD, ISEARCH and EulerMeshBias change nothing.
//
// Conflicts, after the manual's rule that a slave node is no dependent node of another constraint: a component of a
// secondary point that a SinglePointConstr, SinglePointConstrList or GRID PS holds is not tied (the face is never
// constrained through it); a component another relation already makes dependent (rigid element, fastener, MPC) keeps
// that relation; the other components are tied ("glue-components-left"). A point none of whose translations is free is
// left out ("glue-points-left-out"); a grid point of the primary surface itself (shared by the bodies) has nothing to
// tie. A point another pair already ties keeps the first tie (pairs in the order of contactPairsTable, points by
// increasing ID; "glue-point-twice"), and an equation that would close a loop of glue equations is left out
// ("glue-dependency-cycle"); chains of glue, rigid elements and MPCs are resolved by composition in RigidElimination,
// whose own cycle check covers the mixed loops. A pair that ties one or two points only, by their translations, is
// a hinge, warned
// ("glued-pair-hinge"; the singularity processor reports the mechanism, never hidden by a stiffness). A face that
// cannot interpolate (a SlidelineSegments segment, a point the model does not define, coincident corners) is an error
// "invalid-contact-face" (the first one of each pair, with the count).
//
// With the model parameter GlueMethod = InterfaceLayer, the default in MixedHybridFormulation, the snapshot has an
// interface layer (input::GlueLayerTable), whose elements hold the pairs instead: there is then no row here, and the
// pairs are only reported (the area glued; the warning "glued-pair-ties-nothing"; the error "glue-layer-one-contact"
// for a subcase that selects another contact than the layer was made for).
//
// Every glued pair is reported by an Information diagnostic "glued-pair" (the run report and the model check list
// them). The glue forces are the MPC forces of these rows (RigidElimination::computeMpcForces).
//
// Thread-safety: immutable; concurrent reads are safe. Ownership: owns its rows (budgeted) and shares those of the
// edges and faces; the budget must outlive it.
class GlueConstraints
{
public:
    // The default tolerance of the tie as a share of the typical element size (CalculiX manual, section 7.132: "2.5% of
    // the typical element size").
    static constexpr double DEFAULT_TOLERANCE_FRACTION = 0.025;
    // The distance from a tied point to its face, relative to the typical element size, under which the point is on its
    // face (round-off of the geometry) and no gap is reported.
    static constexpr double GLUE_GAP_TOLERANCE = 1.0e-6;
    // The ratio of the spacing of the secondary grid points to that of the primary ones above which the pair is warned:
    // between the ratios measured with a small loss (1.7) and with a large one (2), "the finer surface" above.
    static constexpr double COARSE_SECONDARY_RATIO = 1.8;

    // `contactId`: the contact table the subcase selects (BCONTACT), nothing for none. Throws ContractError when the
    // contact tables lack the glue columns (requireGlueContract), MemoryBudgetError.
    GlueConstraints(const input::ModelSnapshot& snapshot, std::optional<base::EntityId> contactId,
                    base::EntityId subcase, const DofMap& dofMap, const GlueContext& context,
                    base::MemoryBudget& budget, base::DiagnosticSink& sink);

    [[nodiscard]] std::size_t rowCount() const noexcept { return m_rowCount; }
    [[nodiscard]] std::int64_t termCount() const noexcept { return m_termCount; }
    // Row i: its dependent DOF (a translation or, for a glue of the rotations, a rotation of the secondary grid
    // point), its terms on the DOFs of the face, its contact table card and ID.
    [[nodiscard]] base::DofIndex dependentDof(std::size_t i) const noexcept { return m_dependents[i]; }
    [[nodiscard]] std::span<const ConstraintTerm> row(std::size_t i) const noexcept
    {
        return {m_terms.data() + m_offsets[i], static_cast<std::size_t>(m_offsets[i + 1] - m_offsets[i])};
    }
    [[nodiscard]] ConstraintSource sourceOf(std::size_t i) const noexcept
    {
        return static_cast<ConstraintSource>(m_sources[i]);
    }
    [[nodiscard]] base::EntityId sourceIdOf(std::size_t i) const noexcept { return m_sourceIds[i]; }

    // The rows of the edges and faces of the glued surface (above, "the edges and faces of such a formulation"):
    // the unknown each makes dependent and its terms on the DOFs of the faces (and on what the unknown is taken
    // from), by increasing DOF. None without an element formulation.
    [[nodiscard]] std::size_t boundaryRowCount() const noexcept { return m_boundaryRowCount; }
    [[nodiscard]] base::DofIndex boundaryDependentDof(std::size_t i) const noexcept
    {
        return m_boundaries->dependentDof(static_cast<std::size_t>(m_boundaryRows[i]));
    }
    [[nodiscard]] std::span<const ConstraintTerm> boundaryRow(std::size_t i) const noexcept
    {
        return m_boundaries->row(static_cast<std::size_t>(m_boundaryRows[i]));
    }
    // The unknowns of every edge and face of the formulation whose grid points are grid points of a glued surface
    // that lie on a face (FormulationModel::boundaryTraces), tied by a row above or left to themselves, increasing:
    // the formulation does not make these follow their grid points (FormulationConstraints).
    [[nodiscard]] std::span<const base::DofIndex> boundaryDofs() const noexcept
    {
        return m_boundaries != nullptr ? m_boundaries->unknowns() : std::span<const base::DofIndex>();
    }

    // The glued pairs of the subcase, in the order of contactPairsTable.
    [[nodiscard]] const std::vector<GluedPairReport>& pairs() const noexcept { return m_pairs; }

private:
    // The rows of m_boundaries whose unknown is free (`states`: what the other constraints do to each DOF), counted in
    // the reports of the pairs; marks in `turnsWithFace` the grid points at the ends of the edges tied by their
    // rotation.
    void takeBoundaryRows(std::span<const std::uint8_t> states, std::span<std::uint8_t> turnsWithFace,
                          base::MemoryBudget& budget);

    std::vector<GluedPairReport> m_pairs; // bounded by the pairs of one contact table
    base::BudgetedBuffer<base::DofIndex> m_dependents;
    base::BudgetedBuffer<std::int64_t> m_offsets;
    base::BudgetedBuffer<ConstraintTerm> m_terms;
    base::BudgetedBuffer<std::uint8_t> m_sources;
    base::BudgetedBuffer<base::EntityId> m_sourceIds;
    std::size_t m_rowCount = 0;
    std::int64_t m_termCount = 0;
    std::shared_ptr<const GlueBoundaryRows> m_boundaries; // of the glued surfaces, shared; null without a formulation
    base::BudgetedBuffer<std::int64_t> m_boundaryRows;    // those taken, m_boundaryRowCount of them
    std::size_t m_boundaryRowCount = 0;
};

} // namespace oos::assembly
