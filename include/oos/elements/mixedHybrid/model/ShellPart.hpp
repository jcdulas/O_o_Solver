#pragma once

#include "oos/base/threading/ThreadPool.hpp"
#include "oos/elements/mixedHybrid/core/Matrix.hpp"
#include "oos/elements/mixedHybrid/geometry/ElementSurface.hpp"
#include "oos/elements/mixedHybrid/geometry/MeshTopology.hpp"
#include "oos/elements/mixedHybrid/geometry/ReferenceShapes.hpp"
#include "oos/elements/mixedHybrid/line/LineAnalysis.hpp"
#include "oos/elements/mixedHybrid/line/LineCore.hpp"
#include "oos/elements/mixedHybrid/line/LineKinematics.hpp"
#include "oos/elements/mixedHybrid/line/LineSection.hpp"
#include "oos/elements/mixedHybrid/shell/ShellDegreeChoice.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElement.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElementData.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElementLoads.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElementResults.hpp"
#include "oos/elements/mixedHybrid/shell/ShellReferenceElement.hpp"
#include "oos/elements/mixedHybrid/shell/ShellSection.hpp"
#include "oos/elements/mixedHybrid/shell/ShellTypes.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <atomic>
#include <mutex>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace oos::elements::mixedHybrid
{

// The shells of a model of the mixed hybrid formulation, and the line elements that lie on their edges (document 34
// of the reference, sections 2.4 to 2.6, 4, 5, 6 and 8.1; docs/mixed-hybrid-formulation-spec.md sections 3.1, 3.2,
// 4.1, 5.4 to 5.7): the reading of their surface from the mesh, their unknowns, the supports read along their edges,
// the mean rotation of the shells at a grid point, their loads, the recovery of their results and the values of an
// affine field on their unknowns. The model of the formulation holds one ShellPart; the line elements alone and the
// solids are kept elsewhere.
//
// The part numbering of the unknowns (the reference's numbering of its shells, so that a port of the rest of the
// reference's analysis follows it line by line):
//   6 g + c                 component c of grid g in the basic system: c = 0, 1, 2 the translations, 3, 4, 5 the
//                           rotations. The shells use the translations only; the lines on shell edges use the rotations
//                           (their rotation Λ at their grids). The other rotations are the integrator's (spec 5.4).
//   then the entity DOFs, entity after entity in the order of entities():
//   - one entity per edge of the shells, in the order of the topology (the shells in their order, edge k of a shell
//     from its corner k to its corner k + 1), each with 3 (k − 1) + 2 k DOFs, k the degree of the edge (edgeDegree):
//       3 l + c                 the moment l (l < k − 1) of the displacement trace along the basic axis c, against
//                               P_l(2τ − 1), τ from the lower grid of the edge (its canonical direction);
//       3 (k − 1) + l           the shear γ · t of the edge, Legendre degree l ≤ p = k − 1;
//       3 (k − 1) + k + l       the rotation about the edge, Legendre degree l ≤ p (ShellElement.hpp: â);
//   - one entity per shell, in the order of the shells: its interior displacement functions (three components each,
//     3 m + c) then its interior shear functions (3 n1i + m).
// The entities are the same in the static and in the modal analyses (the reference keeps the shell interiors in
// both). Local unknown i of a shell (ShellElement.hpp ordering) is part unknown dofs[i] of its ShellElementData, with
// the sign signs[i] (local = sign × part); those of a line on a shell edge likewise (LineData::dofs, signs).
//
// The grids are given by a dense index in increasing ID order and the shells by increasing element ID, so that the
// canonical direction of an edge (from its lower grid) and the first shell of an edge (the one whose surface gives
// the curve of the edge and the kinematics of its lines) do not depend on the order of the rows of the model.
//
// The degree of each shell (ShellPartInput::shellDegrees; not in the reference, whose shells have one degree): the
// degree of an edge is the lowest degree of its shells, and a shell of a higher degree has, on that edge, the trace
// of that lower degree (a transition element, ShellSpaces.hpp), so that the shells of an edge share its unknowns one
// for one whatever their degrees. The lines on an edge have the degree of the edge.
//
// Mid-side grid points (ShellQuad8, ShellTria6, spec 4.1; not in the reference): each mid-side grid X_m given fixes
// its edge as the parabola through the two corners and it, the conic of weight 1 whose control point is
// 2 X_m − (X_a + X_b) / 2. It replaces the curve the reading of the mesh gives that edge (Topology::bulges and
// Topology::weights: bulge X_m − (X_a + X_b) / 2, weight 1) before the surfaces of the elements are built, so that
// both elements of the edge and every later step (the fit of the inside of the patches, the edge moments of the map)
// see it. The first shell that gives one wins; another that disagrees is reported. The mid-side grid carries no
// unknown: its position is a point of the edge.
//
// What is built when: the constructor reads the mesh, builds the geometry of every shell (map, section, axes, edges
// and signs: ShellElementData without its tables) and numbers the unknowns. The tables of an element (its jets) and
// its matrices are built on demand (element(), elementWithMatrices(), lineData()): a shell of degree 4 holds about
// 0.2 MB of jets and 0.3 MB of matrices, too much to keep for every element of a large model. With
// ShellPartInput::checkElements the constructor checks every shell and line once to report the elements the
// formulation refuses (a degenerate element, an element that turns too much, a singular section), building the
// matrices of those it has room to keep (elementRefusal); elementRefusal() does the same for one element, from any
// thread.
//
// Reference: src/tdnns/analysis.rs (the shell part of Analysis::new: numbering, geometry, elements, lines on shell
// edges, supports, the loads of the shells; Analysis::fill_rotations, rotation_rows, edge_traction, resultants, state,
// corner_state, stress, transverse_shear, geometric_stiffness, line_kin, line_state, rigid_modes, geometry_report),
// src/tdnns/line.rs::shell_kin, src/tdnns/solid.rs::Context::shell_rows.
//
// Thread-safety: immutable once built; every const member function may be called from several threads at once (the
// reference elements are shared, immutable, built once). Ownership: a ShellPart owns a copy of its input.

// A grid point of the shells: its position in the basic system and its ID (for the messages).
struct ShellPartGrid
{
    SpaceVector position{};
    std::int32_t id = 0;
};

// A shell element.
struct ShellPartShell
{
    std::int32_t elementId = 0;
    // The corner grids (indices of ShellPartInput::grids) in the card's order: 3 or 4.
    ShellCorners corners;
    // The mid-side grid of edge k (from corner k to corner k + 1) of a 6- or 8-node shell, −1 where there is none.
    std::array<std::int64_t, 4> midside{-1, -1, -1, -1};
    // The section in its material axes at its reference thickness.
    Section section;
    // The thicknesses at the corner grids (three for a triangle); empty: the reference thickness of the section.
    std::optional<std::array<double, 4>> gridThicknesses;
    // The material x axis as a vector of the space (projected on the tangent plane point by point); empty: the angle
    // `theta` from the side G1-G2 of the element, about its normal.
    std::optional<SpaceVector> materialDirection;
    double theta = 0.0;
    // The offset of the section along the normal; empty: Section::offset.
    std::optional<double> offset;
    // No transverse shear flexibility (normally: the section has no H): every shear unknown of the element is held at
    // zero (supportsOf), γ = 0 exactly.
    bool kirchhoff = false;
};

// A line element on an edge of the shells (its grids, LineElement::grids, are indices of ShellPartInput::grids).
struct ShellPartLine
{
    std::int32_t elementId = 0;
    LineElement element;
    LineSection section;
};

// What the shells of a model are made of.
struct ShellPartInput
{
    std::vector<ShellPartGrid> grids;
    // By increasing element ID.
    std::vector<ShellPartShell> shells;
    // The line elements that lie on an edge of the shells (a line whose edge has no shell is reported).
    std::vector<ShellPartLine> lines;
    // The declarations of the geometry (MeshReadingInput): raw edges (grid indices), raw elements (shell indices), the
    // sides of edges declared smooth and sharp (shell indices, MeshReadingInput::WHOLE_EDGE for the whole edge), the
    // fold angle (radians) that decides the edges nothing declares (empty: they are smooth), the mesh lines
    // declared, and the normals of the surface declared at grids (by grid index, each for a shell index or
    // MeshReadingInput::WHOLE_GRID).
    std::set<EdgeKey> rawEdges;
    std::vector<std::size_t> rawElements;
    std::map<EdgeKey, std::set<std::size_t>> smoothSides;
    std::map<EdgeKey, std::set<std::size_t>> sharpSides;
    std::optional<double> foldAngle;
    std::map<std::pair<std::size_t, std::size_t>, std::set<std::size_t>> declaredLines;
    std::map<std::size_t, std::vector<DeclaredNormal>> declaredNormals;
    // The translations (grid index, basic component 0 to 2) held at grids: they orient the common frame of an external
    // edge in the reading of the mesh (MeshReadingInput::heldTranslations). The integrator passes those held in every
    // subcase.
    std::set<std::pair<std::size_t, int>> heldTranslations;
    // The grids (by index) where a single-point constraint of the model holds a rotation, in any set: the degrees of
    // the shells are chosen once for the model (ShellDegreeChoice::layerTriangleSize). A side of the outline whose two
    // grids are among them is hard supported, clamped or on a symmetry plane, and carries no edge layer.
    std::set<std::size_t> gridsWithHeldRotation;
    // The grids of every line element of the formulation (on the shell edges or alone): their rotations are the Λ of
    // the lines, held as the supports state them (only the note on the rotations held elsewhere reads it).
    std::set<std::size_t> lineGrids;
    // The degree k of the displacement (MixedHybridModel::degree in the formulation) and the points per direction of
    // the rules (0: 2k + 4, k the degree of each shell).
    std::size_t degree = 4;
    std::size_t pointsPerDirection = 0;
    // The degree of each shell, from 2 to `degree`, when they do not all have `degree` (empty: `degree` for every
    // shell, or the one `degreeChoice` gives it).
    std::vector<std::size_t> shellDegrees;
    // The degree of each shell chosen from its shape (chooseShellDegree on the surface read for it), not above
    // `degree`; empty: `degree` for every shell. `shellDegrees` given goes before it.
    std::optional<ShellDegreeChoice> degreeChoice;
    // With `degreeChoice`, the edges whose shells take `degree` whatever their shape: those the shells share with
    // solids, whose ties read as many functions on an edge of the shells as on that of the solids (SolidPart::ties).
    std::set<EdgeKey> fullDegreeEdges;
    // The edges between two grid points of the solids of the model: a shell follows their skin along them, whatever
    // holds them (they are not counted among the soft supports, ShellSupports::unresolvedLayerEdges).
    std::set<EdgeKey> edgesOnSolids;
    // The rule of each shell chosen from its shape (chooseShellPoints): the tolerance of the choice, 0 for the rule
    // above on every shell, and the smallest rule it may take. The rule above is then the largest of a shell: its
    // matrices are integrated on its own rule, everything else of it (the map of its surface, the lines and the
    // supports of its edges, the report) on its largest.
    double quadratureTolerance = 0.0;
    std::size_t minimumPointsPerDirection = 6;
    // The mass matrices and the loads of the inertia are built (elementWithMatrices, lineData).
    bool withMass = false;
    // The spaces of the publications on elements that are not affine (a check against them); false in the formulation.
    bool mapReferenceConstants = false;
    // Build the matrices of every shell and line once in the constructor, to report the elements refused.
    bool checkElements = true;
    // The bytes of shell elements with their matrices that the part keeps once built (elementWithMatrices then copies
    // them instead of building them again: a shell of degree 4 takes a few milliseconds to build and about 0.35 MB to
    // keep), 0 for none.
    std::size_t matrixCacheBytes = 0;
    // The bytes the part may hold in all once that budget is spent, the elements built from then on kept with the
    // operators of the stress recovery alone (about 0.2 MB for a shell of degree 4, without its stiffness and its
    // mass): the recovery, the thermal loads and the geometric stiffness of a model larger than the first budget then
    // read each element instead of building it again. Not above matrixCacheBytes: no such element is kept, and those
    // built once the budget is spent are built again at each call.
    std::size_t recoveryCacheBytes = 0;
};

// What is attached to a problem: a shell, a line (their index in the input), or the shells as a whole.
struct ShellPartProblem
{
    enum class Subject
    {
        Shell,
        Line,
        Model
    };
    Subject subject = Subject::Model;
    std::size_t index = 0;
    std::string message;
    // The geometry of the element is what the formulation refuses (a degenerate element, an element that turns too
    // much), not its property or its grids.
    bool isGeometry = false;
};

// An entity of the shells: a set of unknowns that belongs to no grid point.
struct ShellPartEntity
{
    enum class Kind
    {
        // The unknowns of an edge (3 (k − 1) + 2k, k the degree of the edge).
        Edge,
        // The interior unknowns of a shell (3 n1i + nci).
        Interior
    };
    Kind kind = Kind::Edge;
    // An edge: its lower and higher grid. An interior: unused.
    std::array<std::size_t, 2> grids{};
    // An edge: its number in the topology. An interior: unused.
    std::size_t edge = 0;
    // An interior: its shell. An edge: its first shell.
    std::size_t shell = 0;
    std::size_t dofCount = 0;
    // Its first unknown in the part numbering.
    std::size_t firstUnknown = 0;
    // A point of it (the middle of the edge curve, the centre of the shell), for the geometric ordering.
    SpaceVector position{};
};

// What an unknown of the part numbering is.
struct ShellPartUnknown
{
    enum class Kind
    {
        // Component `component` (0 to 5, basic) of grid `index`.
        GridComponent,
        // DOF `component` of entity `index`.
        EntityDof
    };
    Kind kind = Kind::GridComponent;
    std::size_t index = 0;
    std::size_t component = 0;
};

// One term of a linear combination of unknowns of the part numbering.
struct ShellPartTerm
{
    std::size_t unknown = 0;
    double coefficient = 0.0;
};

// A direction held at a grid point that is no axis of the basic system (a component of a displacement system turned
// from it): its unit vector in the basic system and the component of the grid point that holds it (0 to 2 a
// translation, 3 to 5 a rotation, in the displacement system of the grid point).
struct ShellSkewAxis
{
    SpaceVector direction{};
    std::size_t component = 0;
};

// The components held at one grid point, in the basic system (0 to 2 the translations, 3 to 5 the rotations), with
// their enforced values (0 where none), and the directions it holds that are no basic axis (`skewAxes`; `values` is
// then the held translation and the held rotation as basic vectors, the parts along the directions not held zero).
struct ShellGridSupport
{
    std::size_t grid = 0;
    std::array<bool, 6> held{};
    std::array<double, 6> values{};
    std::vector<ShellSkewAxis> skewAxes;
    // The grid is not held by a support: a relation of the model moves it (a rigid element). The edges between two
    // such grids follow them wherever they are.
    bool followsRelation = false;
};

// A term of the map that carries the reaction of a derived support to a grid component (0 to 5, basic).
struct ShellGridTerm
{
    std::size_t grid = 0;
    std::size_t component = 0;
    double coefficient = 0.0;
};

// An entity DOF held by the formulation, its value, and the transpose of the map from the held grid values to it:
// the reaction r of the DOF adds r × coefficient to each grid component of `carriedTo` (empty for the DOFs held at
// zero by a rule: the shear of the junctions and of the Kirchhoff elements, the shear of a supported edge).
struct ShellDerivedSupport
{
    std::size_t unknown = 0;
    double value = 0.0;
    std::vector<ShellGridTerm> carriedTo;
};

// A term of a support row on a component of a grid point in its displacement system (0 to 5).
struct ShellAxisTerm
{
    std::size_t grid = 0;
    std::size_t component = 0;
    double coefficient = 0.0;
};

// A constraint that the supports put on the unknowns of an edge along a direction that is no basic axis (a
// translation held in a displacement system turned from the basic one, at both grids of the edge), or on the rotation
// about its conormal held with its normal displacement free: Σ unknowns + Σ grids + Σ basicGrids = 0. It is no
// support of one unknown: the solver eliminates it as a relation. `basicGrids`: the terms of a grid that holds the
// direction by its basic flags (the other grid of the edge holding it off the basic axes; both grids, for the rotation
// about the conormal), on its basic components, which the caller carries to its displacement system.
struct ShellSupportRow
{
    std::vector<ShellPartTerm> unknowns;
    std::vector<ShellAxisTerm> grids;
    std::vector<ShellGridTerm> basicGrids;
};

// An axis about which an edge takes the rotation that a support holds at one of its grids (basic components, unit):
// the tangent of the edge where it holds its rotation, its conormal on a shell where it holds its shear with its
// normal displacement.
struct ShellTakenAxis
{
    std::size_t grid = 0;
    SpaceVector axis{};
};

// The supports derived from those of the grid points, by increasing unknown; the rows of the directions that are no
// basic axis; the axes about which the edges take the held rotations of their grids; the notes on what the edges do
// not take or take at their grids only; and the count of edges whose two grids hold directions that differ (a
// cylindrical displacement system along a circle: the grids hold them, the edge between them does not).
struct ShellSupports
{
    std::vector<ShellDerivedSupport> held;
    std::vector<ShellSupportRow> rows;
    std::vector<ShellTakenAxis> takenRotationAxes;
    std::vector<std::string> notes;
    std::size_t uncarriedEdges = 0;
    // The outline edges of shells with transverse shear that hold the deflection and leave the rotation about their
    // normal in the surface free (a soft support), on an element too deep across the edge to resolve the edge layer
    // of such a support (ShellPart::EDGE_LAYER_DEPTH_RATIO thicknesses): their count, the first of them and the
    // largest depth met, in thicknesses.
    std::size_t unresolvedLayerEdges = 0;
    std::string firstUnresolvedLayerEdge;
    double largestLayerDepthRatio = 0.0;
};

// What the vectors at the grid points of the outline are: forces, read as a traction along its edges, or moments, read
// as a couple per length along them.
enum class ShellGridLoadKind : std::uint8_t
{
    Force,
    Moment
};

// A force, or a moment, at a grid point of the shells (basic components), for the reading of the loads along the
// outline.
struct ShellGridForce
{
    std::size_t grid = 0;
    SpaceVector force{};
};

// The forces at grid points read as tractions along the outline (ShellPart::forcesAlongEdges): for each force given,
// whether an edge took it; the loads that replace the forces taken, on the unknowns of the part (the translations of
// the grids in the basic system, the displacement, shear and rotation unknowns of the edges); and the count of the
// edges that carry a traction.
struct ShellEdgeForceReading
{
    std::vector<bool> isTaken;
    std::vector<ShellPartTerm> loads;
    std::size_t edgeCount = 0;
};

// A translation held at a grid point whose reaction the loads alone give (specification, section 5.6): the grid and the
// direction held (unit vector, basic).
struct ShellPointSupport
{
    std::size_t grid = 0;
    SpaceVector direction{};
};

// A point of a shell where a load per unit area is read: its reference coordinates, its position on the reference
// surface of the section (the surface of the grid points moved by the offset along the normal) and the unit normal.
struct ShellLoadPoint
{
    double xi = 0.0;
    double eta = 0.0;
    SpaceVector position{};
    SpaceVector normal{};
};

// A force per unit area of the reference surface of the section (basic components).
using ShellAreaForce = std::function<SpaceVector(const ShellLoadPoint&)>;

// The load of an edge load on the local unknowns of the shell that carries it (the first shell of the edge).
struct ShellEdgeLoad
{
    std::size_t shell = 0;
    Vector local;
};

// The results of a shell at one point: its state (the resultants about the middle of an offset section), the
// stresses at each fibre distance asked (in the material axes of the section, and in the axes of the ply there) and
// the transverse shear stresses there (same axes).
struct ShellRecoveryPoint
{
    ShellPointState state;
    std::vector<std::pair<Voigt3, Voigt3>> stresses;
    std::vector<std::pair<std::array<double, 2>, std::array<double, 2>>> transverseShear;
};

// The results of a shell at its centre and at its corners (in the corner order of the shell).
struct ShellRecovery
{
    ShellRecoveryPoint centre;
    std::vector<ShellRecoveryPoint> corners;
};

// The displacement of a shell at a point as rows on the unknowns of the part numbering (three rows: the basic
// components), and the point of its surface.
struct ShellDisplacementRows
{
    std::array<std::vector<ShellPartTerm>, 3> rows;
    SpaceVector point{};
};

// The entity unknowns of the part that no shell or line of it stiffens (ShellPart::unstiffenedUnknowns), and what
// the displacement directions among them are.
struct ShellUnstiffened
{
    // By increasing unknown.
    std::vector<std::size_t> unknowns;
    // The singular directions of displacement functions held, those of them that do not lie along the basic axes (held
    // by the components closest to them), and the entity of the first of those.
    std::size_t displacementDirections = 0;
    std::size_t skewedDirections = 0;
    std::size_t firstSkewedEntity = 0;
};

// The direction of an edge of a shell and the measure of its rotation unknowns at a point of the edge, s the parameter
// of the edge from its lower grid: the unit tangent t = X_s / |X_s| (X_s = dX/ds) and W² |X_s|, W the denominator of
// the map. The rotation unknown l of the edge for a rotation θ is (2l + 1) ∫ W² |X_s| θ · t P_l(2s − 1) ds (document
// 34 of the reference, section 4.2: â, the rotation a_T = s_k â / (|X_τ| W²) about the edge).
struct ShellEdgeRotationFrame
{
    SpaceVector tangent{};
    double measure = 0.0;
};

// The fibre of a shell at a point of one of its edges: the point of the surface of the grid points, the unit normal
// there, the thickness of the section and the distance from the surface of the grid points to its middle, along the
// normal. The section lies between `offset` − `thickness` / 2 and `offset` + `thickness` / 2 along the normal.
struct ShellEdgeFibre
{
    SpaceVector point{};
    SpaceVector normal{};
    double thickness = 0.0;
    double offset = 0.0;
};

// The kinematics of a line on edge `localEdge` of a shell element at the element's own parameter `tau` of the edge
// (ShellElement.hpp: its columns are the local unknowns of the shell): u the trace of the shell, du/ds its derivative
// along the line, and θ = a_T t + t × du/ds, that is θ · μ = ν · du/ds and θ · ν = −μ · du/ds (t, μ = t × ν, ν the
// tangent, conormal and normal of the shell), a_T = s_k â(τ_e) / (|X_τ| W²) the rotation about the edge; the
// derivatives of the tangent and of the normal along the line (the metric of an offset axis):
//   d t/ds = (X_ττ − t (t · X_ττ)) / |X_τ|²,  X_ττ = Σ_αβ (Γ^λ_αβ a_λ + b_αβ ν) t̂^α t̂^β,  dν/ds = ∂_α ν t̂^α / |X_τ|.
// `forward`: the line runs along the element's direction of the edge (its tangent, fraction and the derivatives
// along it change sign otherwise).
// Reference: src/tdnns/line.rs::shell_kin
[[nodiscard]] LineKinematics shellLineKinematics(const ShellReferenceElement& re, const ShellElementDefinition& def,
                                                 std::size_t localEdge, double tau, bool forward);

class ShellPart
{
public:
    // Reads the mesh and builds the geometry and the numbering. The problems of the input (a grid index out of range,
    // a shell of coincident corners, a line not on an edge of the shells, an element refused) are reported by
    // problems(), never thrown. When a corner or index problem prevents the reading of the mesh, the part is not
    // usable() and holds nothing else.
    // `pool`: the threads the shells are built on when the part checks them (ShellPartInput::checkElements); null: on
    // the calling thread. The constructor alone uses it.
    explicit ShellPart(ShellPartInput input, base::ThreadPool* pool = nullptr);

    [[nodiscard]] bool usable() const { return m_usable; }
    [[nodiscard]] const std::vector<ShellPartProblem>& problems() const { return m_problems; }
    [[nodiscard]] const ShellPartInput& input() const { return m_input; }
    // The highest degree a shell may have, the degree of shell `shell`, and that of edge `edge` of the topology (the
    // lowest degree of its shells).
    [[nodiscard]] std::size_t degree() const { return m_input.degree; }
    [[nodiscard]] std::size_t shellDegree(std::size_t shell) const { return m_shells[shell].degree; }
    [[nodiscard]] std::size_t edgeDegree(std::size_t edge) const { return m_edgeDegrees[edge]; }

    // ---- the reading of the mesh and the elements

    [[nodiscard]] const MeshReadingInput& meshReading() const { return m_reading; }
    [[nodiscard]] const Topology& topology() const { return m_topology; }
    // The reference element of `element` (its corner count, its degree and those of its edges) on the rule its tables
    // are on (ShellElementData::pointsPerDirection), which is the one to read those tables and its matrices with;
    // on its largest rule for an element without tables.
    [[nodiscard]] const ShellReferenceElement& referenceElement(const ShellElementData& element) const;
    // The points per direction of the rule the matrices of shell `shell` are integrated on: its largest rule, or the
    // one chosen from its shape (ShellPartInput::quadratureTolerance).
    [[nodiscard]] std::size_t pointsPerDirectionOf(std::size_t shell) const { return m_ownPoints[shell]; }
    // Shell `shell` with its tables (jets) on its largest rule, its matrices empty.
    [[nodiscard]] ShellElementData element(std::size_t shell) const;
    // Shell `shell` without its tables nor its matrices: what the functions of a reference point read (geometryAt,
    // h1At, rotationRowsOf take the weight and the map of the element, not the tables of its rule). Forming the tables
    // of an element costs more than a few such points. Valid while the part lives.
    [[nodiscard]] const ShellElementData& elementAtPoints(std::size_t shell) const { return m_shells[shell]; }
    // Shell `shell` with its tables and its matrices (the mass with ShellPartInput::withMass), or the reason the
    // formulation refuses it.
    [[nodiscard]] std::variant<ShellElementData, std::string> elementWithMatrices(std::size_t shell) const;
    // The same with the mass matrix only when `withMass` (and ShellPartInput::withMass): the mass costs about half the
    // stiffness again. Both come from the cache of the part when it holds the element
    // (ShellPartInput::matrixCacheBytes).
    [[nodiscard]] std::variant<ShellElementData, std::string> elementWithMatrices(std::size_t shell,
                                                                                  bool withMass) const;
    // The same with the stiffness and the mass as `request` asks (the mass with ShellPartInput::withMass only): a use
    // that reads the operators of the stress recovery alone asks for neither, and takes the element the part kept
    // without them (ShellPartInput::recoveryCacheBytes) or builds it without them.
    [[nodiscard]] std::variant<ShellElementData, std::string> elementWithMatrices(
        std::size_t shell, const ShellMatrixRequest& request) const;
    // Shell `shell` as the part keeps it: with the operators of its stress recovery (and its stiffness and its mass
    // when it is kept whole), without the tables of its points. It serves what reads the element at given points
    // alone, as the recovery of a case without temperatures, with no copy. Null when the part does not keep the
    // element (not built yet, or no room: ShellPartInput::recoveryCacheBytes).
    [[nodiscard]] std::shared_ptr<const ShellElementData> keptElement(std::size_t shell) const;
    // Whether the run expects to read the operators of the stress recovery (true when the part is built). When it
    // does not, an element built for its stiffness or its mass beyond ShellPartInput::matrixCacheBytes is not kept
    // for them; an element built by a reader of those operators is kept as before, so that a run that reads them
    // after all pays one build for each element and no more.
    // PERFORMANCE: an element kept for its recovery is 0.2 MB written when its stiffness is built and given back
    // when the part ends: 920 MB for 4 608 triangles of degree 4, which a static analysis that writes the
    // displacements alone never read. Writing fresh memory is what the threads do worst (measured on the reference
    // PC: blocks of 1 MB allocated, written and released run 2.6 times faster on six threads than on one, where a
    // loop that only computes runs 5.1 times faster).
    void expectRecovery(bool isExpected) const noexcept;
    // Why the formulation refuses shell `shell`: a section without bending stiffness (without membrane stiffness for a
    // membrane-only section) or a thickness that is not positive (a singular section), a normal that turns by 90° or
    // more from that of its corners at a point of the element (an element that turns too much), a map that is not
    // invertible, membrane functionals that are not unisolvent or a moment block that is not positive definite (a
    // degenerate element). Empty when it is accepted. An element whose matrices the part has no room to keep
    // (ShellPartInput::matrixCacheBytes) is checked without building them: its section and its geometry (the map
    // included); the two refusals that only its matrices show are then those of elementWithMatrices.
    [[nodiscard]] std::optional<std::string> elementRefusal(std::size_t shell) const;
    // Whether shell `shell` carries moments: every shell but a membrane-only one without offset
    // (sectionCarriesMoments). The others have no moment, no transverse shear and no rotation about their edges.
    [[nodiscard]] bool carriesMoments(std::size_t shell) const;
    // The part unknowns of the local unknowns of a shell and their signs (local = sign × part).
    [[nodiscard]] std::span<const std::size_t> localUnknowns(std::size_t shell) const;
    [[nodiscard]] std::span<const double> localSigns(std::size_t shell) const;
    // The shells that have grid `grid` as a corner, in their order, with the corner.
    [[nodiscard]] std::vector<std::pair<std::size_t, std::size_t>> shellsAt(std::size_t grid) const;

    // ---- the unknowns

    [[nodiscard]] std::size_t gridCount() const { return m_input.grids.size(); }
    // 6 per grid, then the entity DOFs.
    [[nodiscard]] std::size_t unknownCount() const { return m_unknownCount; }
    // The first unknown of the entities: 6 × gridCount().
    [[nodiscard]] std::size_t firstEntityUnknown() const { return 6 * gridCount(); }
    [[nodiscard]] const std::vector<ShellPartEntity>& entities() const { return m_entities; }
    // The entity of an edge of the topology, and that of the interior of a shell.
    [[nodiscard]] std::size_t edgeEntity(std::size_t edge) const { return edge; }
    [[nodiscard]] std::size_t interiorEntity(std::size_t shell) const { return m_topology.edges.size() + shell; }
    [[nodiscard]] ShellPartUnknown describe(std::size_t unknown) const;
    // The DOFs of the entity of edge `edge`, k its degree: 3 (k − 1) displacement moments, then k shear, then k
    // rotation.
    [[nodiscard]] std::size_t edgeDofCount(std::size_t edge) const { return 5 * edgeDegree(edge) - 3; }
    [[nodiscard]] std::size_t edgeShearDof(std::size_t edge, std::size_t l) const
    {
        return 3 * (edgeDegree(edge) - 1) + l;
    }
    [[nodiscard]] std::size_t edgeRotationDof(std::size_t edge, std::size_t l) const
    {
        return 3 * (edgeDegree(edge) - 1) + edgeDegree(edge) + l;
    }

    // ---- the lines on the edges of the shells

    [[nodiscard]] std::size_t lineCount() const { return m_input.lines.size(); }
    // The line's source: edge `localEdge` of shell `shell` (the first shell of its edge), `forward` along the shell's
    // direction of that edge. Empty for a line the part refused (problems()).
    [[nodiscard]] std::optional<LineSource> lineSource(std::size_t line) const;
    // The line built from the kinematics of the first shell of its edge (moments of the degree of the edge, shear
    // flexibility, the rule of the shell's edges), on the part unknowns (the shell's, then the rotations 6 a + 3 and
    // 6 b + 3 of its grids A and B), or the message of a problem.
    // Reference: the lines on shell edges of tdnns/analysis.rs::Analysis::new
    [[nodiscard]] std::variant<LineData, std::string> lineData(std::size_t line) const;
    // The same with the section `section` in place of the input's (a non-structural mass added by the model) and the
    // mass matrix only when `withMass` (and ShellPartInput::withMass).
    [[nodiscard]] std::variant<LineData, std::string> lineData(std::size_t line, const LineSection& section,
                                                               bool withMass) const;
    // The kinematics of a line at the fraction `fraction` of its chord from its grid A: the parameter of the edge where
    // the chord coordinate of the edge point is the fraction (bisection, 60 halvings).
    // Reference: tdnns/analysis.rs::Analysis::line_kin (LineSource::Shell)
    [[nodiscard]] LineKinematics lineKinematics(std::size_t line, double fraction) const;
    // The state of a line at the fraction `fraction` of its chord for its local unknowns x and the temperature field
    // of the case (possibly empty).
    // Reference: tdnns/analysis.rs::Analysis::line_state
    [[nodiscard]] std::variant<LineState, std::string> lineState(std::size_t line, const LineData& data,
                                                                 double fraction, std::span<const double> x,
                                                                 const LineTemperatureField& temperature) const;

    // ---- supports

    // The entity DOFs held for the grid supports `grids` (basic components; grids not listed hold nothing): the shear
    // of the junction edges (three shells or more) and of the Kirchhoff shells, at zero; then, along each edge
    // whose two grids hold components (edgeHeld): an external edge, an edge inside the shells one of whose grids is
    // inside them too (a line of supports across a plate), and any edge between two grids that follow a relation; not
    // an inner edge between two grids of the outline (the diagonal of a triangle at a corner, the edge across a strip
    // one element wide), which would hold what lies between two supported sides. On it: the displacement moments of
    // each component held, with the
    // grid values carried along the edge as by a rod (linear along the chord, cubic Hermite across it with the
    // rotations held at both grids, moments on the isoparametric edge); where the tangent is in the span of the held
    // rotation axes, the edge rotation (2l + 1) ∫ W² θ · X_τ P_l with θ linear along the chord; where the conormal is
    // in that span and the normal displacement is held, the shear at zero; where it is in that span and the normal
    // displacement is free, the rows of the moments of the rotation about the conormal along the edge (ShellSupportRow,
    // with `withRows`). A DOF given by two rules takes the last. The axes the edges take at their grids: the tangent
    // where the edge rotation is held, the conormal of each shell whose normal displacement is held where the shear is,
    // and that of the rows. The notes: the edges whose grids hold a rotation about an axis of the surface that the edge
    // does not take (the grids hold it through the mean rotation of the shells, assembly::FormulationConstraints), and
    // those that bend between their grids to the rotations held there.
    // `withRows`: the rows of the rotations about the conormal of the edges are formed (their caller eliminates them;
    // the other callers read the supports alone).
    // Reference: the supports of tdnns/analysis.rs::Analysis::new
    [[nodiscard]] ShellSupports supportsOf(std::span<const ShellGridSupport> grids, bool withRows = true) const;

    // The entity unknowns that no shell or line of the part stiffens, to be held at zero in every constraint set (spec
    // sections 4.1 and 5.8; not in the reference). Only the entities whose shells are all membrane-only or bending-only
    // are looked at:
    // - the shear of an edge none of whose shells has a transverse shear (a shell without moments has none), and the
    //   interior shear of a shell without moments;
    // - the rotation about an edge none of whose shells carries moments, unless a line on it turns it (its diagonal
    //   terms there above 1e-14 of its largest: not a rod without torsion constant);
    // - the displacement functions of an entity (an edge function l, an interior function) that `followed` does not
    //   name (the entities whose displacement a solid follows, which the solids stiffen): the 3 × 3 block of the
    //   stiffness of the shells of the entity and of the lines on the edge on the three components of the function,
    //   whose eigenvalues below 1e-8 of the largest are singular directions (the normal of a flat membrane, the plane
    //   of a flat bending-only plate). s singular directions V (orthonormal columns) are held by the s components C
    //   that maximise |det V_C|, the lowest on a tie, as the singularity processor of the grid points does; they lie
    //   along the components held when |det V_C| reaches cos 1°.
    // The elements are built (through the cache of the part).
    [[nodiscard]] ShellUnstiffened unstiffenedUnknowns(const std::function<bool(std::size_t entity)>& followed) const;

    // ---- rotations at grid points

    // The mean rotation of the shells at grid `grid`, basic component `component` (0 to 2): the rotation of each shell
    // at its corner there (rotationRowsOf), averaged with equal weights over the shells that carry moments there (over
    // all of them where none does: a membrane alone turns only with its surface; rotationShellsAt), as a row on the
    // part unknowns (by increasing unknown; the terms whose magnitude is at most `relativeThreshold` times the largest
    // are left out: 0 keeps every term that is not zero, the reference's tie of a line alone at a grid of shells uses
    // 1e-14). Empty at a grid of no shell. Reference: tdnns/analysis.rs::Analysis::fill_rotations and the rows of the
    // lines alone at grids of shells
    [[nodiscard]] std::vector<ShellPartTerm> meanRotationRow(std::size_t grid, std::size_t component,
                                                             double relativeThreshold = 0.0) const;
    // The shells whose rotation the mean rotation at grid `grid` takes, with their corner there (shellsAt, without the
    // shells that carry no moments when one there does).
    [[nodiscard]] std::vector<std::pair<std::size_t, std::size_t>> rotationShellsAt(std::size_t grid) const;
    // The three rows at once (the tables of the shells there are built once).
    [[nodiscard]] std::array<std::vector<ShellPartTerm>, 3> meanRotationRows(std::size_t grid,
                                                                             double relativeThreshold = 0.0) const;
    // The unit normal the shells of rotationShellsAt(grid) share at the grid (up to its sign, within a degree): the
    // rotation about it is the rotation of their membrane field in its plane (the drilling rotation of a shell with
    // rotations at its grid points). Empty at a grid of no shell, and where the shells meet at an angle (a fold: the
    // rotation about the normal of one bends the other).
    [[nodiscard]] std::optional<SpaceVector> commonNormalAt(std::size_t grid) const;

    // ---- loads (on the local unknowns of one shell or line)
    //
    // The loads of a line on a shell edge, its geometric stiffness and its free strains are those of LineAnalysis.hpp
    // applied to its lineData(): lineInertiaLoad, lineThermalLoad (the thermal field of the line), lineFreeStrains,
    // lineGeometricStiffness.

    // A force per unit area of the reference surface of the section: f_3i+c = ∫ N_i f_c μ0 dA, μ0 the area of that
    // surface over that of the grid points (offsetArea).
    // Reference: the traction of tdnns/analysis.rs::Analysis::new
    [[nodiscard]] Vector areaForceLoad(const ShellElementData& element, const ShellAreaForce& force) const;
    // A pressure along the normal of the element, given at its corners (ShellCorners order) and interpolated in the
    // reference coordinates (bilinear on a quadrilateral, linear on a triangle).
    // Reference: the pressure of tdnns/analysis.rs::Analysis::new
    [[nodiscard]] Vector pressureLoad(const ShellElementData& element, const std::array<double, 4>& corners) const;
    // The inertia of a uniform acceleration (inertiaLoad).
    [[nodiscard]] Vector inertiaLoad(const ShellElementData& element, const SpaceVector& acceleration) const;
    // The free strains of the temperatures (T0, T1) at the points of the surface of the grid points: the forces, and
    // the terms the recovery (momentTerm) and the geometric stiffness (momentTerm, membraneTerm) need. The element
    // must have its matrices.
    [[nodiscard]] ShellThermalLoad thermalLoad(const ShellElementData& element,
                                               const TemperatureAtPosition& temperatures) const;
    // The load of forces and couples per length (f, m, basic) on the edge between grids a and b, given as a function
    // of the chord fraction from grid a, on the first shell of the edge: the force on the displacement, the couple
    // about the edge on the edge rotation (∫ m · t P_l / W² dτ, W² from the measure of â), the couple about the
    // conormal μ on −β · t. A couple about the normal is refused, as an edge that is not one of the shells.
    // Reference: tdnns/analysis.rs::Analysis::edge_traction (an edge of shells)
    [[nodiscard]] std::variant<ShellEdgeLoad, std::string> edgeLoad(std::size_t gridA, std::size_t gridB,
                                                                    const EdgeTractionField& load) const;
    // The forces at grid points read as tractions along the outline of the shells (spec section 7; not in the
    // reference, section 12). A force at a grid point is a concentrated force on a continuum of degree k: the grid
    // point moves more than the section around it. Forces at both grid points of an edge that one shell has are what
    // a program writes for a traction along that edge, and are read as one:
    //   - the traction is linear along the chord of each edge, q = (1 − c) q_a + c q_b at the chord fraction c, and
    //     continuous from one edge to the next where the outline goes on;
    //   - its values are those whose consistent forces at the grid points are the forces given, Σ_j M_ij q_j = f_i
    //     with M_ij = ∫ N_i N_j ds over the edges read (N the linear functions of the chord fraction): a uniform or
    //     a linear traction written as consistent forces is read back exactly;
    //   - at a corner of the outline (its tangent turns by more than OUTLINE_CORNER_ANGLE at the grid point) the
    //     traction of each side is its own, and each side takes of the force of the corner what continues the
    //     traction of its next grid point, the rest shared equally;
    //   - the traction acts at the point of the chord and is carried rigidly to the point of the edge (the couple
    //     (x_c − x) × q on a curved edge), so that the resultant force and moment are those of the forces given.
    // A force at a grid point with no loaded neighbour along the outline stays a force at that grid point, as do the
    // forces at the grid points inside the shells.
    // Moments are read the same way, as a couple per length (its part about the edge on the rotation of the edge, its
    // part about the conormal on −β · t, its part about the normal on the rotation of the edge line). At a corner
    // whose two sides continue nothing (the corner of a mesh one element wide), the moment is shared by its parts
    // about the tangents of the sides: the bending moment of a side turns about that side.
    [[nodiscard]] ShellEdgeForceReading forcesAlongEdges(std::span<const ShellGridForce> forces,
                                                         ShellGridLoadKind kind = ShellGridLoadKind::Force) const;
    // The reactions of supports whose reaction the loads alone give, read as those forces: for each of `supports`, the
    // loads on the unknowns of the part of a traction linear along the chord of an edge, whose consistent forces are
    // a unit force along the direction of the support at its grid and none at the other, shared equally by the edges
    // that the supports read (supportsOf: those of the outline, and the inner ones with a grid inside the shells)
    // whose other grid holds that direction by some of `supports` too. Empty for a support without such an edge.
    [[nodiscard]] std::vector<std::vector<ShellPartTerm>> spreadReactions(
        std::span<const ShellPointSupport> supports) const;
    // The depth across an outline edge, in thicknesses, beyond which the element of the edge does not resolve the
    // edge layer of a soft support (ShellSupports::unresolvedLayerEdges). The layer decays as
    // exp(−√(12 κ) n / t), n the distance from the edge and κ the shear factor (Arnold and Falk, "Edge effects in
    // the Reissner-Mindlin plate theory", 1989): a length of a third of the thickness. Measured on a simply
    // supported square plate of 100 thicknesses at degree 4: the centre deflection is 0.02 % from its limit with
    // elements 3 thicknesses deep, 0.14 % with 6, 0.39 % with 12.
    static constexpr double EDGE_LAYER_DEPTH_RATIO = 4.0;
    // The turn of the tangent of the outline at a grid point beyond which the outline has a corner there. The
    // outline read from the mesh has a continuous tangent where its line goes on: any turn well above the rounding
    // of the reading is a corner.
    static constexpr double OUTLINE_CORNER_ANGLE = 0.1745329251994329577; // 10 degrees

    // ---- results

    // The results at the centre and the corners from the local unknowns x (ShellElementData::local), the thermal
    // moment term of the case (null without) and its temperatures (empty without), at the fibre distances `fibres`
    // from the middle of the section. The element must have its matrices.
    // Reference: tdnns/analysis.rs::Analysis::state, corner_state, stress, transverse_shear
    [[nodiscard]] ShellRecovery recover(const ShellElementData& element, std::span<const double> x,
                                        const Vector* momentTerm, const TemperatureAtPosition& temperatures,
                                        std::span<const double> fibres) const;
    // The geometric stiffness of a shell for its local preload unknowns x (with the thermal terms and the
    // temperatures of the preload case, null and empty without; elementGeometricStiffness).
    // Reference: the shells of tdnns/analysis.rs::Analysis::geometric_stiffness
    [[nodiscard]] Matrix geometricStiffness(const ShellElementData& element, std::span<const double> x,
                                            const Vector* momentTerm, const Vector* membraneTerm,
                                            const TemperatureAtPosition& temperatures = {}) const;
    // The load stiffness −∂f/∂u of a pressure that stays normal to the surface, given at the corners, on the local
    // unknowns (followerPressure of ShellElementLoads.hpp): the surface of the grid points, as they move.
    [[nodiscard]] Matrix followerStiffness(const ShellElementData& element, const std::array<double, 4>& corners) const;
    // The gradient of φᵀ·K_g(x)·φ with respect to the local preload unknowns x, φ local unknowns too (the geometric
    // stiffness without a following pressure; geometricStiffnessGradient of ShellNonlinear.hpp).
    [[nodiscard]] Vector geometricStiffnessGradient(const ShellElementData& element,
                                                    std::span<const double> phi) const;

    // ---- fields

    // The values on the entity DOFs (unknown − firstEntityUnknown(), unknownCount() − firstEntityUnknown() values) of
    // the affine displacement u(x) = b + A x (A[i][j] = ∂u_i/∂x_j, basic): the displacement coefficients
    // b c_i + A x_i (c_i those of the constant 1, x_i those of the map: P = (b + A X) W exactly), the edge rotations of
    // the rotation ω of the skew part of A, the shear zero. Every entity DOF is written (the shared ones by the last
    // shell that has them, as the reference does).
    // Reference: tdnns/analysis.rs::Analysis::rigid_modes (the shells)
    void affineField(const std::array<SpaceVector, 3>& gradient, const SpaceVector& translation,
                     std::span<double> entityValues) const;
    // The local unknowns of the six rigid motions of shell `shell` about the origin (rigidMotionUnknowns).
    [[nodiscard]] std::array<Vector, 6> rigidMotionsOf(std::size_t shell) const;
    // The displacement of shell `shell` at (ξ, η) as rows on the part unknowns of the displacement functions whose
    // place `keep` accepts (all with an empty function), and the point of the surface there.
    // Reference: tdnns/solid.rs::Context::shell_rows
    [[nodiscard]] ShellDisplacementRows displacementRows(
        std::size_t shell, double xi, double eta, const std::function<bool(const FunctionKind&)>& keep = {}) const;

    // ---- points of the shells (the ties of the solids, SolidPart::ties)

    // The same rows at several reference points of one shell, one per point in their order, without building the
    // tables of the element (the displacement functions are evaluated at the points themselves): the ties of the
    // solids ask for a hundred points of a shell at a time.
    // Reference: tdnns/solid.rs::Context::shell_rows
    [[nodiscard]] std::vector<ShellDisplacementRows> displacementRowsAt(
        std::size_t shell, std::span<const ReferencePoint> points,
        const std::function<bool(const FunctionKind&)>& keep = {}) const;
    // The motion of shell `shell` at (ξ, η) as rows on the part unknowns, without building the tables of the element:
    // the displacement (rows 0 to 2, basic) and the rotation θ = ν × β + ω ν (rows 3 to 5, rotationRowsOf), each by
    // increasing unknown, and the point of its surface there (a fastener or a weld that pierces the shell,
    // FormulationModel::shellPointMotion; not in the reference).
    struct PointRows
    {
        std::array<std::vector<ShellPartTerm>, 6> rows;
        SpaceVector point{};
    };
    [[nodiscard]] PointRows pointRows(std::size_t shell, double xi, double eta) const;
    // pointRows for a point that may lie on an edge of the shell (the point a glued contact ties to a face,
    // FormulationModel::facePointMotion). On an edge the rotation about the edge is that of the edge, its rotation
    // unknowns a(s) = Σ_l a_l P_l(2s − 1) over the measure W² |X_s| (ShellEdgeRotationFrame), in place of that of
    // the displacement of the element: the unknowns of the edge are the rotation about it in this formulation, one
    // value for the shells of the edge, and the one a support of the edge holds (the slope of the displacement of an
    // element across a clamped edge is not zero at a point of it). At a corner the rotation about the two edges of
    // the shell there. The other components stay those of the element.
    [[nodiscard]] PointRows pointRowsOnEdges(std::size_t shell, double xi, double eta) const;
    // The rotation of the surface of shell `shell` at (ξ, η), basic: that of its displacement alone, the transverse
    // shear left out (the rotation of a fibre that stays normal to the surface).
    [[nodiscard]] std::array<std::vector<ShellPartTerm>, 3> surfaceRotationRows(std::size_t shell, double xi,
                                                                                double eta) const;
    // The rotation of the fibre of shell `shell` at (ξ, η) for a surface that follows another one, whose rotation Ω is
    // known (FormulationModel::FibreRotation): with θ_γ the part of the transverse shear, r_i the rotation unknown of
    // each edge the point lies on (one, two at a corner, none inside), t_i its tangent and d_i the direction that
    // carries it (edgeCarriersAt),
    //     θ = Ω + θ_γ + Σ_i d_i·(r_i − t_i·(Ω + θ_γ)) = rows + followed·Ω,   followed = I − Σ_i d_i·t_iᵀ:
    // pointRowsOnEdges with Ω in place of the rotation of the element's own displacement. The rows read no displacement
    // unknown: a displacement may be made to depend on them.
    struct FibreRotationRows
    {
        std::array<std::vector<ShellPartTerm>, 3> rows;
        std::array<SpaceVector, 3> followed{}; // by row
    };
    [[nodiscard]] FibreRotationRows fibreRotationRows(std::size_t shell, double xi, double eta) const;
    // The unit normal of the surface of shell `shell` at a reference point.
    [[nodiscard]] SpaceVector normalAt(std::size_t shell, const ReferencePoint& at) const;
    // The unknowns of edge `edge` of the topology as moments of a motion along the edge, at the points of the edge
    // rule (a glued contact ties them to the motion of the face under the edge, FormulationModel::boundaryTraces; the
    // moments are those of the supports along an edge, supportsOf):
    //   displacement unknown (l, c) = Σ_g displacementWeights[l][g]·u_c(points[g]),
    //                                 the moment ∫ W u_c P_l(2s − 1) ds, l = 0 … k − 2;
    //   rotation unknown l = Σ_g rotationWeights[l][g]·θ(points[g]),
    //                        the coefficient (2l + 1) ∫ W² (θ · X_s) P_l(2s − 1) ds, l = 0 … k − 1,
    // k the degree of the edge, s the parameter of the edge from its lower grid, u and θ in the basic system. Empty
    // for an edge no shell has.
    struct EdgeMoments
    {
        std::vector<SpaceVector> points;
        std::vector<double> parameters; // s of each point
        // The first shell of the edge, and each point in it.
        std::size_t shell = 0;
        std::vector<ReferencePoint> referencePoints;
        std::vector<std::size_t> displacementUnknowns; // (l, c) at 3 l + c
        std::vector<std::vector<double>> displacementWeights;
        std::vector<std::size_t> rotationUnknowns;
        std::vector<std::vector<SpaceVector>> rotationWeights;
    };
    [[nodiscard]] EdgeMoments edgeMoments(std::size_t edge) const;
    // The interior displacement unknowns of shell `shell` as the projection of a displacement field known at the
    // points of the rule of the element (a glued contact gives them the motion of the face under the element). The
    // displacement is u = P / W with P = Σ_i N_i x_i; the interior coefficients of P are
    // G⁻¹ ∫ N_interior (W u − Σ_boundary N_i x_i) on the reference measure (InteriorProjection, the projection that
    // gives the element its map), so the unknown of the interior function a along the basic axis c is
    //   unknowns[3 a + c] = Σ_q weights[3 a + c][q]·u_c(points[q]) + Σ terms[3 a + c],
    // the terms on the corner and edge unknowns of the shell (what they carry, taken out).
    struct InteriorMoments
    {
        std::vector<SpaceVector> points;
        std::vector<ReferencePoint> referencePoints; // of the points, in the shell
        std::vector<std::size_t> unknowns;
        std::vector<std::vector<double>> weights;
        std::vector<std::vector<ShellPartTerm>> terms;
    };
    [[nodiscard]] InteriorMoments interiorMoments(std::size_t shell) const;
    // The reference point of shell `shell` at the parameter s ∈ [0, 1] of its edge `localEdge` (from its corner
    // localEdge to its corner localEdge + 1), s from the lower grid of the edge: the parameter of the shell is τ = s
    // where the shell runs the edge from its lower grid, 1 − s otherwise.
    // Reference: tdnns/solid.rs::Context::edge_point_of
    [[nodiscard]] ReferencePoint edgeReferencePoint(std::size_t shell, std::size_t localEdge, double s) const;
    // The tangent of edge `localEdge` of shell `shell` and the measure of its rotation unknowns at the parameter s of
    // the edge from its lower grid (ShellEdgeRotationFrame): X_s = s_k (d_1 a_1 + d_2 a_2), d the direction of the
    // edge in the reference domain, s_k its edge sign.
    // Reference: the geometry of the edges of shells in tdnns/solid.rs::Solids::ties
    [[nodiscard]] ShellEdgeRotationFrame edgeRotationFrame(std::size_t shell, std::size_t localEdge, double s) const;
    // The fibre of shell `shell` at the parameter s of its edge `localEdge` from the lower grid of the edge
    // (ShellEdgeFibre): the thickness between those of the two corners of the edge (the tie of the rotation of an
    // edge with the solids under it reads them over that fibre, SolidPart::ties; not in the reference).
    [[nodiscard]] ShellEdgeFibre edgeFibre(std::size_t shell, std::size_t localEdge, double s) const;

    // ---- the geometry report

    // Per edge of the topology: its grids, its number of shells, whether it is declared raw, and the largest angle
    // between the normals of two shells along it (the isoparametric surfaces of the elements at the points of the
    // edge rule).
    // Reference: tdnns/analysis.rs::Analysis::geometry_report
    [[nodiscard]] std::vector<EdgeGeometry> geometryReport(base::ThreadPool* pool = nullptr) const;

private:
    // Where a line takes its kinematics.
    struct LineEdge
    {
        std::size_t edge = 0;
        std::size_t shell = 0;
        std::size_t localEdge = 0;
        bool forward = true;
    };

    // An edge of a shell that a point of it lies on: the edge of the topology, the parameter of the point from its
    // lower grid, and the direction d_i that carries the rotation r_i about the edge there, θ = θ_element + Σ_i
    // d_i·(r_i − t_i·θ_element). One edge: d = t, its unit tangent. Two (a corner): the vectors of their plane with
    // d_i·t_j = δ_ij, so that θ·t_i = r_i for both; edges that run on (no corner between them) carry nothing more than
    // one does.
    // `rigid`: what r_i reads there of a unit rotation about each basic axis, which takes the place of t_i in the rows.
    // It is t_i when the unknowns of the edge hold W² X_s, a polynomial of degree 2 on an arc: from the degree 3 of the
    // shell on. At the degree 2 they hold its moments up to the degree 1 alone, and r_i − t_i·θ at a point of a curved
    // edge would not vanish in a rigid rotation.
    struct EdgeCarrier
    {
        std::size_t edge = 0;
        double s = 0.0;
        ShellEdgeRotationFrame frame;
        SpaceVector rigid{};
        SpaceVector carrier{};
    };
    // The edges of shell `shell` that the point (ξ, η) lies on: none, one, or two at a corner.
    [[nodiscard]] std::vector<EdgeCarrier> edgeCarriersAt(std::size_t shell, double xi, double eta) const;
    // The rows `ofElement` of a rotation, by unknown, with the rotation about each edge of `carriers` replaced by that
    // of the unknowns of the edge.
    [[nodiscard]] std::array<std::map<std::size_t, double>, 3> withEdgeRotations(
        std::span<const EdgeCarrier> carriers, const std::array<std::map<std::size_t, double>, 3>& ofElement) const;
    // The rows of the rotation of a shell (rotationRowsOf) on its displacement unknowns or on its shear unknowns.
    enum class RotationPart : std::uint8_t
    {
        OfDisplacement,
        OfShear
    };
    [[nodiscard]] std::array<std::map<std::size_t, double>, 3> rotationPart(std::size_t shell, double xi, double eta,
                                                                            RotationPart part) const;

    // The structural checks of the input (indices, corners); false when the mesh cannot be read.
    bool checkInput();
    // The mid-side parabolas in place of the curves read from the mesh.
    void applyMidsideGrids();
    // The degrees of ShellPartInput::shellDegrees; false when they are not one per shell from 2 to the degree of the
    // part.
    bool checkDegrees();
    // The surface read for every shell.
    [[nodiscard]] std::vector<ElementSurface> readSurfaces(base::ThreadPool* pool) const;
    // The degree of every shell (m_degrees): given, chosen from its surface, or that of the part.
    void chooseDegrees(std::span<const ElementSurface> surfaces);
    // The corners, the edges and the degrees of every shell and of every edge (what its reference element is built
    // with), and the interior projections of their reference elements.
    void describeShells();
    // The geometry of every shell (edge moments, map, section, axes) on its surface, and its numbering.
    void buildShells(std::span<const ElementSurface> surfaces, base::ThreadPool* pool);
    // The entities and their unknowns (describeShells done); then their positions on the surfaces of the shells.
    void buildEntities();
    void placeEntities(std::span<const ElementSurface> surfaces);
    // The shell `shell` with its tables, and its matrices when `withMatrices` (those `request` asks), or the reason it
    // is refused.
    [[nodiscard]] std::variant<ShellElementData, std::string> build(std::size_t shell, bool withMatrices,
                                                                    const ShellMatrixRequest& request) const;
    // `data` with the tables of its points (the jets of its displacement functions, elementJets) on the rule of
    // `points` points per direction, which the part does not keep: they are formed from the weight of the element in
    // a few tens of microseconds.
    [[nodiscard]] ShellElementData withTables(ShellElementData data, std::size_t points) const;
    // Shell `shell` with the tables of its edges alone, on its largest rule (element(shell) without the tables of its
    // points): what its rigid motions read.
    [[nodiscard]] ShellElementData elementOnEdges(std::size_t shell) const;
    // The rule of every shell (m_ownPoints), once their maps and sections are known.
    void chooseRules(base::ThreadPool* pool);
    // The edges of the lines.
    void placeLines();
    // The refusals of the shells and lines (ShellPartInput::checkElements).
    void checkElements(base::ThreadPool* pool);
    // The local edge of shell `shell` that is edge `edge` of the topology.
    [[nodiscard]] std::size_t localEdgeOf(std::size_t shell, std::size_t edge) const;
    // A force and a couple per length (basic) at a point of an edge, given its chord fraction from the first grid
    // and its position.
    using EdgePointLoad = std::function<std::array<double, 6>(double fraction, const SpaceVector& position)>;
    // The load of `load` along edge `edge`, from grid `gridA`, on the local unknowns of the first shell of the edge
    // (edgeLoad). A couple about the normal of the shell is refused, or, when `takesNormalCouple`, works on the
    // rotation of the edge line in the surface, −μ · du/ds (what a rigid rotation about the normal gives).
    [[nodiscard]] std::variant<ShellEdgeLoad, std::string> edgeLoadAt(std::size_t edge, std::size_t gridA,
                                                                      std::size_t gridB, const EdgePointLoad& load,
                                                                      bool takesNormalCouple) const;
    // ∫ N_0², ∫ N_0 N_1 and ∫ N_1² ds along edge `edge`, N_0 = 1 − c and N_1 = c the linear functions of the chord
    // fraction c from its lower grid: the forces at the two grids of a traction linear along the chord.
    [[nodiscard]] std::array<double, 3> edgeChordMasses(std::size_t edge) const;
    // Adds to `loadOf` (by unknown of the part) the loads of a traction along edge `edge`, or of a couple per length,
    // linear along the chord from `atLower` at its lower grid to `atHigher`. The traction acts at the point of the
    // chord and is carried rigidly to the point of the edge.
    void addEdgeTraction(std::size_t edge, const SpaceVector& atLower, const SpaceVector& atHigher,
                         ShellGridLoadKind kind, std::map<std::size_t, double>& loadOf) const;
    // The interior projection of the reference element of `element` (it depends on its displacement functions alone).
    [[nodiscard]] const InteriorProjection& projectionOf(const ShellElementData& element) const;
    void addProblem(ShellPartProblem::Subject subject, std::size_t index, std::string message,
                    bool isGeometry = false);
    [[nodiscard]] std::string gridName(std::size_t grid) const;

    // What an affine field reads of the rigid motions of a shell (rigidMotionUnknowns): the coefficient of the
    // constant 1 on each displacement function, and the edge rotation unknowns (in their order in the element,
    // ShellReferenceElement::firstRotation) of a unit rotation about each axis of the basic system.
    struct RigidField
    {
        std::vector<double> constants;
        std::array<std::vector<double>, 3> edgeRotations;
    };
    // Those of every shell, built once at the first affine field: an analysis asks for the six rigid motions and more
    // affine fields one after the other, each over every shell, and the rigid motions of a shell take a hundred
    // times more to form than to read. Built under its flag (the part is shared by the threads).
    struct RigidFieldCache
    {
        std::once_flag built;
        std::vector<RigidField> shells;
    };
    [[nodiscard]] const std::vector<RigidField>& rigidFields() const;
    // Builds them now, on `pool` (null: on the calling thread), unless they are built already.
    // PERFORMANCE: every analysis asks for them when it derives its supports, on one thread: a part built with a
    // pool of several threads builds them on it at once (the derivation of the supports of 4 608 triangles went
    // from 231 ms to 74 ms on six threads); a part built on one thread keeps them for the first affine field, as
    // some uses never ask.
    void buildRigidFields(base::ThreadPool* pool) const;

    // The element `kept` (keptElement) with the tables of its points and its mass, built alone (buildShellMass).
    [[nodiscard]] ShellElementData withMassAdded(const ShellElementData& kept, std::size_t shell) const;

    // The shells with their matrices kept once built, by shell, without the tables of their points (withTables), and
    // the bytes they take; guarded by its mutex (the part is shared by the threads of the assembly). An element is
    // kept whole while ShellPartInput::matrixCacheBytes lasts, then without its stiffness and its mass while
    // ShellPartInput::recoveryCacheBytes lasts.
    struct MatrixCache
    {
        std::mutex mutex;
        std::vector<std::shared_ptr<const ShellElementData>> elements;
        std::vector<std::size_t> entryBytes;
        std::size_t bytes = 0;
        std::atomic<bool> isRecoveryExpected{true}; // expectRecovery
    };

    ShellPartInput m_input;
    std::unique_ptr<MatrixCache> m_cache = std::make_unique<MatrixCache>();
    std::unique_ptr<RigidFieldCache> m_rigidFields = std::make_unique<RigidFieldCache>();
    // The points per direction of the largest rule of a shell of degree `degree`: ShellPartInput::pointsPerDirection,
    // or 2 degree + 4.
    [[nodiscard]] std::size_t largestPoints(std::size_t degree) const
    {
        return m_input.pointsPerDirection > 0 ? m_input.pointsPerDirection : shellPointsPerDirection(degree);
    }

    bool m_usable = false;
    std::vector<ShellPartProblem> m_problems;
    SpaceVector m_mapOrigin{};
    MeshReadingInput m_reading;
    Topology m_topology;
    // The shells without their tables and matrices.
    std::vector<ShellElementData> m_shells;
    // The shells of each grid with their corner there, by increasing shell (shellsAt): the mean rotation of a grid
    // asks them, and a scan of every shell per grid cost the product of the two counts.
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> m_shellsAtGrid;
    // The points per direction of the rule of the matrices of each shell.
    std::vector<std::size_t> m_ownPoints;
    // The degree of each shell and of each edge of the topology.
    std::vector<std::size_t> m_degrees;
    std::vector<std::size_t> m_edgeDegrees;
    // The interior projection of each reference element of the shells (on the largest rule), by its address: the
    // reference elements are shared and live as long as the program.
    std::map<const ShellReferenceElement*, InteriorProjection> m_projections;
    std::vector<ShellPartEntity> m_entities;
    std::size_t m_unknownCount = 0;
    std::vector<std::optional<LineEdge>> m_lineEdges;
};

} // namespace oos::elements::mixedHybrid
