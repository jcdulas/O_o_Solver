#include "oos/assembly/constraints/GlueConstraints.hpp"

#include "oos/assembly/constraints/GlueSearch.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/math/Mat3.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/elements/core/ElementBatchView.hpp"
#include "oos/elements/core/MatrixKernels.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/elements/shells/ShellSection.hpp"
#include "oos/input/tables/ConnectivityView.hpp"
#include "oos/input/tables/ElementBatch.hpp"
#include "oos/input/tables/PiercingFootprint.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <variant>

namespace oos::assembly
{

namespace
{

constexpr int TRANSLATIONS = 3;
constexpr int COMPONENTS = 6;
constexpr std::uint8_t TRANSLATION_MASK = 0b000111;

// What another constraint does to a DOF.
constexpr std::uint8_t FREE = 0;
constexpr std::uint8_t HELD = 1;      // SPC, GRID PS
constexpr std::uint8_t DEPENDENT = 2; // rigid element, fastener, MPC

// The card whose glue fields (IGLUE, JGLUE, ERROR) a message names, for every card that sets them.
constexpr std::string_view CONTACT_TABLE_CARD = "ContactTable";

// The share of the largest coefficient of a row on the face of an element of a formulation with unknowns besides its
// grid points under which a coefficient is dropped. These coefficients are sums over the points of a rule (the moments
// of the edges and of the interiors) and over the functions of the element under each point, and many of them are zero
// (a function of the primary element that vanishes on the edge a point lies on, a moment the rule makes orthogonal to a
// function); computed, they are rounding errors. On two plates glued face to face cell on cell, of 8 × 6, 12 × 10 and
// 20 × 16 cells, these were 88 % of the terms, all below 1e-11 of the largest of their row, and every other term was
// above 1e-6 of it. Kept, they coupled every dependent DOF to hundreds of others, and the elimination of the dependent
// DOFs filled the matrices (the normal modes of the plates of 20 × 16 cells took 24.7 s, 5.7 s without them, against
// 0.86 s for the plate in one shell). Every DOF these rows name is a length (a grid translation or an unknown of such
// an element, whose functions are dimensionless on its reference element), so the coefficients of a row are of one
// unit, and one dropped weighs less than this share of the largest in its relation. Cells that do not lie on one
// another leave fewer zeros (an edge crosses primary elements whose functions do not vanish on it) and true terms as
// small as the rounding errors (at a point near the line where a function vanishes): on the meshes of
// docs/mixed-hybrid-formulation-spec.md section 5.10, 46 % to 73 % of the terms are dropped and the results move by at
// most 5e-10.
constexpr double ROUND_OFF_SHARE = 1.0e-10;

// The largest magnitude of the values `valueOf` gives for `items`.
template <typename Items, typename ValueOf>
double largestMagnitude(const Items& items, ValueOf valueOf)
{
    double largest = 0.0;
    for (const auto& item : items)
        largest = std::max(largest, std::fabs(valueOf(item)));
    return largest;
}

// One tied point (model-sized: budgeted, so trivially copyable).
struct GlueRecord
{
    std::int32_t pairIndex = 0;
    std::int32_t pointRow = 0; // grid row of the secondary point
    std::int32_t facePointCount = 0;
    std::array<std::int32_t, MAX_GLUE_FACE_POINTS> faceRows{}; // −1 for an absent mid-side point
    std::array<double, MAX_GLUE_FACE_POINTS> shapeValues{};
    std::uint8_t componentMask = 0; // bit c − 1: component c of the point is tied
    // The face is that of a shell of the ClassicFormulation: the point follows the normal fibre of the shell at the
    // tied point (GlueConstraints.hpp, "the tie"), with:
    std::uint8_t readsShell = 0;
    base::Vec3 normal; // n, the unit normal of the face at the tied point
    base::Vec3 arm;    // from the tied point of the face to the secondary point (to the middle surface of its shell
                       // when the point reads its own rotation)
    // w_i: the rotation of the sheet in its plane at the tied point, ω = Σ w_i·u_i (u_i in the basic system)
    std::array<base::Vec3, MAX_GLUE_FACE_POINTS> turn{};
    // The secondary point is a grid point of a shell, and the point tied is one of the fibre of that shell: its motion
    // is u_s − θ_s × ownArm, ownArm the way from it to the grid point. On a face that has no rotation (that of a solid)
    // it is the point that lies on the face; on the face of a shell, the point of the middle surface of an offset
    // shell. θ_s is the rotation of the grid point in the ClassicFormulation, that of the fibre of the shell in a
    // formulation with unknowns besides its grid points (FormulationModel::fibreRotationAt).
    std::uint8_t readsOwnRotation = 0;
    base::Vec3 ownArm;
};

// One face of a row of contactNodePairs, keyed by its pair (sorted, then made distinct).
struct FaceKey
{
    std::int32_t pairIndex = 0;
    std::int32_t pointCount = 0;
    std::array<std::int32_t, MAX_GLUE_FACE_POINTS> gridIds{};
    std::int32_t elementId = 0; // the element the face is of (0: not given); not part of the key

    [[nodiscard]] auto tie() const { return std::tie(pairIndex, pointCount, gridIds); }
};

// One candidate secondary point of a row, keyed by its pair.
struct PointKey
{
    std::int32_t pairIndex = 0;
    std::int32_t nodeId = 0;
};

// Why a candidate point is not tied although a face takes it, per glued pair.
enum class LeftOut : std::size_t
{
    Constrained,
    GluedTwice,
    Loop
};
constexpr std::size_t LEFT_OUT_REASONS = 3;

struct PairTally
{
    std::array<std::int64_t, LEFT_OUT_REASONS> counts{};
    std::array<std::int32_t, LEFT_OUT_REASONS> firstPoint{};
    std::string firstConstraint;      // what holds the first constrained point
    std::int64_t partlyTiedCount = 0; // points of which some components keep another constraint
    std::int32_t firstPartlyTied = 0;
    std::string firstPartConstraint;
    std::int64_t invalidFaceCount = 0; // faces that cannot interpolate
    std::string firstInvalidFace;
    std::int64_t unknownPointCount = 0; // candidate grid points the model does not define
    std::int32_t firstUnknownPoint = 0;
    std::int32_t firstOutside = 0;     // the first point no face takes
    double firstOutsideDistance = 0.0; // its distance to the nearest face looked at (infinity: none near)
    double largestGap = 0.0;           // the largest distance from a tied point to its face
    std::int32_t largestGapPoint = 0;
    std::int64_t gapFollowedCount = 0; // tied points off their faces that follow the rotation of a shell
    std::int64_t offsetSlipCount = 0;  // tied points of offset shells that slip ("glue-offset-secondary")
    double largestOffset = 0.0;        // of these points
    std::int32_t largestOffsetPoint = 0;

    void leaveOut(LeftOut reason, std::int32_t nodeId)
    {
        const auto r = static_cast<std::size_t>(reason);
        if (counts[r]++ == 0)
            firstPoint[r] = nodeId;
    }
};

// Calls visit(begin, end) for the rows of each rigid element of the table (one elementId, contiguous).
template <typename Visit>
void forEachRigidElement(const input::RigidTable& table, Visit visit)
{
    const std::span<const std::int32_t> elementIds = table.ids();
    std::int64_t begin = 0;
    while (begin < table.rowCount())
    {
        std::int64_t end = begin + 1;
        while (end < table.rowCount() &&
               elementIds[static_cast<std::size_t>(end)] == elementIds[static_cast<std::size_t>(begin)])
            ++end;
        visit(begin, end);
        begin = end;
    }
}

// What the other constraints of the subcase do to each g-set DOF (FREE, HELD, DEPENDENT).
base::BudgetedBuffer<std::uint8_t> constraintStates(const GlueContext& context, const DofMap& dofMap,
                                                    base::MemoryBudget& budget)
{
    base::BudgetedBuffer<std::uint8_t> states(budget, static_cast<std::size_t>(dofMap.gSetSize()),
                                              "glue: constrained DOFs");
    for (const base::DofIndex dof : context.spcDofs)
        states[static_cast<std::size_t>(dof)] = HELD;
    for (const base::DofIndex dof : context.permanentDofs)
        states[static_cast<std::size_t>(dof)] = HELD;
    if (context.mpc != nullptr)
        for (std::size_t i = 0; i < context.mpc->size(); ++i)
            states[static_cast<std::size_t>(context.mpc->dependentDof(i))] = DEPENDENT;
    if (context.fasteners != nullptr)
        for (std::size_t i = 0; i < context.fasteners->rowCount(); ++i)
            states[static_cast<std::size_t>(context.fasteners->dependentDof(i))] = DEPENDENT;
    if (context.rigidElements != nullptr)
    {
        // The rigid elements' dependents as RigidElimination will take them (their problems are reported there).
        const RigidElementEquations equations(dofMap);
        LocalConstraintRows local;
        base::DiagnosticSink scratch;
        forEachRigidElement(*context.rigidElements,
                            [&](std::int64_t begin, std::int64_t end)
                            {
                                if (!equations.build(*context.rigidElements, begin, end, local, scratch))
                                    return;
                                for (const base::DofIndex dof : local.dependents)
                                    states[static_cast<std::size_t>(dof)] = DEPENDENT;
                            });
    }
    return states;
}

ConstraintSource sourceOfCard(std::string_view card)
{
    return card == "ContactPair" ? ConstraintSource::ContactPair : ConstraintSource::ContactTable;
}

base::Diagnostic pairDiagnostic(base::Severity severity, std::string code, const GluedPair& pair, std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.severity = severity;
    diagnostic.code = std::move(code);
    diagnostic.card = pair.card;
    diagnostic.id = pair.tableId;
    diagnostic.message = std::move(message);
    return diagnostic;
}

std::string pairName(const GluedPair& pair)
{
    return base::concatenate({"the glued pair of bodies ", std::to_string(pair.secondaryBody), " (secondary) and ",
                              std::to_string(pair.primaryBody), " (primary) of ", pair.table});
}

// The GlueFace of a face key, or why it cannot interpolate: a number of points other than 3, 4, 6, 8 (a
// SlidelineSegments segment has 2), an absent corner, a grid point the model does not define, coincident corners.
std::variant<GlueFace, std::string> glueFaceOf(const FaceKey& key, const DofMap& dofMap)
{
    if (key.pointCount == 2)
        return std::string("a segment of a SlidelineSegments line, which the tie of a surface does not take");
    if (key.pointCount != 3 && key.pointCount != 4 && key.pointCount != 6 && key.pointCount != 8)
        return base::concatenate(
            {"expected a face of 3, 4, 6 or 8 grid points, found ", std::to_string(key.pointCount)});
    const std::span<const std::int32_t> grids(key.gridIds.data(), static_cast<std::size_t>(key.pointCount));
    if (const auto shape = input::faceShapeFunctions(grids, 0.0, 0.0); std::holds_alternative<std::string>(shape))
        return std::get<std::string>(shape);
    GlueFace face;
    face.pointCount = key.pointCount;
    face.gridIds = key.gridIds;
    for (std::size_t k = 0; k < grids.size(); ++k)
    {
        if (grids[k] == 0)
            continue; // an absent mid-side point (never a corner: checked above)
        const std::optional<std::int32_t> row = dofMap.points().findGrid(grids[k]);
        if (!row)
            return base::concatenate({"its grid point ", std::to_string(grids[k]), " is not in the model"});
        face.positions[k] = dofMap.positionInBasic(*row);
    }
    const std::size_t corners = face.cornerCount();
    for (std::size_t a = 0; a < corners; ++a)
        for (std::size_t b = a + 1; b < corners; ++b)
            if (!(base::norm(face.positions[a] - face.positions[b]) > 0.0))
                return std::string("two of its corners are at the same place");
    return face;
}

// The IDs of the shell elements of the model, sorted (4 bytes per shell: budgeted).
base::BudgetedBuffer<std::int32_t> shellElementIds(const input::ModelSnapshot& snapshot, base::MemoryBudget& budget)
{
    std::size_t count = 0;
    for (const std::string_view card : input::PIERCED_SHELL_CARDS)
        if (const input::ElementBatch* batch = snapshot.findElementBatch(card))
            count += batch->ids().size();
    base::BudgetedBuffer<std::int32_t> ids(budget, count, "glue: shell elements");
    std::size_t filled = 0;
    for (const std::string_view card : input::PIERCED_SHELL_CARDS)
        if (const input::ElementBatch* batch = snapshot.findElementBatch(card))
            for (const std::int32_t id : batch->ids())
                ids[filled++] = id;
    std::sort(ids.data(), ids.data() + filled);
    return ids;
}

// Where the material of a shell is across it: half its thickness, and the distance from the reference surface its grid
// points describe to its middle surface, along its normal (the offset of the element plus that of its laminate).
struct ShellSkin
{
    std::int32_t elementId = 0;
    double halfThickness = 0.0;
    double offset = 0.0;
};

// The skins of the shells of the model (PIERCED_SHELL_CARDS), by element and by grid point: two sheets laid on one
// another touch with their middle surfaces the sum of their half thicknesses apart (the distance the contact search of
// the model measures).
struct ShellSkins
{
    std::vector<ShellSkin> byElement;        // sorted by element ID; bounded by the shells
    std::vector<double> halfThicknessByGrid; // the largest of the shells at each grid point, by grid row
    // The way from each grid point to the middle surface of its shells, in the basic system: the mean of theirs by
    // their areas, as the contact search of the model takes it. Empty when no shell has an offset.
    std::vector<base::Vec3> offsetByGrid;
    double largestHalfThickness = 0.0; // of halfThicknessByGrid
    double largestOffset = 0.0;        // the largest length of offsetByGrid

    [[nodiscard]] ShellSkin ofElement(std::int32_t elementId) const
    {
        const auto found = std::lower_bound(byElement.begin(), byElement.end(), elementId,
                                            [](const ShellSkin& skin, std::int32_t id) { return skin.elementId < id; });
        return found != byElement.end() && found->elementId == elementId ? *found : ShellSkin{};
    }
    [[nodiscard]] base::Vec3 offsetAt(std::int32_t gridRow) const
    {
        return offsetByGrid.empty() ? base::Vec3{} : offsetByGrid[static_cast<std::size_t>(gridRow)];
    }
    // How far from its grid point the surface of a shell may be.
    [[nodiscard]] double reach() const noexcept { return largestHalfThickness + largestOffset; }
};

// Fills ShellSkins::offsetByGrid from the skins of the elements.
void averageOffsetsByGrid(const input::ModelSnapshot& snapshot, const DofMap& dofMap, ShellSkins& skins)
{
    const auto gridCount = static_cast<std::size_t>(dofMap.gridCount());
    skins.offsetByGrid.assign(gridCount, base::Vec3{});
    std::vector<double> areas(gridCount, 0.0);
    for (const std::string_view card : input::PIERCED_SHELL_CARDS)
    {
        const input::ElementBatch* batch = snapshot.findElementBatch(card);
        if (batch == nullptr || !batch->hasNodeRows())
            continue;
        const input::ConnectivityView nodeRows = batch->nodeRows();
        for (std::int64_t row = 0; row < batch->rowCount(); ++row)
        {
            const std::span<const std::int32_t> nodes = nodeRows[row];
            const std::size_t corners = nodes.size() == 3 || nodes.size() == 6 ? 3 : 4;
            const auto isAbsent = [&](std::int32_t node)
            { return node < 0 || static_cast<std::size_t>(node) >= gridCount; };
            if (nodes.size() < corners || std::any_of(nodes.begin(), nodes.begin() + corners, isAbsent))
                continue;
            const auto position = [&](std::size_t corner) { return dofMap.positionInBasic(nodes[corner]); };
            // The normal times the area: half the product of two sides of a triangle, of the diagonals of a
            // quadrilateral.
            const base::Vec3 normalByArea =
                corners == 3 ? 0.5 * base::cross(position(1) - position(0), position(2) - position(0))
                             : 0.5 * base::cross(position(2) - position(0), position(3) - position(1));
            const double area = base::norm(normalByArea);
            const double offset = skins.ofElement(batch->ids()[static_cast<std::size_t>(row)]).offset;
            for (const std::int32_t node : nodes)
            {
                if (isAbsent(node))
                    continue; // a mid-side point left out
                skins.offsetByGrid[static_cast<std::size_t>(node)] =
                    skins.offsetByGrid[static_cast<std::size_t>(node)] + offset * normalByArea;
                areas[static_cast<std::size_t>(node)] += area;
            }
        }
    }
    for (std::size_t g = 0; g < gridCount; ++g)
        if (areas[g] > 0.0)
        {
            skins.offsetByGrid[g] = skins.offsetByGrid[g] / areas[g];
            skins.largestOffset = std::max(skins.largestOffset, base::norm(skins.offsetByGrid[g]));
        }
}

// The offset of a shell under this share of its thickness is the rounding of the sum of its plies: a laminate centred on
// its grid points is glued as one that has no offset.
constexpr double ROUNDED_OFFSET_SHARE = 1.0e-12;

// The skins of the shells. The thickness of a shell is the mean of its corners (a corner as given, a fraction of T
// under TFLAG 1, T when blank) where its card gives them, else T; nothing for a shell whose section the element itself
// refuses (it reports why).
ShellSkins shellSkinsOf(const input::ModelSnapshot& snapshot, const DofMap& dofMap, base::MemoryBudget& budget)
{
    ShellSkins result;
    const auto gridCount = static_cast<std::size_t>(dofMap.gridCount());
    result.halfThicknessByGrid.assign(gridCount, 0.0);
    bool hasOffset = false;
    const elements::SnapshotIndex index(snapshot, budget);
    for (const std::string_view card : input::PIERCED_SHELL_CARDS)
    {
        const input::ElementBatch* batch = snapshot.findElementBatch(card);
        if (batch == nullptr)
            continue;
        const elements::ElementBatchView view(*batch, index);
        const elements::ShellSectionColumns columns(view);
        const base::ContractReader& reader = view.columns();
        const bool hasCorners = reader.hasColumn("cornerThickness") && reader.hasColumn("thicknessFlag");
        const std::span<const std::int32_t> flags =
            hasCorners ? reader.values<std::int32_t>("thicknessFlag") : std::span<const std::int32_t>();
        const base::FixedListView<double> corners =
            hasCorners ? reader.fixedLists<double>("cornerThickness") : base::FixedListView<double>();
        const std::span<const double> offsets = reader.values<double>("offset", base::NullPolicy::Allow);
        const base::ValidityView isOffsetGiven = reader.validity("offset");
        const std::span<const std::int32_t> ids = batch->ids();
        const bool hasNodeRows = batch->hasNodeRows();
        const input::ConnectivityView nodeRows = hasNodeRows ? batch->nodeRows() : input::ConnectivityView();
        for (std::int64_t row = 0; row < batch->rowCount(); ++row)
        {
            const elements::Resolution<elements::ShellSection> section =
                elements::resolveShellSection(view, columns, row);
            if (!section || !section.required().hasThickness)
                continue;
            const double nominal = section.required().thickness;
            double thickness = nominal;
            if (hasCorners && section.required().laminate == nullptr)
            {
                const std::int32_t flag = flags[static_cast<std::size_t>(row)];
                double sum = 0.0;
                std::size_t count = 0;
                for (const double corner : corners[row])
                {
                    sum += corner < 0.0 ? nominal : (flag == 1 ? corner * nominal : corner);
                    ++count;
                }
                if (count > 0)
                    thickness = sum / static_cast<double>(count);
            }
            if (!(thickness > 0.0))
                continue;
            const double half = 0.5 * thickness;
            const double elementOffset = isOffsetGiven.isValid(row) ? offsets[static_cast<std::size_t>(row)] : 0.0;
            const double sum = elementOffset + section.required().middleOffset();
            const double offset = std::fabs(sum) > ROUNDED_OFFSET_SHARE * thickness ? sum : 0.0;
            hasOffset = hasOffset || offset != 0.0;
            result.byElement.push_back({ids[static_cast<std::size_t>(row)], half, offset});
            if (!hasNodeRows)
                continue;
            for (const std::int32_t gridRow : nodeRows[row])
                if (gridRow >= 0 && static_cast<std::size_t>(gridRow) < gridCount)
                {
                    double& atGrid = result.halfThicknessByGrid[static_cast<std::size_t>(gridRow)];
                    atGrid = std::max(atGrid, half);
                    result.largestHalfThickness = std::max(result.largestHalfThickness, atGrid);
                }
        }
    }
    std::sort(result.byElement.begin(), result.byElement.end(),
              [](const ShellSkin& a, const ShellSkin& b) { return a.elementId < b.elementId; });
    if (hasOffset)
        averageOffsetsByGrid(snapshot, dofMap, result);
    return result;
}

// How far from a face a point may be and still be tied: the tolerances, and how far the surfaces of the shells on
// either side are from their grid points.
double searchRadiusOf(std::span<const GlueFace> faces, const GlueTolerances& tolerances, const ShellSkins& skins)
{
    double faceReach = 0.0;
    for (const GlueFace& face : faces)
        faceReach = std::max(faceReach, face.halfThickness + std::fabs(face.offset));
    return tolerances.position + tolerances.inPlane + faceReach + skins.reach();
}

// What a tie reads of the motion of a primary face of a formulation with unknowns besides its grid points: that of its
// surface too under a point that may be off its shell (an offset shell, a shell on the face of a solid).
elements::FormulationModel::FaceRotation rotationToRead(bool isOfShell, const GlueFace& face, base::Vec3 offset)
{
    using Rotation = elements::FormulationModel::FaceRotation;
    const bool isOnSolid = face.halfThickness == 0.0;
    return isOfShell && (isOnSolid || base::norm(offset) > 0.0) ? Rotation::OfShellsAndSurface : Rotation::OfShellsOnly;
}

// The way from the point of a shell that a face holds to the reference point `position` of the shell, when they are
// apart (zero otherwise): on the face of a shell that point is on the middle surface of the shell, `offset` away; on
// the face of a solid, which has no rotation to carry a point off it, it is the one on the face.
base::Vec3 ownArmOf(const elements::FormulationModel::PointMotion& motion, base::Vec3 position, base::Vec3 offset,
                    double tolerance)
{
    if (!motion.surface)
        return {};
    const base::Vec3 arm = motion.point ? (-1.0) * offset : position - motion.surface->point;
    return base::norm(arm) > tolerance ? arm : base::Vec3{};
}

// Whether the grid point of an offset shell is farther from the surface its shell is glued by than its middle surface
// is. `offset`: from the grid point to the middle surface; `toFace`: from there to the middle surface of the face.
bool isBeyondSkin(base::Vec3 offset, double halfThickness, base::Vec3 toFace, double tolerance)
{
    const double distance = base::norm(toFace);
    const base::Vec3 toSkin = distance > 0.0 ? (halfThickness / distance) * toFace : base::Vec3{};
    return base::norm(offset + toSkin) > halfThickness + tolerance;
}

// Fills what a record reads of a shell face at its tied point (GlueRecord): the normal n = x_,ξ × x_,η, the arm to
// the secondary point, and the vectors w_i of the rotation of the sheet in its plane,
//     ω = ½·n·(∇ × u) = Σ_i w_i·u_i,   w_i = ½·n × ∇N_i,   ∇N_i = N_i,ξ·a¹ + N_i,η·a²,
// a¹, a² the contravariant vectors of the tangents (a^α·x_,β = δ_αβ, in the tangent plane). False for a face whose
// tangents are parallel there (no normal).
bool readShellFace(GlueRecord& record, const GlueFace& face, FaceCoordinates at, base::Vec3 secondaryPoint)
{
    const input::FaceShapeDerivatives d = input::faceShapeDerivatives(face.grids(), at.xi, at.eta);
    base::Vec3 alongXi;
    base::Vec3 alongEta;
    for (std::size_t k = 0; k < static_cast<std::size_t>(face.pointCount); ++k)
    {
        alongXi = alongXi + d.dXi[k] * face.positions[k];
        alongEta = alongEta + d.dEta[k] * face.positions[k];
    }
    const base::Vec3 across = base::cross(alongXi, alongEta);
    const double area = base::norm(across);
    if (!(area > 0.0))
        return false;
    record.normal = across / area;
    record.arm = secondaryPoint - face.pointAt(at);
    // a¹ = (x_,η × n) / (x_,ξ·(x_,η × n)),   a² = (n × x_,ξ) / (x_,η·(n × x_,ξ)): both denominators are the area
    const base::Vec3 first = base::cross(alongEta, record.normal) / area;
    const base::Vec3 second = base::cross(record.normal, alongXi) / area;
    for (std::size_t k = 0; k < static_cast<std::size_t>(face.pointCount); ++k)
        record.turn[k] = 0.5 * base::cross(record.normal, d.dXi[k] * first + d.dEta[k] * second);
    record.readsShell = 1;
    return true;
}

// The mean of the distances from the points of the faces to the nearest point of the same face.
double faceSpacing(std::span<const GlueFace> faces)
{
    double total = 0.0;
    std::size_t count = 0;
    for (const GlueFace& face : faces)
        for (std::size_t a = 0; a < static_cast<std::size_t>(face.pointCount); ++a)
        {
            double nearest = std::numeric_limits<double>::infinity();
            for (std::size_t b = 0; b < static_cast<std::size_t>(face.pointCount); ++b)
                if (a != b && face.gridIds[a] != 0 && face.gridIds[b] != 0)
                    nearest = std::min(nearest, base::norm(face.positions[a] - face.positions[b]));
            if (std::isfinite(nearest))
            {
                total += nearest;
                ++count;
            }
        }
    return count > 0 ? total / static_cast<double>(count) : 0.0;
}

// GluedPairReport::secondarySpacing of every pair. `surfaceOf`: the pair (its index + 1) of each grid point of a glued
// surface.
void measureSecondarySpacing(const input::ModelSnapshot& snapshot, const DofMap& dofMap,
                             std::span<const std::int32_t> surfaceOf, std::vector<GluedPairReport>& pairs,
                             base::MemoryBudget& budget)
{
    base::BudgetedBuffer<double> nearest(budget, surfaceOf.size(), "glue: spacing of the secondary points");
    std::fill_n(nearest.data(), nearest.size(), std::numeric_limits<double>::infinity());
    for (const input::ElementBatch& batch : snapshot.elementBatches())
    {
        if (!batch.hasNodeRows())
            continue;
        const input::ConnectivityView rows = batch.nodeRows();
        for (std::int64_t row = 0; row < rows.size(); ++row)
        {
            const std::span<const std::int32_t> nodes = rows[row];
            for (std::size_t a = 0; a < nodes.size(); ++a)
            {
                const auto first = static_cast<std::size_t>(nodes[a]);
                if (nodes[a] < 0 || first >= surfaceOf.size() || surfaceOf[first] == 0)
                    continue;
                for (std::size_t b = a + 1; b < nodes.size(); ++b)
                {
                    const auto second = static_cast<std::size_t>(nodes[b]);
                    if (nodes[b] < 0 || second >= surfaceOf.size() || surfaceOf[second] != surfaceOf[first])
                        continue;
                    const double distance =
                        base::norm(dofMap.positionInBasic(nodes[a]) - dofMap.positionInBasic(nodes[b]));
                    if (!(distance > 0.0))
                        continue; // the two points of a spring at one place
                    nearest[first] = std::min(nearest[first], distance);
                    nearest[second] = std::min(nearest[second], distance);
                }
            }
        }
    }
    std::vector<std::int64_t> counts(pairs.size(), 0); // bounded by the pairs of one contact table
    for (std::size_t g = 0; g < surfaceOf.size(); ++g)
        if (std::isfinite(nearest[g]))
        {
            const auto p = static_cast<std::size_t>(surfaceOf[g] - 1);
            pairs[p].secondarySpacing += nearest[g];
            ++counts[p];
        }
    for (std::size_t p = 0; p < pairs.size(); ++p)
        if (counts[p] > 0)
            pairs[p].secondarySpacing /= static_cast<double>(counts[p]);
}

// The diagnostics of one pair once its points are processed. The glue fields are named by their keywords (`names`);
// the fields of a contact table stand for those of every card that sets them.
void reportPair(const GluedPairReport& report, const PairTally& tally, base::EntityId subcase,
                base::DiagnosticSink& sink)
{
    const GluedPair& pair = report.pair;
    const std::string glueOptionLabel = std::string("GlueOption");
    const auto count = [&](LeftOut reason) { return tally.counts[static_cast<std::size_t>(reason)]; };
    const auto first = [&](LeftOut reason)
    { return std::to_string(tally.firstPoint[static_cast<std::size_t>(reason)]); };
    if (tally.invalidFaceCount > 0)
        sink.report(pairDiagnostic(
            base::Severity::Error, "invalid-contact-face", pair,
            base::concatenate({pairName(pair), ": ", std::to_string(tally.invalidFaceCount),
                               " faces of the primary surface (contactNodePairs) cannot tie a grid point; the "
                               "first: ",
                               tally.firstInvalidFace,
                               "; glue the bodies by the faces of shells or solids, or take the snapshot again"})));
    if (tally.unknownPointCount > 0)
        sink.report(pairDiagnostic(
            base::Severity::Error, "invalid-contact-node-pair", pair,
            base::concatenate({pairName(pair), ": ", std::to_string(tally.unknownPointCount),
                               " grid points of the secondary surface (contactNodePairs) are not in the model (the "
                               "first, ",
                               std::to_string(tally.firstUnknownPoint),
                               "); the contact tables do not belong to this model: take the snapshot again"})));
    if (report.outsidePointCount > 0)
    {
        const std::string distance =
            std::isfinite(tally.firstOutsideDistance)
                ? base::concatenate({"at ", std::to_string(tally.firstOutsideDistance), " from the nearest face"})
                : std::string("with no face near");
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glue-points-outside-tolerance", pair,
            base::concatenate({pairName(pair), ": ", std::to_string(report.outsidePointCount), " of the ",
                               std::to_string(report.candidatePointCount),
                               " grid points of the secondary surface near the primary surface are not tied: no "
                               "primary face is within the position tolerance ",
                               std::to_string(report.positionTolerance),
                               " (orthogonal distance) and the in-plane "
                               "tolerance ",
                               std::to_string(report.inPlaneTolerance), " (the first, grid point ",
                               std::to_string(tally.firstOutside), ", ", distance,
                               "); give the pair an ERROR to tie farther points"})));
    }
    std::string leftOut;
    if (count(LeftOut::Constrained) > 0)
        leftOut.append(base::concatenate({std::to_string(count(LeftOut::Constrained)),
                                          " already dependent or held by another constraint (the first, grid point ",
                                          first(LeftOut::Constrained), ", by ", tally.firstConstraint, ")"}));
    if (count(LeftOut::GluedTwice) > 0)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glue-point-twice", pair,
            base::concatenate({pairName(pair), ": ", std::to_string(count(LeftOut::GluedTwice)),
                               " grid points are tied by an earlier pair already (the first, grid point ",
                               first(LeftOut::GluedTwice),
                               "); a DOF is dependent once only: the earlier tie is kept"})));
    if (count(LeftOut::Loop) > 0)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glue-dependency-cycle", pair,
            base::concatenate({pairName(pair), ": the glue equations of ", std::to_string(count(LeftOut::Loop)),
                               " grid points would close a loop of dependencies (the first, grid point ",
                               first(LeftOut::Loop),
                               ", depends through the faces it meets on itself): they are not tied; glue the bodies "
                               "one way only"})));
    if (!leftOut.empty())
        sink.report(
            pairDiagnostic(base::Severity::Warning, "glue-points-left-out", pair,
                           base::concatenate({pairName(pair), " in subcase ", std::to_string(subcase),
                                              ": grid points of the secondary surface left out of the glue: ", leftOut,
                                              "; the other constraint keeps them; check that this is meant"})));
    if (tally.partlyTiedCount > 0)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glue-components-left", pair,
            base::concatenate({pairName(pair), " in subcase ", std::to_string(subcase), ": ",
                               std::to_string(tally.partlyTiedCount),
                               " grid points of the secondary surface have components held or dependent already (the "
                               "first, grid point ",
                               std::to_string(tally.firstPartlyTied), ", by ", tally.firstPartConstraint,
                               "): those components keep their constraint, the others are tied"})));
    if (pair.asksForRotations() && report.tiedPointCount > report.rotationTiedPointCount)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glue-rotations-not-tied", pair,
            base::concatenate({pairName(pair), ": ", glueOptionLabel, " ", std::to_string(pair.glueOption),
                               " asks for a glue of the shell rotations too; ",
                               std::to_string(report.tiedPointCount - report.rotationTiedPointCount), " of the ",
                               std::to_string(report.tiedPointCount),
                               " tied grid points have their translations tied only: the rotations are tied to the "
                               "rotation of a shell (those of the grid point in the ClassicFormulation, that of the "
                               "edges between tied grid points in a formulation with unknowns along its edges), and "
                               "their face is not one (the face of a solid), no edge joins them to another tied grid "
                               "point, or their rotations are held or dependent already. There a moment passes "
                               "through tie forces at points apart, not at a single line of points"})));
    // A gap is followed where the face is a shell: only the points that do not follow it are reported.
    if (tally.largestGap > 0.0)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glue-gap-kept", pair,
            base::concatenate({pairName(pair), ": tied grid points lie off their faces, the largest by ",
                               std::to_string(tally.largestGap), " (grid point ", std::to_string(tally.largestGapPoint),
                               "), on faces that have no rotation (solids); O_o_Solver never moves a grid point, so "
                               "the gap is kept: a rigid rotation of the bodies strains the glue by the rotation "
                               "times the gap"})));
    if (tally.offsetSlipCount > 0)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glue-offset-secondary", pair,
            base::concatenate({pairName(pair), ": ", std::to_string(tally.offsetSlipCount),
                               " tied grid points of offset shells are farther from the glued surface than the middle "
                               "of their shell (the largest offset, ",
                               base::formatReal(tally.largestOffset), ", at grid point ",
                               std::to_string(tally.largestOffsetPoint),
                               "), and another relation of the model makes their rotations dependent (a rigid element, "
                               "a multipoint constraint), so that the tie holds these grid points instead of the "
                               "middle of the shell: it slips on the other surface by the offset times the difference "
                               "of their rotations, and the joint is too soft; free these rotations, make the other "
                               "body the secondary one, or give the shell grid points on its middle surface"})));
    if (report.primarySpacing > 0.0 &&
        report.secondarySpacing > GlueConstraints::COARSE_SECONDARY_RATIO * report.primarySpacing)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glue-coarse-secondary", pair,
            base::concatenate(
                {pairName(pair), ": the grid points of the secondary surface are ",
                 base::formatReal(report.secondarySpacing), " apart, ",
                 base::formatReal(report.secondarySpacing / report.primarySpacing),
                 " times those of the primary surface (", base::formatReal(report.primarySpacing),
                 "): the glue holds the primary surface at the secondary points only and gives way "
                 "between them (two plates glued face to face lose up to 17 % of their first frequency "
                 "at a ratio of 2, 26 % at 3, a stack of three plates more); make the body of the finer "
                 "mesh the secondary one, or glue by an interface layer (GlueMethod = InterfaceLayer)"})));
    if (report.tiedPointCount > 0 && report.tiedPointCount <= 2 && report.rotationTiedPointCount == 0)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glued-pair-hinge", pair,
            base::concatenate({pairName(pair), " in subcase ", std::to_string(subcase), " ties ",
                               std::to_string(report.tiedPointCount),
                               " grid points by their translations only: the bodies can turn about the line through "
                               "them (a mechanism the grid point singularity processor reports, never hidden by a "
                               "stiffness)"})));
    if (report.tiedPointCount == 0 && report.candidatePointCount == 0)
        sink.report(pairDiagnostic(
            base::Severity::Warning, "glued-pair-ties-nothing", pair,
            base::concatenate({pairName(pair), " in subcase ", std::to_string(subcase),
                               ": contactNodePairs gives no grid point of the secondary surface near the primary "
                               "surface; nothing is tied (the tie goes from the secondary body to the primary one "
                               "only): check the bodies and their order in the table"})));
    std::string parameters = base::concatenate({glueOptionLabel, " ", std::to_string(pair.glueOption)});
    if (!pair.glueOptionSource.empty())
        parameters.append(" (").append(pair.glueOptionSource).append(")");
    if (pair.glueSeparation != 0)
        parameters.append(", ")
            .append(std::string("GlueSeparationOption"))
            .append(" ")
            .append(std::to_string(pair.glueSeparation))
            .append(" (permanent)");
    const std::string tolerance =
        pair.errorTolerance && *pair.errorTolerance > 0.0
            ? base::concatenate(
                  {std::string("ContactDistanceTolerance"), " ", std::to_string(report.positionTolerance)})
            : base::concatenate({std::to_string(report.positionTolerance), ", 2.5 % of the typical element size ",
                                 std::to_string(report.typicalElementSize)});
    sink.report(pairDiagnostic(
        base::Severity::Information, "glued-pair", pair,
        base::concatenate({pairName(pair),
                           " in subcase ",
                           std::to_string(subcase),
                           ", ",
                           parameters,
                           ", position tolerance ",
                           tolerance,
                           ": ",
                           std::to_string(report.tiedPointCount),
                           " grid points tied by their translations (",
                           std::to_string(report.rotationTiedPointCount),
                           " by their rotations too, ",
                           std::to_string(tally.gapFollowedCount),
                           " off their faces following the rotation of a shell) to ",
                           std::to_string(report.faceCornerCount),
                           " face corners (mesh ratio ",
                           std::to_string(report.faceCornerCount > 0 ? static_cast<double>(report.tiedPointCount) /
                                                                           static_cast<double>(report.faceCornerCount)
                                                                     : 0.0),
                           "), ",
                           std::to_string(report.outsidePointCount),
                           " outside the tolerance, ",
                           std::to_string(report.leftOutPointCount),
                           " left out, of ",
                           std::to_string(report.candidatePointCount),
                           " candidate points and ",
                           std::to_string(report.primaryFaceCount),
                           " primary faces",
                           report.tiedEdgeCount + report.tiedFaceCount + report.freeBoundaryCount > 0
                               ? base::concatenate({"; ", std::to_string(report.tiedEdgeCount),
                                                    " edges of the glued surface tied along their length (",
                                                    std::to_string(report.rotationTiedEdgeCount),
                                                    " by their rotation too) and ",
                                                    std::to_string(report.tiedFaceCount),
                                                    " faces (the faces of solids, the interiors of shells) over "
                                                    "their extent, ",
                                                    std::to_string(report.freeBoundaryCount),
                                                    " left to their own unknowns (a point of theirs is off the "
                                                    "primary faces)"})
                               : std::string()})));
}

// The rows of the edges and faces `traces` of the glued surface of a pair (those between its grid points that lie on
// a face), with an element formulation that has unknowns along its edges and over its faces (GlueConstraints.hpp,
// "the edges and faces of such a formulation"): appended to `dependents`, `offsets` and `terms`. Counts them in the
// report of the pair and marks in `turnsWithFace` the grid points at the ends of the edges tied by their rotation.
void tieBoundaries(GluedPairReport& report, std::span<const elements::FormulationModel::BoundaryTrace* const> traces,
                   std::span<const GlueFace> faces, const ShellSkins& skins, const DofMap& dofMap,
                   const GlueContext& context, std::span<const std::uint8_t> states, base::MemoryBudget& budget,
                   std::vector<base::DofIndex>& dependents, std::vector<std::int64_t>& offsets,
                   std::vector<ConstraintTerm>& terms, std::span<std::uint8_t> turnsWithFace)
{
    const GlueTolerances tolerances{report.positionTolerance, report.inPlaneTolerance, skins.largestHalfThickness};
    const GlueSearch search(faces, searchRadiusOf(faces, tolerances, skins), budget);
    // A row is summed over the g set: the sums, and the DOFs it reaches.
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    base::BudgetedBuffer<double> sums(budget, gSize, "glue: row of a glued edge");
    base::BudgetedBuffer<std::uint8_t> isReached(budget, gSize, "glue: row of a glued edge");
    std::vector<base::DofIndex> reached; // bounded by one row
    const auto add = [&](const std::vector<elements::FormulationRelationTerm>& rowTerms, double factor)
    {
        if (factor == 0.0)
            return;
        for (const elements::FormulationRelationTerm& term : rowTerms)
        {
            const auto dof = static_cast<std::size_t>(dofMap.dofOf(term.dof));
            if (isReached[dof] == 0)
            {
                isReached[dof] = 1;
                reached.push_back(static_cast<base::DofIndex>(dof));
            }
            sums[dof] += factor * term.coefficient;
        }
    };

    std::vector<elements::FormulationModel::PointMotion> motions; // of the points of one edge
    // The motion of the reference surface of the shell there: u(P) + carry·θ(P) + ownCarry·θ_s, θ_s the rotation of the
    // fibre of the shell (zero ownCarry: its reference point is the one the face holds).
    std::vector<base::Mat3> carries;
    std::vector<base::Mat3> ownCarries;
    for (const elements::FormulationModel::BoundaryTrace* const edge : traces)
    {
        const elements::FormulationModel::BoundaryTrace& trace = *edge;
        // The motion of the primary face under each point of the edge or face; one that leaves the primary faces,
        // or lies on a face no element of the formulation has, keeps its own unknowns.
        motions.clear();
        carries.clear();
        ownCarries.clear();
        bool hasRotation = true;
        // the offset of the shells along the edge or face: the mean of those at its grid points
        base::Vec3 offset{};
        for (const std::int32_t gridRow : trace.gridRows)
            offset = offset + skins.offsetAt(gridRow) / static_cast<double>(trace.gridRows.size());
        for (const base::Vec3& point : trace.points)
        {
            const GlueProjection projection = search.project(point + offset, tolerances);
            if (projection.face < 0)
                break;
            const GlueFace& face = faces[static_cast<std::size_t>(projection.face)];
            const auto count = static_cast<std::size_t>(face.pointCount);
            std::array<std::int32_t, MAX_GLUE_FACE_POINTS> faceRows{};
            for (std::size_t k = 0; k < count; ++k)
                faceRows[k] = face.gridIds[k] == 0 ? -1 : *dofMap.points().findGrid(face.gridIds[k]);
            std::optional<elements::FormulationModel::PointMotion> motion =
                context.formulation->facePointMotion({faceRows.data(), count}, {projection.shape.values.data(), count},
                                                     point, rotationToRead(!trace.fibres.empty(), face, offset));
            if (!motion)
                break;
            hasRotation = hasRotation && motion->point.has_value();
            const base::Vec3 ownArm =
                ownArmOf(*motion, point, offset, GlueConstraints::GLUE_GAP_TOLERANCE * report.typicalElementSize);
            carries.push_back(motion->point ? (-1.0) * elements::crossProductMatrix(point - ownArm - *motion->point)
                                            : base::Mat3{});
            ownCarries.push_back((-1.0) * elements::crossProductMatrix(ownArm));
            motions.push_back(std::move(*motion));
        }
        if (motions.size() != trace.points.size())
        {
            ++report.freeBoundaryCount;
            continue;
        }
        const bool tiesRotation = report.pair.asksForRotations() && hasRotation;
        bool isTied = false;
        bool isTurned = false;
        for (const elements::FormulationModel::BoundaryUnknown& moment : trace.unknowns)
        {
            if (moment.isRotation && !tiesRotation)
                continue;
            const base::DofIndex dependent = dofMap.dofOf(moment.dof);
            if (states[static_cast<std::size_t>(dependent)] != FREE)
                continue; // held by a support or dependent already: it keeps that constraint
            for (std::size_t g = 0; g < motions.size(); ++g)
            {
                const base::Vec3& weight = moment.weights[g];
                if (moment.isRotation)
                {
                    for (std::size_t b = 0; b < 3; ++b)
                        add(motions[g].rows[3 + b], weight[b]);
                    continue;
                }
                // w·(u + carry·θ) = w·u + (carryᵀ·w)·θ
                for (std::size_t b = 0; b < 3; ++b)
                    add(motions[g].rows[b], weight[b]);
                for (std::size_t e = 0; e < 3; ++e)
                    add(motions[g].rows[3 + e],
                        weight[0] * carries[g](0, e) + weight[1] * carries[g](1, e) + weight[2] * carries[g](2, e));
                // w·ownCarry·θ_s, θ_s = rows + followed·Ω
                if (!motions[g].surface)
                    continue;
                const base::Vec3 onFibre = ownCarries[g].transposed() * weight;
                const base::Vec3 onSurface = trace.fibres[g].followed.transposed() * onFibre;
                for (std::size_t e = 0; e < 3; ++e)
                {
                    add(trace.fibres[g].rows[e], onFibre[e]);
                    add(motions[g].surface->rotation[e], onSurface[e]);
                }
            }
            // what the grid points and the edges of a face of solids carry, taken out
            add(moment.terms, 1.0);
            std::sort(reached.begin(), reached.end());
            const double smallest =
                ROUND_OFF_SHARE *
                largestMagnitude(reached, [&](base::DofIndex dof) { return sums[static_cast<std::size_t>(dof)]; });
            for (const base::DofIndex dof : reached)
            {
                const auto at = static_cast<std::size_t>(dof);
                if (std::fabs(sums[at]) > smallest) // a zero is not above it either
                    terms.push_back({dof, sums[at]});
                sums[at] = 0.0;
                isReached[at] = 0;
            }
            reached.clear();
            dependents.push_back(dependent);
            offsets.push_back(static_cast<std::int64_t>(terms.size()));
            isTied = true;
            isTurned = isTurned || moment.isRotation;
        }
        if (isTied)
            ++(trace.gridRows.size() == 2 ? report.tiedEdgeCount : report.tiedFaceCount);
        if (isTurned)
        {
            ++report.rotationTiedEdgeCount;
            for (const std::int32_t gridRow : trace.gridRows)
                turnsWithFace[static_cast<std::size_t>(gridRow)] = 1;
        }
    }
}

// What the interface layer of a model holds, pair by pair, and what it cannot: it is a part of the stiffness, one for
// every subcase, so each subcase must select the contact it was made for.
void reportLayer(const input::GlueLayerTable& layer, const std::vector<GluedPairReport>& pairs,
                 std::optional<base::EntityId> contactId, base::EntityId subcase, base::DiagnosticSink& sink)
{
    if (layer.pairs().empty() && pairs.empty())
        return; // nothing is glued, whatever contact each subcase selects
    if (layer.contactId() && contactId != layer.contactId())
    {
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Error;
        diagnostic.code = "glue-layer-one-contact";
        diagnostic.card = "ContactSelection";
        diagnostic.id = *layer.contactId();
        diagnostic.message = base::concatenate(
            {"the interface layer of the glued contact (", input::GLUE_METHOD_PARAMETER, " = ",
             input::GLUE_METHOD_INTERFACE_LAYER,
             ") belongs to the structure, the same in every subcase: expected subcase ",
             std::to_string(subcase), " to select ContactSelection = ", std::to_string(*layer.contactId()),
             " as the first subcase with a contact does, found ",
             contactId ? std::to_string(*contactId) : std::string("none"),
             "; select one contact for the whole model, or give the model parameter ", input::GLUE_METHOD_PARAMETER,
             " = ", input::GLUE_METHOD_POINT_TIE});
        sink.report(std::move(diagnostic));
        return;
    }
    for (const GluedPairReport& report : pairs)
        for (const input::GlueLayerPair& pair : layer.pairs())
        {
            if (pair.pairRow != report.pair.pairRow)
                continue;
            if (pair.contactCount == 0)
            {
                sink.report(pairDiagnostic(
                    base::Severity::Warning, "glued-pair-ties-nothing", report.pair,
                    base::concatenate({pairName(report.pair), " in subcase ", std::to_string(subcase),
                                       ": no face nor free edge of one body lies within the position tolerance ",
                                       base::formatReal(pair.tolerances.position),
                                       " of a face of the other; nothing is glued: check the bodies, or give the "
                                       "pair a larger ContactDistanceTolerance"})));
                continue;
            }
            sink.report(pairDiagnostic(
                base::Severity::Information, "glued-pair", report.pair,
                base::concatenate(
                    {pairName(report.pair), " in subcase ", std::to_string(subcase),
                     ", held by an interface layer, position tolerance ", base::formatReal(pair.tolerances.position),
                     ": ", std::to_string(pair.contactCount), " pairs of faces that meet, over an area of ",
                     base::formatReal(pair.faceArea), " between faces and ", base::formatReal(pair.edgeArea),
                     " under edges of shells; mean side of the faces ", base::formatReal(pair.cellSizes[0]),
                     " (secondary) and ", base::formatReal(pair.cellSizes[1]), " (primary)"})));
        }
}

} // namespace

GlueConstraints::GlueConstraints(const input::ModelSnapshot& snapshot, std::optional<base::EntityId> contactId,
                                 base::EntityId subcase, const DofMap& dofMap, const GlueContext& context,
                                 base::MemoryBudget& budget, base::DiagnosticSink& sink)
{
    for (GluedPair& pair : selectGluedPairs(snapshot, contactId, subcase, sink))
    {
        GluedPairReport report;
        report.pair = std::move(pair);
        m_pairs.push_back(std::move(report));
    }
    if (const input::GlueLayerTable* layer = snapshot.glueLayer())
    {
        // The interface layer holds the pairs by its elements: nothing is tied here.
        reportLayer(*layer, m_pairs, contactId, subcase, sink);
        m_pairs.clear();
        return;
    }
    if (m_pairs.empty())
        return;
    const input::ContactTable& contact = snapshot.contact();
    std::vector<PairTally> tallies(m_pairs.size());

    // 1. The surfaces of each pair from contactNodePairs: the distinct secondary grid points of the rows searched
    //    from the secondary body, the distinct faces of those rows (GlueConstraints.hpp, "the surfaces").
    std::map<std::tuple<std::string_view, std::int32_t, std::int32_t>, std::int32_t> pairOf;
    for (std::size_t p = 0; p < m_pairs.size(); ++p)
        pairOf.emplace(std::make_tuple(std::string_view(m_pairs[p].pair.table), m_pairs[p].pair.secondaryBody,
                                       m_pairs[p].pair.primaryBody),
                       static_cast<std::int32_t>(p));
    const auto rowCount = static_cast<std::size_t>(contact.nodePairCount());
    base::BudgetedBuffer<PointKey> points(budget, rowCount, "glue: candidate points");
    base::BudgetedBuffer<FaceKey> faceKeys(budget, rowCount, "glue: candidate faces");
    std::size_t pointCount = 0;
    std::size_t faceKeyCount = 0;
    for (std::int64_t row = 0; row < contact.nodePairCount(); ++row)
    {
        const input::ContactNodePair node = contact.nodePair(row);
        if (node.isSearchedFromPrimary)
            continue; // the search the other way: the tie is from the secondary body only
        const auto found = pairOf.find(std::make_tuple(node.table, node.secondaryBody, node.primaryBody));
        if (found == pairOf.end())
            continue; // a pair the subcase does not glue
        points[pointCount++] = {found->second, node.nodeId};
        if (node.face.empty())
            continue;
        FaceKey key;
        key.pairIndex = found->second;
        key.elementId = node.primaryElementId.value_or(0);
        key.pointCount = static_cast<std::int32_t>(node.face.size()); // more than 8: refused by glueFaceOf
        std::copy_n(node.face.begin(), std::min(node.face.size(), MAX_GLUE_FACE_POINTS), key.gridIds.begin());
        faceKeys[faceKeyCount++] = key;
    }
    std::sort(points.data(), points.data() + pointCount, [](const PointKey& a, const PointKey& b)
              { return a.pairIndex != b.pairIndex ? a.pairIndex < b.pairIndex : a.nodeId < b.nodeId; });
    pointCount = static_cast<std::size_t>(std::unique(points.data(), points.data() + pointCount,
                                                      [](const PointKey& a, const PointKey& b)
                                                      { return a.pairIndex == b.pairIndex && a.nodeId == b.nodeId; }) -
                                          points.data());
    // Two elements may give the same face (a shell on the face of a solid): they are ordered by their element, so
    // that the one kept below (the first: the lowest ID) does not depend on the order the sort leaves equal keys in.
    std::sort(faceKeys.data(), faceKeys.data() + faceKeyCount, [](const FaceKey& a, const FaceKey& b)
              { return a.tie() != b.tie() ? a.tie() < b.tie() : a.elementId < b.elementId; });
    faceKeyCount =
        static_cast<std::size_t>(std::unique(faceKeys.data(), faceKeys.data() + faceKeyCount,
                                             [](const FaceKey& a, const FaceKey& b) { return a.tie() == b.tie(); }) -
                                 faceKeys.data());
    // The faces that can interpolate, in pair order; the others reported. A face of a shell of the ClassicFormulation
    // is marked: a point tied to it follows the rotation of the shell (an element of a formulation with entities
    // gives its own motion, FormulationModel::facePointMotion).
    const base::BudgetedBuffer<std::int32_t> shellIds = shellElementIds(snapshot, budget);
    const ShellSkins skins = shellSkinsOf(snapshot, dofMap, budget);
    const auto isClassicShell = [&](std::int32_t elementId)
    {
        return context.formulation == nullptr && elementId != 0 &&
               std::binary_search(shellIds.data(), shellIds.data() + shellIds.size(), elementId);
    };
    base::BudgetedBuffer<std::uint8_t> faceIsShell(budget, faceKeyCount, "glue: primary faces");
    // The grid points of the shells of the ClassicFormulation: a secondary point of theirs tied to a face without
    // rotation follows the fibre of its own shell to the face.
    const auto gridCountOfModel = static_cast<std::size_t>(dofMap.gridCount());
    base::BudgetedBuffer<std::uint8_t> gridOfShell(budget, gridCountOfModel, "glue: grid points of the shells");
    for (std::size_t g = 0; g < gridCountOfModel; ++g)
        gridOfShell[g] = 0;
    if (context.formulation == nullptr)
        for (const std::string_view card : input::PIERCED_SHELL_CARDS)
        {
            const input::ElementBatch* batch = snapshot.findElementBatch(card);
            if (batch != nullptr && batch->hasNodeRows())
            {
                const input::ConnectivityView rows = batch->nodeRows();
                for (std::int64_t row = 0; row < rows.size(); ++row)
                    for (const std::int32_t gridRow : rows[row])
                        if (gridRow >= 0 && static_cast<std::size_t>(gridRow) < gridCountOfModel)
                            gridOfShell[static_cast<std::size_t>(gridRow)] = 1;
            }
        }
    base::BudgetedBuffer<GlueFace> faces(budget, faceKeyCount, "glue: primary faces");
    std::vector<std::size_t> faceBegin(m_pairs.size() + 1, 0); // bounded by the pairs of one contact table
    std::size_t faceCount = 0;
    for (std::size_t k = 0; k < faceKeyCount; ++k)
    {
        const FaceKey& key = faceKeys[k];
        PairTally& tally = tallies[static_cast<std::size_t>(key.pairIndex)];
        std::variant<GlueFace, std::string> face = glueFaceOf(key, dofMap);
        if (auto* problem = std::get_if<std::string>(&face))
        {
            if (tally.invalidFaceCount++ == 0)
                tally.firstInvalidFace = std::move(*problem);
            continue;
        }
        faceIsShell[faceCount] = isClassicShell(key.elementId) ? 1 : 0;
        faces[faceCount] = std::get<GlueFace>(face);
        const ShellSkin skin = skins.ofElement(key.elementId);
        faces[faceCount].halfThickness = skin.halfThickness;
        faces[faceCount++].offset = skin.offset;
        faceBegin[static_cast<std::size_t>(key.pairIndex) + 1] = faceCount;
    }
    for (std::size_t p = 1; p <= m_pairs.size(); ++p)
        faceBegin[p] = std::max(faceBegin[p], faceBegin[p - 1]);

    // 2. The search and the tie of every candidate point, pair by pair, points by increasing ID.
    const base::BudgetedBuffer<std::uint8_t> states = constraintStates(context, dofMap, budget);
    const auto gridCount = static_cast<std::size_t>(dofMap.gridCount());
    base::BudgetedBuffer<std::int32_t> glueOwner(budget, gridCount, "glue: record of each grid point");
    for (std::size_t g = 0; g < gridCount; ++g)
        glueOwner[g] = -1;
    base::BudgetedBuffer<GlueRecord> records(budget, pointCount, "glue: tied points");
    std::size_t recordCount = 0;
    // The pair (its index + 1; 0: none) of each grid point of a glued surface that lies on a face: the points tied,
    // and those left to a support or to another relation that holds every translation of theirs. The edges between
    // two of them are those of the glued surface (2b).
    base::BudgetedBuffer<std::int32_t> surfaceOf(budget, gridCount, "glue: points of the glued surfaces");
    base::BudgetedBuffer<std::int64_t> visited(budget, gridCount, "glue: loop search");
    base::BudgetedBuffer<std::int32_t> stack(budget, gridCount, "glue: loop search");
    std::int64_t stamp = 0;

    // Whether the equation of `pointRow` on these face rows closes a loop: a face point that depends, through the glue
    // rows accepted so far, on the point itself. Each grid point is pushed once per search (marked when pushed).
    const auto closesLoop = [&](std::int32_t pointRow, const GlueRecord& candidate)
    {
        ++stamp;
        std::size_t top = 0;
        const auto push = [&](std::int32_t row)
        {
            if (row < 0 || visited[static_cast<std::size_t>(row)] == stamp)
                return;
            visited[static_cast<std::size_t>(row)] = stamp;
            stack[top++] = row;
        };
        for (std::int32_t k = 0; k < candidate.facePointCount; ++k)
            push(candidate.faceRows[static_cast<std::size_t>(k)]);
        while (top > 0)
        {
            const std::int32_t row = stack[--top];
            if (row == pointRow)
                return true;
            const std::int32_t owner = glueOwner[static_cast<std::size_t>(row)];
            if (owner < 0)
                continue;
            const GlueRecord& record = records[static_cast<std::size_t>(owner)];
            for (std::int32_t k = 0; k < record.facePointCount; ++k)
                push(record.faceRows[static_cast<std::size_t>(k)]);
        }
        return false;
    };

    std::size_t nextPoint = 0;
    for (std::size_t p = 0; p < m_pairs.size(); ++p)
    {
        GluedPairReport& report = m_pairs[p];
        PairTally& tally = tallies[p];
        const std::span<const GlueFace> pairFaces(faces.data() + faceBegin[p], faceBegin[p + 1] - faceBegin[p]);
        report.primaryFaceCount = static_cast<std::int64_t>(pairFaces.size());
        report.typicalElementSize = typicalElementSize(pairFaces);
        report.primarySpacing = faceSpacing(pairFaces);
        report.inPlaneTolerance = DEFAULT_TOLERANCE_FRACTION * report.typicalElementSize;
        report.positionTolerance = report.pair.errorTolerance && *report.pair.errorTolerance > 0.0
                                       ? *report.pair.errorTolerance
                                       : report.inPlaneTolerance;
        GlueTolerances tolerances{report.positionTolerance, report.inPlaneTolerance, 0.0};
        const GlueSearch search(pairFaces, searchRadiusOf(pairFaces, tolerances, skins), budget);
        // The grid points of the primary faces, sorted: a candidate among them is shared by the bodies.
        std::size_t primaryGridCount = 0;
        for (const GlueFace& face : pairFaces)
            primaryGridCount += static_cast<std::size_t>(face.pointCount);
        base::BudgetedBuffer<std::int32_t> primaryGrids(budget, primaryGridCount, "glue: primary grid points");
        std::size_t filled = 0;
        for (const GlueFace& face : pairFaces)
            for (const std::int32_t nodeId : face.grids())
                primaryGrids[filled++] = nodeId;
        std::sort(primaryGrids.data(), primaryGrids.data() + filled);
        const auto isPrimaryGrid = [&](std::int32_t nodeId)
        { return std::binary_search(primaryGrids.data(), primaryGrids.data() + filled, nodeId); };

        for (; nextPoint < pointCount && points[nextPoint].pairIndex == static_cast<std::int32_t>(p); ++nextPoint)
        {
            const std::int32_t nodeId = points[nextPoint].nodeId;
            ++report.candidatePointCount;
            const std::optional<std::int32_t> pointRow = dofMap.points().findGrid(nodeId);
            if (!pointRow)
            {
                if (tally.unknownPointCount++ == 0)
                    tally.firstUnknownPoint = nodeId;
                continue;
            }
            if (isPrimaryGrid(nodeId))
                continue; // the bodies share the point: nothing to tie
            const base::Vec3 position = dofMap.positionInBasic(*pointRow);
            tolerances.pointHalfThickness = skins.halfThicknessByGrid[static_cast<std::size_t>(*pointRow)];
            // from the grid point to the middle surface of its shell, whose point is the one projected
            const base::Vec3 offset = skins.offsetAt(*pointRow);
            const GlueProjection projection = search.project(position + offset, tolerances);
            if (projection.face < 0)
            {
                if (report.outsidePointCount++ == 0)
                {
                    tally.firstOutside = nodeId;
                    tally.firstOutsideDistance = projection.nearestDistance;
                }
                continue;
            }
            const GlueFace& face = pairFaces[static_cast<std::size_t>(projection.face)];
            GlueRecord candidate;
            candidate.pairIndex = static_cast<std::int32_t>(p);
            candidate.pointRow = *pointRow;
            candidate.facePointCount = face.pointCount;
            for (std::size_t k = 0; k < static_cast<std::size_t>(face.pointCount); ++k)
            {
                candidate.shapeValues[k] = projection.shape.values[k];
                candidate.faceRows[k] = face.gridIds[k] == 0 ? -1 : *dofMap.points().findGrid(face.gridIds[k]);
            }
            // A shell face: the point follows the normal fibre of the shell, gap included. An element of a
            // formulation with entities that gives its rotation there does too (forEachTerm).
            std::optional<elements::FormulationModel::PointMotion> motion; // of an element of such a formulation
            if (context.formulation != nullptr)
            {
                const auto count = static_cast<std::size_t>(candidate.facePointCount);
                motion = context.formulation->facePointMotion(
                    {candidate.faceRows.data(), count}, {candidate.shapeValues.data(), count}, position,
                    rotationToRead(true, face, offset));
            }
            const bool followsRotation =
                (faceIsShell[faceBegin[p] + static_cast<std::size_t>(projection.face)] != 0 &&
                 readShellFace(candidate, face, projection.coordinates, position)) ||
                (motion && motion->point.has_value());
            // the point of the element itself where it curves the face of the card
            const base::Vec3 onFace =
                motion && motion->surface ? motion->surface->point : face.pointAt(projection.coordinates);
            const double gap = base::norm(position - onFace);
            // A grid point of a shell tied to a face without rotation (a solid): the material point of its shell that
            // lies on the face is the one tied, u_s − θ_s × d = u_P, when its rotations are its own (none of them a
            // dependent DOF). A shell glued on a solid by the grid points of its reference surface, half its thickness
            // from the face, then keeps the lever arm of that half thickness.
            bool ownsRotations = gridOfShell[static_cast<std::size_t>(*pointRow)] != 0;
            for (int component = TRANSLATIONS + 1; component <= COMPONENTS; ++component)
                if (states[static_cast<std::size_t>(dofMap.gridDof(*pointRow, component))] == DEPENDENT)
                    ownsRotations = false;
            if (!followsRotation && ownsRotations && gap > 0.0)
            {
                candidate.readsOwnRotation = 1;
                candidate.ownArm = position - face.pointAt(projection.coordinates);
            }
            // An offset shell on the face of a shell: the tie holds its middle surface, as it holds that of a shell
            // whose grid points are there, u_s + θ_s × o = u_P + θ_P × (d + o). Tied by its grid points alone, far from
            // its material, it would slip by the difference of the two rotations times the offset o. With its rotations
            // tied (GlueOption 3 and 4) there is no such difference.
            bool slipsByOffset = false;
            if (motion && motion->surface)
            {
                // Such a formulation gives the rotation of the fibre of its shells, whatever the glue option.
                const base::Vec3 arm =
                    ownArmOf(*motion, position, offset, GLUE_GAP_TOLERANCE * report.typicalElementSize);
                if (base::norm(arm) > 0.0 && context.formulation->fibreRotationAt(*pointRow, arm))
                {
                    candidate.readsOwnRotation = 1;
                    candidate.ownArm = arm;
                }
            }
            if (followsRotation && candidate.readsOwnRotation == 0 && !report.pair.asksForRotations() &&
                base::norm(offset) > 0.0)
            {
                if (candidate.readsShell != 0 && ownsRotations)
                {
                    candidate.readsOwnRotation = 1;
                    candidate.ownArm = (-1.0) * offset;
                    candidate.arm = candidate.arm + offset;
                }
                else
                {
                    const base::Vec3 middleOfFace =
                        face.pointAt(projection.coordinates) + face.offset * face.normalAt(projection.coordinates);
                    slipsByOffset =
                        isBeyondSkin(offset, tolerances.pointHalfThickness, middleOfFace - (position + offset),
                                     GLUE_GAP_TOLERANCE * report.typicalElementSize);
                }
            }
            if (gap > GLUE_GAP_TOLERANCE * report.typicalElementSize)
            {
                if (followsRotation || candidate.readsOwnRotation != 0)
                    ++tally.gapFollowedCount;
                else if (gap > tally.largestGap)
                {
                    tally.largestGap = gap;
                    tally.largestGapPoint = nodeId;
                }
            }

            // The translations tied; a component another constraint already holds or makes dependent keeps that
            // constraint (one exclusive set per DOF).
            if (glueOwner[static_cast<std::size_t>(*pointRow)] >= 0)
            {
                tally.leaveOut(LeftOut::GluedTwice, nodeId);
                ++report.leftOutPointCount;
                continue;
            }
            std::uint8_t mask = 0;
            std::string takenText;
            for (int component = 1; component <= TRANSLATIONS; ++component)
            {
                const std::uint8_t state = states[static_cast<std::size_t>(dofMap.gridDof(*pointRow, component))];
                if (state == FREE)
                {
                    mask = static_cast<std::uint8_t>(mask | (1U << (component - 1)));
                    continue;
                }
                if (takenText.empty())
                    takenText =
                        base::concatenate({state == HELD ? "an SinglePointConstr or Node Node.permanentConstraints"
                                                         : "a rigid element, fastener or MultiPointConstr",
                                           " on component ", std::to_string(component)});
            }
            if ((mask & TRANSLATION_MASK) == 0)
            {
                if (tally.counts[static_cast<std::size_t>(LeftOut::Constrained)] == 0)
                    tally.firstConstraint = takenText;
                tally.leaveOut(LeftOut::Constrained, nodeId);
                ++report.leftOutPointCount;
                surfaceOf[static_cast<std::size_t>(*pointRow)] = static_cast<std::int32_t>(p) + 1;
                continue;
            }
            if (!takenText.empty() && tally.partlyTiedCount++ == 0)
            {
                tally.firstPartlyTied = nodeId;
                tally.firstPartConstraint = takenText;
            }
            // The rotations too when the pair asks for them and the face is a shell (those that are free).
            bool hasRotationTied = false;
            if (report.pair.asksForRotations() && candidate.readsShell != 0)
                for (int component = TRANSLATIONS + 1; component <= COMPONENTS; ++component)
                    if (states[static_cast<std::size_t>(dofMap.gridDof(*pointRow, component))] == FREE)
                    {
                        mask = static_cast<std::uint8_t>(mask | (1U << (component - 1)));
                        hasRotationTied = true;
                    }
            candidate.componentMask = mask;
            if (closesLoop(*pointRow, candidate))
            {
                tally.leaveOut(LeftOut::Loop, nodeId);
                ++report.leftOutPointCount;
                continue;
            }
            records[recordCount] = candidate;
            glueOwner[static_cast<std::size_t>(*pointRow)] = static_cast<std::int32_t>(recordCount);
            surfaceOf[static_cast<std::size_t>(*pointRow)] = static_cast<std::int32_t>(p) + 1;
            ++recordCount;
            ++report.tiedPointCount;
            if (hasRotationTied)
                ++report.rotationTiedPointCount;
            if (slipsByOffset)
            {
                ++tally.offsetSlipCount;
                if (base::norm(offset) > tally.largestOffset)
                {
                    tally.largestOffset = base::norm(offset);
                    tally.largestOffsetPoint = nodeId;
                }
            }
        }
    }

    // 2b. The edges and faces of the glued surface between its grid points that lie on a face, with an element
    //     formulation that has unknowns along its edges and over its faces (GlueConstraints.hpp, "the edges and
    //     faces of such a formulation"). Their rows are gathered in vectors (their number is not known before the
    //     faces are searched) and copied to budgeted buffers.
    if (context.formulation != nullptr && recordCount > 0)
    {
        std::vector<std::int32_t> surfaceRows; // increasing; bounded by the points of the glued surfaces
        for (std::size_t g = 0; g < gridCount; ++g)
            if (surfaceOf[g] != 0)
                surfaceRows.push_back(static_cast<std::int32_t>(g));
        std::vector<elements::FormulationModel::BoundaryTrace> traces; // as the formulation gives them
        const bool readsFibres = std::any_of(records.data(), records.data() + recordCount,
                                             [](const GlueRecord& record) { return record.readsOwnRotation != 0; });
        context.formulation->boundaryTraces(surfaceRows, readsFibres, traces);
        // The unknowns of these edges and faces, and those of each pair: between grid points of its glued surface
        // (an edge or a face between the points of two pairs keeps its own unknowns).
        std::vector<base::DofIndex> boundaryDofs;
        std::vector<std::vector<const elements::FormulationModel::BoundaryTrace*>> tracesOf(m_pairs.size());
        for (const elements::FormulationModel::BoundaryTrace& trace : traces)
        {
            for (const elements::FormulationModel::BoundaryUnknown& moment : trace.unknowns)
                boundaryDofs.push_back(dofMap.dofOf(moment.dof));
            const std::int32_t first = surfaceOf[static_cast<std::size_t>(trace.gridRows.front())];
            if (std::all_of(trace.gridRows.begin(), trace.gridRows.end(),
                            [&](std::int32_t row) { return surfaceOf[static_cast<std::size_t>(row)] == first; }))
                tracesOf[static_cast<std::size_t>(first - 1)].push_back(&trace);
        }
        std::sort(boundaryDofs.begin(), boundaryDofs.end());
        boundaryDofs.erase(std::unique(boundaryDofs.begin(), boundaryDofs.end()), boundaryDofs.end());
        m_boundaryDofs = base::BudgetedBuffer<base::DofIndex>(budget, boundaryDofs.size(), "glue edge unknowns");
        std::copy(boundaryDofs.begin(), boundaryDofs.end(), m_boundaryDofs.data());

        std::vector<base::DofIndex> boundaryDependents;
        std::vector<std::int64_t> boundaryOffsets{0};
        std::vector<ConstraintTerm> boundaryTerms;
        base::BudgetedBuffer<std::uint8_t> turnsWithFace(budget, gridCount, "glue: points of the turned edges");
        for (std::size_t p = 0; p < m_pairs.size(); ++p)
        {
            if (tracesOf[p].empty())
                continue;
            const std::span<const GlueFace> pairFaces(faces.data() + faceBegin[p], faceBegin[p + 1] - faceBegin[p]);
            tieBoundaries(m_pairs[p], tracesOf[p], pairFaces, skins, dofMap, context, states.span(), budget,
                          boundaryDependents, boundaryOffsets, boundaryTerms, turnsWithFace.span());
        }
        // the tied grid points whose rotation the edges carry
        for (std::size_t r = 0; r < recordCount; ++r)
            if (turnsWithFace[static_cast<std::size_t>(records[r].pointRow)] != 0)
                ++m_pairs[static_cast<std::size_t>(records[r].pairIndex)].rotationTiedPointCount;
        m_boundaryRowCount = boundaryDependents.size();
        m_boundaryDependents =
            base::BudgetedBuffer<base::DofIndex>(budget, boundaryDependents.size(), "glue edge rows");
        m_boundaryOffsets = base::BudgetedBuffer<std::int64_t>(budget, boundaryOffsets.size(), "glue edge rows");
        m_boundaryTerms = base::BudgetedBuffer<ConstraintTerm>(budget, boundaryTerms.size(), "glue edge terms");
        std::copy(boundaryDependents.begin(), boundaryDependents.end(), m_boundaryDependents.data());
        std::copy(boundaryOffsets.begin(), boundaryOffsets.end(), m_boundaryOffsets.data());
        std::copy(boundaryTerms.begin(), boundaryTerms.end(), m_boundaryTerms.data());
    }

    // The distinct face corners each pair's points depend on (the mesh ratio of the report): a mark per grid point,
    // the pair's index + 1 once counted. The records are in pair order.
    base::BudgetedBuffer<std::int32_t> counted(budget, gridCount, "glue: face corners counted");
    for (std::size_t r = 0; r < recordCount; ++r)
    {
        const GlueRecord& record = records[r];
        for (std::int32_t k = 0; k < record.facePointCount; ++k)
        {
            const std::int32_t faceRow = record.faceRows[static_cast<std::size_t>(k)];
            if (faceRow < 0 || counted[static_cast<std::size_t>(faceRow)] == record.pairIndex + 1)
                continue;
            counted[static_cast<std::size_t>(faceRow)] = record.pairIndex + 1;
            ++m_pairs[static_cast<std::size_t>(record.pairIndex)].faceCornerCount;
        }
    }
    measureSecondarySpacing(snapshot, dofMap, surfaceOf.span(), m_pairs, budget);
    for (std::size_t p = 0; p < m_pairs.size(); ++p)
        reportPair(m_pairs[p], tallies[p], subcase, sink);

    // 3. The rows, by record then component (GlueConstraints.hpp, "the tie"). With (u_P, θ_P) the motion of the face
    //    at the tied point over the DOFs it reads, in the basic system, and d the arm to the secondary point,
    //        u_s = R_sᵀ·(u_P + θ_P × d),   θ_s = R_sᵀ·θ_P;
    //    a face without rotation gives u_s = R_sᵀ·u_P. A grid point that follows the fibre of its own shell
    //    (readsOwnRotation) adds R_sᵀ·((R_s·θ_s) × ownArm). The coefficients are computed twice (to size the buffers
    //    exactly, then to write them): cheap against the memory of an upper bound.
    const auto faceMotionOf = [&](const GlueRecord& record) -> std::optional<elements::FormulationModel::PointMotion>
    {
        if (context.formulation == nullptr)
            return std::nullopt;
        const auto count = static_cast<std::size_t>(record.facePointCount);
        return context.formulation->facePointMotion({record.faceRows.data(), count}, {record.shapeValues.data(), count},
                                                    dofMap.positionInBasic(record.pointRow),
                                                    record.readsOwnRotation != 0
                                                        ? elements::FormulationModel::FaceRotation::OfShellsAndSurface
                                                        : elements::FormulationModel::FaceRotation::OfShellsOnly);
    };
    const auto forEachTerm = [&](const GlueRecord& record,
                                 const std::optional<elements::FormulationModel::PointMotion>& motion, int component,
                                 auto visit)
    {
        const bool isRotation = component > TRANSLATIONS;
        const auto c = static_cast<std::size_t>(isRotation ? component - TRANSLATIONS - 1 : component - 1);
        const base::Mat3 toPoint = dofMap.cdToBasic(record.pointRow).transposed();
        if (motion)
        {
            // An element of the formulation: its rows of u_P, and of θ_P × d = −[d]×·θ_P when it gives its rotation.
            std::map<base::DofIndex, double> sums; // one term per DOF
            const auto add = [&](const std::vector<elements::FormulationRelationTerm>& terms, double factor)
            {
                if (factor != 0.0)
                    for (const elements::FormulationRelationTerm& term : terms)
                        sums[dofMap.dofOf(term.dof)] += factor * term.coefficient;
            };
            base::Mat3 carry; // u_P + carry·θ_P
            if (motion->point) // the point tied: the middle surface of an offset shell, else the grid point
                carry = (-1.0) * elements::crossProductMatrix(dofMap.positionInBasic(record.pointRow) - record.ownArm -
                                                              *motion->point);
            for (std::size_t b = 0; b < 3; ++b)
            {
                add(motion->rows[b], toPoint(c, b));
                for (std::size_t e = 0; e < 3; ++e)
                    add(motion->rows[3 + e], toPoint(c, b) * carry(b, e));
            }
            // θ_s × ownArm = −[ownArm]×·θ_s, θ_s = rows + followed·Ω the rotation of the fibre of its own shell
            if (record.readsOwnRotation != 0 && motion->surface)
                if (const std::optional<elements::FormulationModel::FibreRotation> fibre =
                        context.formulation->fibreRotationAt(record.pointRow, record.ownArm))
                {
                    const base::Mat3 onFibre = toPoint * ((-1.0) * elements::crossProductMatrix(record.ownArm));
                    const base::Mat3 onSurface = onFibre * fibre->followed;
                    for (std::size_t e = 0; e < 3; ++e)
                    {
                        add(fibre->rows[e], onFibre(c, e));
                        add(motion->surface->rotation[e], onSurface(c, e));
                    }
                }
            const double smallest =
                ROUND_OFF_SHARE * largestMagnitude(sums, [](const auto& term) { return term.second; });
            for (const auto& [dof, coefficient] : sums)
                if (std::fabs(coefficient) > smallest)
                    visit(dof, coefficient);
            return;
        }
        // A face of grid points. A shell (readsShell) has the rotation
        //     θ_P = Σ_i [ N_i·(I − n·nᵀ)·R_i·θ_i + n·(w_i·R_i·u_i) ]:
        // that of its grid points about the axes of its plane, that of the sheet in its plane about its normal.
        base::Mat3 inPlane = base::Mat3::identity();
        base::Mat3 carry;
        if (record.readsShell != 0)
        {
            for (std::size_t r = 0; r < 3; ++r)
                for (std::size_t k = 0; k < 3; ++k)
                    inPlane(r, k) -= record.normal[r] * record.normal[k];
            carry = (-1.0) * elements::crossProductMatrix(record.arm);
        }
        for (std::int32_t i = 0; i < record.facePointCount; ++i)
        {
            const std::int32_t faceRow = record.faceRows[static_cast<std::size_t>(i)];
            const double shapeValue = record.shapeValues[static_cast<std::size_t>(i)];
            if (faceRow < 0)
                continue;
            const base::Mat3 toBasic = dofMap.cdToBasic(faceRow);
            // The blocks of the row on the translations and on the rotations of the face point, in the basic system.
            base::Mat3 onTranslations;
            base::Mat3 onRotations;
            if (record.readsShell != 0)
            {
                base::Mat3 aboutNormal; // n·w_iᵀ: the rotation in the plane, from the translations
                for (std::size_t r = 0; r < 3; ++r)
                    for (std::size_t k = 0; k < 3; ++k)
                        aboutNormal(r, k) = record.normal[r] * record.turn[static_cast<std::size_t>(i)][k];
                const base::Mat3 aboutPlane = shapeValue * inPlane;
                onTranslations = isRotation ? aboutNormal : shapeValue * base::Mat3::identity() + carry * aboutNormal;
                onRotations = isRotation ? aboutPlane : carry * aboutPlane;
            }
            else
                onTranslations = shapeValue * base::Mat3::identity();
            const base::Mat3 translationTransfer = toPoint * onTranslations * toBasic;
            const base::Mat3 rotationTransfer = toPoint * onRotations * toBasic;
            for (std::size_t k = 0; k < 3; ++k)
            {
                if (translationTransfer(c, k) != 0.0)
                    visit(dofMap.gridDof(faceRow, static_cast<int>(k) + 1), translationTransfer(c, k));
                if (record.readsShell != 0 && rotationTransfer(c, k) != 0.0)
                    visit(dofMap.gridDof(faceRow, static_cast<int>(k) + 4), rotationTransfer(c, k));
            }
        }
        // The fibre of the secondary point's own shell: θ_s × ownArm = −[ownArm]×·R_s·θ_s on its translations.
        if (record.readsOwnRotation != 0 && !isRotation)
        {
            const base::Mat3 ownTransfer = toPoint * ((-1.0) * elements::crossProductMatrix(record.ownArm)) *
                                           dofMap.cdToBasic(record.pointRow);
            for (std::size_t k = 0; k < 3; ++k)
                if (ownTransfer(c, k) != 0.0)
                    visit(dofMap.gridDof(record.pointRow, static_cast<int>(k) + 4), ownTransfer(c, k));
        }
    };
    const auto isTied = [](const GlueRecord& record, int component)
    { return (record.componentMask & (1U << (component - 1))) != 0; };
    std::size_t rowCapacity = 0;
    std::int64_t termCapacity = 0;
    for (std::size_t r = 0; r < recordCount; ++r)
    {
        const std::optional<elements::FormulationModel::PointMotion> motion = faceMotionOf(records[r]);
        for (int component = 1; component <= COMPONENTS; ++component)
        {
            if (!isTied(records[r], component))
                continue;
            ++rowCapacity;
            forEachTerm(records[r], motion, component, [&](base::DofIndex, double) { ++termCapacity; });
        }
    }
    m_dependents = base::BudgetedBuffer<base::DofIndex>(budget, rowCapacity, "glue constraint rows");
    m_offsets = base::BudgetedBuffer<std::int64_t>(budget, rowCapacity + 1, "glue constraint rows");
    m_terms =
        base::BudgetedBuffer<ConstraintTerm>(budget, static_cast<std::size_t>(termCapacity), "glue constraint terms");
    m_sources = base::BudgetedBuffer<std::uint8_t>(budget, rowCapacity, "glue constraint rows");
    m_sourceIds = base::BudgetedBuffer<base::EntityId>(budget, rowCapacity, "glue constraint rows");
    m_offsets[0] = 0;
    for (std::size_t r = 0; r < recordCount; ++r)
    {
        const GlueRecord& record = records[r];
        const GluedPair& pair = m_pairs[static_cast<std::size_t>(record.pairIndex)].pair;
        const std::optional<elements::FormulationModel::PointMotion> motion = faceMotionOf(record);
        for (int component = 1; component <= COMPONENTS; ++component)
        {
            if (!isTied(record, component))
                continue;
            m_dependents[m_rowCount] = dofMap.gridDof(record.pointRow, component);
            m_sources[m_rowCount] = static_cast<std::uint8_t>(sourceOfCard(pair.card));
            m_sourceIds[m_rowCount] = pair.tableId;
            forEachTerm(record, motion, component, [&](base::DofIndex dof, double coefficient)
                        { m_terms[static_cast<std::size_t>(m_termCount++)] = {dof, coefficient}; });
            ++m_rowCount;
            m_offsets[m_rowCount] = m_termCount;
        }
    }
}

} // namespace oos::assembly
