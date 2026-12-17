#include "oos/aero/splines/SplineMatrix.hpp"

#include "oos/aero/splines/BeamSpline.hpp"
#include "oos/aero/splines/FinitePlateSpline.hpp"
#include "oos/aero/splines/RadialBeamSpline.hpp"
#include "oos/aero/splines/SurfaceSpline.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/errors/UnsupportedCardError.hpp"
#include "oos/base/math/Mat3.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/linalg/dense/DenseLu.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <string_view>

namespace oos::aero
{

namespace
{

const base::Vec3 FLOW{1.0, 0.0, 0.0};
// AeroBeamSpline and AeroBeamSplineBoxList defaults: DTOR = 1, DTHX = DTHY = −1 (rotations not attached).
constexpr double DEFAULT_TORSION_RATIO = 1.0;
constexpr double NOT_ATTACHED = -1.0;

// The kind of interpolation of a spline card and its method (AeroSurfaceSpline, AeroBeamSpline,
// AeroSurfaceSplineBoxList, AeroBeamSplineBoxList), or what the card writes itself: one equation (AeroSplineEquation),
// a rigid body (AeroRigidSpline).
enum class SplineKind : std::uint8_t
{
    Surface,
    Beam,
    Equation,
    Rigid
};

// The components of the aerodynamic grid point of a box that a spline may give: its plunge along the normal of the box
// (the component 3) and its rotation about the span of the box (the component 5), minus the slope along the flow.
constexpr std::int32_t PLUNGE_COMPONENT = 3;
constexpr std::int32_t PITCH_COMPONENT = 5;
// A rigid body is held by six degrees of freedom.
constexpr std::size_t RIGID_BODY_DOFS = 6;
// The pivot ratio below which the degrees of freedom of an AeroRigidSpline do not hold a rigid body (two of them the
// same motion, or a motion none of them holds): the rows are scaled to a length of 1, so that a ratio near the
// rounding of a double is a singular set.
constexpr double RIGID_SUPPORT_PIVOT_RATIO = 1.0e-10;

// The method of an AeroSurfaceSplineBoxList or an AeroBeamSplineBoxList that is the radial interpolation spline, and
// the codes of its function (functionKind: O_o_Model gives the enumerator, WendlandFunction0 then WendlandFunction2).
constexpr std::string_view RADIAL_METHOD = "RigidSurfaceSpline";
// The method of a surface spline that is the finite plate spline.
constexpr std::string_view FINITE_METHOD = "FiniteSurfaceSpline";
constexpr std::uint8_t WENDLAND_0_CODE = 0;

SplineKind kindOf(std::string_view card, std::string_view method, std::int32_t elementId)
{
    const bool isSurfaceCard = card == "AeroSurfaceSpline" || card == "AeroSurfaceSplineBoxList";
    const bool isBeamCard = card == "AeroBeamSpline" || card == "AeroBeamSplineBoxList";
    if (isSurfaceCard && (method.empty() || method == "InfinitePlateSpline" || method == "ThinPlateSpline"))
        return SplineKind::Surface;
    // The radial interpolation of an AeroSurfaceSplineBoxList: the surface spline with a Wendland function (kernelOf).
    if (card == "AeroSurfaceSplineBoxList" && method == RADIAL_METHOD)
        return SplineKind::Surface;
    // The finite plate spline of either card (FinitePlateSpline).
    if (isSurfaceCard && method == FINITE_METHOD)
        return SplineKind::Surface;
    if (isBeamCard && (method.empty() || method == "Beam"))
        return SplineKind::Beam;
    // The radial interpolation of an AeroBeamSplineBoxList: the motion of the beam spline with a Wendland function
    // (RadialBeamSpline).
    if (card == "AeroBeamSplineBoxList" && method == RADIAL_METHOD)
        return SplineKind::Beam;
    if (card == "AeroSplineEquation")
        return SplineKind::Equation;
    if (card == "AeroRigidSpline")
        return SplineKind::Rigid;
    const std::string what =
        method.empty() ? std::string(card) : base::concatenate({card, " AeroSurfaceSpline.method ", method});
    throw base::UnsupportedCardError(base::concatenate(
        {what, " ", std::to_string(elementId),
         ": expected the infinite plate spline of AeroSurfaceSpline or AeroSurfaceSplineBoxList "
         "(AeroSurfaceSpline.method InfinitePlateSpline or ThinPlateSpline) or the "
         "beam spline of AeroBeamSpline "
         "or AeroBeamSplineBoxList, the radial interpolation of AeroSurfaceSplineBoxList or AeroBeamSplineBoxList "
         "(RigidSurfaceSpline), an "
         "AeroSplineEquation or an AeroRigidSpline, found this one ("
         "the AeroFiniteSurfaceSpline, AeroFiniteBeamSpline and AeroUserSpline are not "
         "supported); use AeroSurfaceSpline.method = InfinitePlateSpline or a beam spline"}));
}

// The row of `id` in an int32 column, or nothing.
std::optional<std::int64_t> rowOf(std::span<const std::int32_t> ids, std::int32_t id)
{
    for (std::size_t row = 0; row < ids.size(); ++row)
        if (ids[row] == id)
            return static_cast<std::int64_t>(row);
    return std::nullopt;
}

double realOr(const base::ContractReader& table, const char* column, std::int64_t row, double fallback)
{
    if (!table.validity(column).isValid(row))
        return fallback;
    const double value = table.values<double>(column, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
    return std::isfinite(value) ? value : fallback;
}

// The box IDs of an AeroBoxList (its THRU runs expanded).
std::vector<std::int32_t> aelistItems(const input::ModelSnapshot& snapshot, std::int32_t setId, std::int32_t spline)
{
    const input::CardTable* table = snapshot.findAeroCardTable("AeroBoxList");
    const std::optional<std::int64_t> row = table != nullptr ? rowOf(table->ids(), setId) : std::nullopt;
    if (!row)
        throw base::SolverError(base::concatenate({"spline ", std::to_string(spline), ": expected its AeroBoxList ",
                                                   std::to_string(setId), ", found none; add the AeroBoxList card"}));
    const base::NestedListView<std::int32_t> runs = table->reader().nestedLists<std::int32_t>("runs");
    std::vector<std::int32_t> items;
    for (std::int64_t k = 0; k < runs.itemCount(*row); ++k)
    {
        const std::span<const std::int32_t> run = runs.item(*row, k);
        for (std::int32_t id = run[0]; id <= run[1]; ++id)
            items.push_back(id);
    }
    return items;
}

// A structural degree of freedom a spline card names by a grid point and a component of its displacement system (1 to
// 3 a translation, 4 to 6 a rotation): where the point is and the direction of the component, in the aerodynamic frame.
struct StructuralDof
{
    std::int32_t nodeId = 0;
    base::Vec3 position;
    base::Vec3 direction;
    bool isRotation = false;
};

StructuralDof structuralDofOf(const input::ModelSnapshot& snapshot, const AeroReference& reference,
                              std::int32_t nodeId, std::int32_t component, const std::string& name)
{
    const input::NodeTable& nodes = snapshot.nodes();
    const std::span<const std::int32_t> gridIds = nodes.ids();
    const auto found = std::lower_bound(gridIds.begin(), gridIds.end(), nodeId);
    if (found == gridIds.end() || *found != nodeId || component < 1 || component > 6)
        throw base::SolverError(base::concatenate(
            {name, ": expected a component 1 to 6 of a grid point of the model, found the component ",
             std::to_string(component), " of the point ", std::to_string(nodeId),
             " (a scalar point, or an ID the model does not have, cannot hold a box)"}));
    const auto row = static_cast<std::size_t>(found - gridIds.begin());
    const std::span<const double> p = nodes.positionsInBasic()[static_cast<std::int64_t>(row)];
    // The axis of the component in the displacement system of the point, turned to the basic system.
    base::Vec3 axis;
    axis[static_cast<std::size_t>((component - 1) % 3)] = 1.0;
    if (nodes.hasCdRotations())
    {
        base::Mat3 cdToBasic;
        const std::span<const double> values = nodes.cdRotations().subspan(9 * row, 9);
        for (std::size_t k = 0; k < 9; ++k)
            cdToBasic.values[k] = values[k];
        axis = cdToBasic * axis;
    }
    return {nodeId, reference.pointInAeroFrame({p[0], p[1], p[2]}), reference.directionInAeroFrame(axis),
            component > 3};
}

// The row of the occurrence-th card of ID `id` in a card table (cards may share an ID), or nothing.
std::optional<std::int64_t> rowOfOccurrence(std::span<const std::int32_t> ids, std::int32_t id, std::size_t occurrence)
{
    for (std::size_t row = 0; row < ids.size(); ++row)
        if (ids[row] == id && occurrence-- == 0)
            return static_cast<std::int64_t>(row);
    return std::nullopt;
}

// The fields of a spline card that gives its structural degrees of freedom itself (AeroSplineEquation,
// AeroRigidSpline): the card table of the snapshot and the row of this spline.
struct SplineCardRow
{
    const base::ContractReader* fields = nullptr;
    std::int64_t row = 0;
};

SplineCardRow cardRowOf(const input::ModelSnapshot& snapshot, const std::string& card, std::int32_t id,
                        std::size_t occurrence, std::initializer_list<const char*> columns, const std::string& name)
{
    const input::CardTable* table = snapshot.findAeroCardTable(card);
    const std::optional<std::int64_t> row =
        table != nullptr ? rowOfOccurrence(table->ids(), id, occurrence) : std::nullopt;
    const bool hasColumns =
        row && std::all_of(columns.begin(), columns.end(),
                           [&](const char* column) { return table->reader().hasColumn(column); });
    if (!hasColumns)
        throw base::SolverError(base::concatenate(
            {name, ": expected the fields of the card among the card tables of the model, found none (or a table "
                   "without them); take the snapshot with the aero cards of a version of O_o_Model that gives them"}));
    return {&table->reader(), *row};
}

// The function of the distance of the radial interpolation of an AeroSurfaceSplineBoxList or an AeroBeamSplineBoxList
// (`cardName`): the Wendland function and the core radius of its card.
SurfaceSpline::Kernel radialKernelOf(const SplineCardRow& card, std::string_view cardName, const std::string& name)
{
    const auto row = static_cast<std::size_t>(card.row);
    const double radius = card.fields->values<double>("coreRadius", base::NullPolicy::Allow)[row];
    if (!card.fields->validity("coreRadius").isValid(card.row) || !(radius > 0.0))
        throw base::SolverError(base::concatenate(
            {name, ": expected a positive core radius (", cardName,
             ".coreRadius) for the radial interpolation, the distance beyond which a structural point no longer moves "
             "a box, found none; give it"}));
    SurfaceSpline::Kernel kernel;
    kernel.radius = radius;
    kernel.kind = card.fields->values<std::uint8_t>("functionKind")[row] == WENDLAND_0_CODE
                      ? SurfaceSpline::KernelKind::Wendland0
                      : SurfaceSpline::KernelKind::Wendland2;
    return kernel;
}

// AeroSplineEquation: one component of one box is a combination of structural degrees of freedom,
// u_box = Σ A_i·u(G_i, C_i). The plunge of the box is its component 3; its component 5, the rotation about its span,
// is minus the slope.
void fillEquation(const SplineCardRow& card, const input::ModelSnapshot& snapshot, const AeroReference& reference,
                  const std::string& name, base::MemoryBudget& budget, SplineMatrix::Spline& spline)
{
    const std::int32_t component =
        card.fields->values<std::int32_t>("component")[static_cast<std::size_t>(card.row)];
    const std::span<const std::int32_t> nodes = card.fields->lists<std::int32_t>("nodes")[card.row];
    const std::span<const std::int32_t> components = card.fields->lists<std::int32_t>("components")[card.row];
    const std::span<const double> coefficients = card.fields->lists<double>("coefficients")[card.row];
    spline.matrix = linalg::DenseMatrix(budget, 2, nodes.size(), "spline equation");
    for (std::size_t term = 0; term < nodes.size(); ++term)
    {
        const StructuralDof dof = structuralDofOf(snapshot, reference, nodes[term], components[term], name);
        spline.nodes.push_back(dof.nodeId);
        spline.directions.push_back(dof.direction);
        spline.isRotation.push_back(dof.isRotation ? 1 : 0);
        if (component == PLUNGE_COMPONENT)
            spline.matrix(0, term) = coefficients[term];
        else
            spline.matrix(1, term) = -coefficients[term];
    }
}

// AeroRigidSpline: the boxes move as the rigid body that six structural degrees of freedom hold. A rigid motion is a
// translation t and a rotation ω about the first of their points, o: a point p moves by t + ω × (p − o), so that the
// degree of freedom of direction d at p reads d·t + ((p − o) × d)·ω (d·ω for a rotation). The six rows B give the
// motion from the six values, q = B⁻¹·u; a box of normal n and center c then plunges by n·t + ((c − o) × n)·ω, and its
// slope along the flow f is (f × n)·ω.
void fillRigid(const SplineCardRow& card, const input::ModelSnapshot& snapshot, const AeroReference& reference,
               const AeroBoxes& boxes, const std::string& name, base::MemoryBudget& budget,
               SplineMatrix::Spline& spline)
{
    const std::span<const std::int32_t> nodes = card.fields->lists<std::int32_t>("nodes")[card.row];
    const std::span<const std::int32_t> components = card.fields->lists<std::int32_t>("components")[card.row];
    std::vector<StructuralDof> dofs; // bounded by the six degrees of freedom of a rigid body
    for (std::size_t pair = 0; pair < nodes.size(); ++pair)
        for (std::int32_t digits = components[pair]; digits > 0; digits /= 10)
            dofs.push_back(structuralDofOf(snapshot, reference, nodes[pair], digits % 10, name));
    if (dofs.size() != RIGID_BODY_DOFS)
        throw base::SolverError(base::concatenate(
            {name, ": expected six degrees of freedom that hold a rigid body (the components of its grid points), "
                   "found ",
             std::to_string(dofs.size()), "; list six"}));
    const base::Vec3 origin = dofs.front().position;
    // [d; (p − o) × d] for a translation and [0; d] for a rotation, as a row over (t, ω); each row scaled to a
    // largest term of 1 (lengths and angles are not of one size).
    const auto rowOf = [&origin](const StructuralDof& dof)
    {
        const base::Vec3 arm = base::cross(dof.position - origin, dof.direction);
        std::array<double, RIGID_BODY_DOFS> row{};
        for (std::size_t k = 0; k < 3; ++k)
        {
            row[k] = dof.isRotation ? 0.0 : dof.direction[k];
            row[3 + k] = dof.isRotation ? dof.direction[k] : arm[k];
        }
        return row;
    };
    // The motion of each held degree of freedom alone: the columns of B⁻¹.
    linalg::DenseMatrix system(budget, RIGID_BODY_DOFS, RIGID_BODY_DOFS, "rigid spline supports");
    linalg::DenseMatrix motions(budget, RIGID_BODY_DOFS, RIGID_BODY_DOFS, "rigid spline motions");
    for (std::size_t i = 0; i < RIGID_BODY_DOFS; ++i)
    {
        const std::array<double, RIGID_BODY_DOFS> row = rowOf(dofs[i]);
        double largest = 0.0;
        for (const double term : row)
            largest = std::max(largest, std::abs(term));
        for (std::size_t j = 0; j < RIGID_BODY_DOFS; ++j)
            system(i, j) = row[j] / largest;
        motions(i, i) = 1.0 / largest;
    }
    const linalg::DenseLu factor(std::move(system), budget);
    if (factor.isSingular() || factor.pivotRatio() < RIGID_SUPPORT_PIVOT_RATIO)
        throw base::SolverError(base::concatenate(
            {name, ": its six degrees of freedom do not hold a rigid body (two of them hold the same motion, or a "
                   "motion is held by none); choose six that fix the three translations and the three rotations"}));
    factor.solve(motions.view());

    spline.matrix = linalg::DenseMatrix(budget, 2 * spline.boxes.size(), RIGID_BODY_DOFS, "rigid spline matrix");
    for (std::size_t b = 0; b < spline.boxes.size(); ++b)
    {
        const AeroBox& box = boxes[spline.boxes[b]];
        const base::Vec3 flowInPlane = base::normalized(FLOW - base::dot(FLOW, box.normal) * box.normal);
        const base::Vec3 arm = base::cross(box.center - origin, box.normal);
        const base::Vec3 slopeAxis = base::cross(flowInPlane, box.normal);
        for (std::size_t u = 0; u < RIGID_BODY_DOFS; ++u)
            for (std::size_t k = 0; k < 3; ++k)
            {
                spline.matrix(2 * b, u) += box.normal[k] * motions(k, u) + arm[k] * motions(3 + k, u);
                spline.matrix(2 * b + 1, u) += slopeAxis[k] * motions(3 + k, u);
            }
    }
    for (const StructuralDof& dof : dofs)
    {
        spline.nodes.push_back(dof.nodeId);
        spline.directions.push_back(dof.direction);
        spline.isRotation.push_back(dof.isRotation ? 1 : 0);
    }
}

} // namespace

SplineMatrix::SplineMatrix(const input::ModelSnapshot& snapshot, const AeroReference& reference, const AeroBoxes& boxes,
                           base::MemoryBudget& budget, bool keepGeometry)
    : m_boxes(&boxes), m_reference(reference)
{
    if (!snapshot.hasTable(input::TableRole::Splines))
        return;
    const base::ContractReader& table = snapshot.aeroTable(input::TableRole::Splines);
    const base::ContractReader& nodeTable = snapshot.aeroTable(input::TableRole::SplineNodes);
    const std::span<const std::int32_t> elementIds = table.values<std::int32_t>("elementId");
    const base::DictionaryView types = table.dictionaryTexts("type");
    const std::span<const std::int32_t> caeros = table.values<std::int32_t>("aeroPanelId", base::NullPolicy::Allow);
    const std::span<const std::int32_t> firsts = table.values<std::int32_t>("firstBox", base::NullPolicy::Allow);
    const std::span<const std::int32_t> lasts = table.values<std::int32_t>("lastBox", base::NullPolicy::Allow);
    const std::span<const std::int32_t> aelists = table.values<std::int32_t>("aeroBoxListId", base::NullPolicy::Allow);
    const base::ValidityView hasAelist = table.validity("aeroBoxListId");
    const base::DictionaryView methods = table.dictionaryTexts("method", base::NullPolicy::Allow);
    const base::ValidityView hasMethod = table.validity("method");
    const base::DictionaryView usages = table.dictionaryTexts("usage", base::NullPolicy::Allow);
    const base::ValidityView hasUsage = table.validity("usage");
    const std::span<const std::int32_t> nodeSplines = nodeTable.values<std::int32_t>("spline");
    const std::span<const std::int32_t> nodeIds = nodeTable.values<std::int32_t>("nodeId");
    const input::NodeTable& nodes = snapshot.nodes();
    const std::span<const std::int32_t> gridIds = nodes.ids();
    const base::FixedListView<double> positions = nodes.positionsInBasic();
    // Per box, its plunge then its slope: whether a spline already moves it, and whether one already takes its load.
    std::vector<std::uint8_t> isMoved(2 * boxes.size(), 0);
    std::vector<std::uint8_t> isLoaded(2 * boxes.size(), 0);
    std::vector<std::int32_t> seenEquations; // the AeroSplineEquation IDs read so far (cards may share an ID)

    // A spline is read once for its lifting boxes and the motions along z of its body elements, and a beam spline
    // once more for the motions along y of the elements of a body that moves both ways: two splines of one card.
    struct Pass
    {
        std::int64_t row = 0;
        bool isOfLateralDofs = false;
    };
    std::vector<Pass> passes; // bounded by twice the spline cards
    for (std::int64_t row = 0; row < table.rowCount(); ++row)
        for (const bool isOfLateralDofs : {false, true})
            passes.push_back({row, isOfLateralDofs});
    const auto isLateralDof = [&boxes](std::size_t box)
    { return boxes.isSlenderDof(box) && boxes.slenderDofOf(box).isAlongY; };

    for (const Pass& pass : passes)
    {
        const std::int64_t row = pass.row;
        const auto index = static_cast<std::size_t>(row);
        Spline spline;
        spline.elementId = elementIds[index];
        spline.card = std::string(types[row]);
        const std::string_view method = hasMethod.isValid(row) ? methods[row] : std::string_view{};
        const SplineKind kind = kindOf(spline.card, method, spline.elementId);
        if (pass.isOfLateralDofs && kind != SplineKind::Beam)
            continue;
        const std::string_view usage = hasUsage.isValid(row) ? usages[row] : std::string_view{"Both"};
        spline.movesBoxes = usage != "Force";
        spline.loadsStructure = usage != "Displacement";
        const std::string name = base::concatenate({spline.card, " ", std::to_string(spline.elementId)});

        // The boxes: BOX1 to BOX2 of an AeroSurfaceSpline or AeroBeamSpline, the items of the AeroBoxList of a
        // AeroSurfaceSplineBoxList or AeroBeamSplineBoxList.
        std::vector<std::int32_t> boxIds;
        if (hasAelist.isValid(row))
            boxIds = aelistItems(snapshot, aelists[index], spline.elementId);
        else
            for (std::int32_t id = firsts[index]; id <= lasts[index]; ++id)
                boxIds.push_back(id);
        bool hasBoxOfOtherPass = false;
        for (const std::int32_t id : boxIds)
            for (const std::size_t box : boxes.findAll(id))
            {
                // An interference element of a body is no surface: nothing moves it (AeroBoxes).
                if (boxes.isInterferenceDof(box))
                    continue;
                if (isLateralDof(box) == pass.isOfLateralDofs)
                    spline.boxes.push_back(box);
                else
                    hasBoxOfOtherPass = true;
            }
        if (spline.boxes.empty() && (pass.isOfLateralDofs || hasBoxOfOtherPass))
            continue;
        if (spline.boxes.empty())
            throw base::SolverError(
                base::concatenate({name, ": expected boxes of AeroLiftingPanel ", std::to_string(caeros[index]),
                                   ", found none; check its AeroSurfaceSpline.firstBox, "
                                   "AeroSurfaceSpline.lastBox or AeroBoxList"}));
        // An AeroSplineEquation gives one component of its box, the plunge or the slope; the other splines both.
        SplineCardRow ownCard;
        std::array<bool, 2> gives{true, true};
        if (kind == SplineKind::Equation)
        {
            const auto occurrence = static_cast<std::size_t>(
                std::count(seenEquations.begin(), seenEquations.end(), spline.elementId));
            seenEquations.push_back(spline.elementId);
            ownCard = cardRowOf(snapshot, spline.card, spline.elementId, occurrence,
                                {"component", "nodes", "components", "coefficients"}, name);
            const std::int32_t component =
                ownCard.fields->values<std::int32_t>("component")[static_cast<std::size_t>(ownCard.row)];
            if (component != PLUNGE_COMPONENT && component != PITCH_COMPONENT)
                throw base::SolverError(base::concatenate(
                    {name, ": expected the component 3 (the plunge of the box) or 5 (its rotation about its span), "
                           "found ",
                     std::to_string(component), "; the box of a lifting surface has these two"}));
            gives = {component == PLUNGE_COMPONENT, component == PITCH_COMPONENT};
        }
        else if (kind == SplineKind::Rigid)
            ownCard = cardRowOf(snapshot, spline.card, spline.elementId, 0, {"nodes", "components"}, name);
        for (const std::size_t box : spline.boxes)
            for (std::size_t dof = 0; dof < 2; ++dof)
            {
                if (!gives[dof])
                    continue;
                const std::size_t slot = 2 * box + dof;
                if ((spline.movesBoxes && isMoved[slot] != 0) || (spline.loadsStructure && isLoaded[slot] != 0))
                    throw base::SolverError(base::concatenate(
                        {name, ": box ", std::to_string(boxes[box].id),
                         " is already splined by another spline of the same usage (a box is splined once); "
                         "remove it from one of them"}));
                if (spline.movesBoxes)
                    isMoved[slot] = 1;
                if (spline.loadsStructure)
                    isLoaded[slot] = 1;
            }
        // The cards that write their structural degrees of freedom themselves.
        if (kind == SplineKind::Equation || kind == SplineKind::Rigid)
        {
            if (kind == SplineKind::Equation)
                fillEquation(ownCard, snapshot, reference, name, budget, spline);
            else
                fillRigid(ownCard, snapshot, reference, boxes, name, budget, spline);
            m_splines.push_back(std::move(spline));
            continue;
        }

        // The structural points, in the aerodynamic frame.
        std::vector<std::int32_t> points;
        for (std::size_t k = 0; k < nodeSplines.size(); ++k)
            if (nodeSplines[k] == spline.elementId)
                points.push_back(nodeIds[k]);
        std::vector<base::Vec3> pointPositions;
        for (const std::int32_t nodeId : points)
        {
            const auto found = std::lower_bound(gridIds.begin(), gridIds.end(), nodeId);
            if (found == gridIds.end() || *found != nodeId)
                throw base::SolverError(base::concatenate(
                    {name, ": expected grid points in its ", spline.card, ".nodeSetId, found ", std::to_string(nodeId),
                     ", which is not a grid point of the model; correct its IdList"}));
            const std::span<const double> p = positions[found - gridIds.begin()];
            pointPositions.push_back(reference.pointInAeroFrame({p[0], p[1], p[2]}));
        }

        // The frame of the spline: z the normal of its panel, x the flow in that plane (a surface spline) or y the axis
        // of its CID in that plane (a beam spline), from an origin on it.
        const base::Vec3 z = boxes[spline.boxes.front()].normal;
        base::Vec3 x = base::normalized(FLOW - base::dot(FLOW, z) * z);
        base::Vec3 y = base::cross(z, x);
        base::Vec3 origin = boxes[spline.boxes.front()].center;
        BeamSpline::Flexibility flexibility;
        if (kind == SplineKind::Beam)
        {
            const input::CardTable* card = snapshot.findAeroCardTable(spline.card);
            const std::optional<std::int64_t> cardRow =
                card != nullptr ? rowOf(card->ids(), spline.elementId) : std::nullopt;
            if (!cardRow)
                throw base::SolverError(base::concatenate(
                    {name, ": expected its card's fields (", spline.card, ".frameId, ", spline.card,
                     ".bendingTorsionRatio, ", spline.card, ".rotationFlexibilityX, ", spline.card,
                     ".rotationFlexibilityY) in the snapshot, found none; take the snapshot with the aero cards"}));
            const base::ContractReader& fields = card->reader();
            const std::int32_t frameId =
                fields.validity("frameId").isValid(*cardRow)
                    ? fields.values<std::int32_t>("frameId",
                                                  base::NullPolicy::Allow)[static_cast<std::size_t>(*cardRow)]
                    : 0;
            const std::string frameLabel = base::concatenate({"SPLINE ", spline.card, ".frameId"});
            const input::CoordinateFrame frame = frameOf(snapshot, frameId, frameLabel.c_str());
            // The axis of the spline is the y axis of a rectangular system: the j axis of the frame that defines a
            // cylindrical or spherical one is not that, so such a system is refused as the other aero readers do.
            if (frame.kind != input::CoordinateFrame::Kind::Rectangular)
                throw base::SolverError(base::concatenate(
                    {name, ": expected a rectangular ", spline.card,
                     ".frameId (its y axis is the axis of the beam spline), found the cylindrical or spherical system ",
                     std::to_string(frameId), "; use a RectFrameByPoints"}));
            const base::Vec3 axis =
                reference.directionInAeroFrame({frame.axes(0, 1), frame.axes(1, 1), frame.axes(2, 1)});
            y = base::normalized(axis - base::dot(axis, z) * z);
            x = base::cross(y, z);
            origin = reference.pointInAeroFrame(frame.origin);
            flexibility.dtor = realOr(fields, "bendingTorsionRatio", *cardRow, DEFAULT_TORSION_RATIO);
            flexibility.dthx = realOr(fields, "rotationFlexibilityX", *cardRow, NOT_ATTACHED);
            flexibility.dthy = realOr(fields, "rotationFlexibilityY", *cardRow, NOT_ATTACHED);
            // The beam spline of a body runs along the body, the flow, whatever the system of its card.
            if (boxes.isSlenderDof(spline.boxes.front()))
            {
                y = base::normalized(FLOW - base::dot(FLOW, z) * z);
                x = base::cross(y, z);
                origin = boxes[spline.boxes.front()].center;
            }
        }
        const double dz = realOr(table, "dz", row, 0.0);
        flexibility.dz = dz;
        const auto local = [&](base::Vec3 p) {
            return std::array<double, 2>{base::dot(p - origin, x), base::dot(p - origin, y)};
        };
        std::vector<std::array<double, 2>> targets;
        for (const std::size_t box : spline.boxes)
            targets.push_back(local(boxes[box].center));
        // The slope along the flow in the plane of the box: ∂h/∂x along the spline's x, ∂h/∂y along its y.
        const base::Vec3 flowInPlane = base::normalized(FLOW - base::dot(FLOW, z) * z);
        const double alongX = base::dot(flowInPlane, x);
        const double alongY = base::dot(flowInPlane, y);

        if (kind == SplineKind::Surface)
        {
            std::vector<std::array<double, 2>> coordinates;
            for (const base::Vec3& p : pointPositions)
                coordinates.push_back(local(p));
            // The finite plate: the mesh its card asks for over the points and the boxes.
            if (method == FINITE_METHOD)
            {
                if (keepGeometry)
                    throw base::UnsupportedCardError(base::concatenate(
                        {name, ": the design derivatives of the finite plate spline are not supported by this "
                               "version; use the infinite plate spline in a design"}));
                const SplineCardRow card =
                    cardRowOf(snapshot, spline.card, spline.elementId, 0, {"elemCountX", "elemCountY"}, name);
                const auto countOf = [&card](const char* column)
                {
                    const std::int32_t count =
                        card.fields->values<std::int32_t>(column)[static_cast<std::size_t>(card.row)];
                    return static_cast<std::size_t>(std::max<std::int32_t>(1, count));
                };
                const FinitePlateSpline::Mesh mesh{countOf("elemCountX"), countOf("elemCountY")};
                SurfaceSpline::Interpolation interpolation =
                    FinitePlateSpline::interpolate(coordinates, dz, targets, mesh, budget);
                spline.matrix = linalg::DenseMatrix(budget, 2 * spline.boxes.size(), points.size(), "spline matrix");
                for (std::size_t b = 0; b < spline.boxes.size(); ++b)
                    for (std::size_t i = 0; i < points.size(); ++i)
                    {
                        spline.matrix(2 * b, i) = interpolation.plunge(b, i);
                        spline.matrix(2 * b + 1, i) = interpolation.slope(b, i);
                    }
                spline.nodes = points;
                spline.directions.assign(points.size(), z);
                spline.isRotation.assign(points.size(), 0);
                m_splines.push_back(std::move(spline));
                continue;
            }
            // The plate's function, or the Wendland function of a radial interpolation.
            SurfaceSpline::Kernel kernel;
            if (method == RADIAL_METHOD)
            {
                if (keepGeometry)
                    throw base::UnsupportedCardError(base::concatenate(
                        {name,
                         ": the design derivatives of the radial interpolation of an AeroSurfaceSplineBoxList are not "
                         "supported by this version; use the infinite plate spline in a design"}));
                kernel = radialKernelOf(
                    cardRowOf(snapshot, spline.card, spline.elementId, 0, {"functionKind", "coreRadius"}, name),
                    spline.card, name);
            }
            else if (keepGeometry)
                spline.geometry = std::make_unique<SurfaceSpline::Geometry>();
            spline.xAxis = x;
            spline.yAxis = y;
            SurfaceSpline::Interpolation interpolation =
                SurfaceSpline::interpolate(coordinates, dz, targets, budget, spline.geometry.get(), kernel);
            spline.matrix = linalg::DenseMatrix(budget, 2 * spline.boxes.size(), points.size(), "spline matrix");
            for (std::size_t b = 0; b < spline.boxes.size(); ++b)
                for (std::size_t i = 0; i < points.size(); ++i)
                {
                    spline.matrix(2 * b, i) = interpolation.plunge(b, i);
                    spline.matrix(2 * b + 1, i) = interpolation.slope(b, i);
                }
            spline.nodes = points;
            spline.directions.assign(points.size(), z);
            spline.isRotation.assign(points.size(), 0);
        }
        else
        {
            std::vector<double> stations;
            for (const base::Vec3& p : pointPositions)
                stations.push_back(base::dot(p - origin, y));
            spline.xAxis = x;
            spline.yAxis = y;
            spline.alongX = alongX;
            spline.alongY = alongY;
            BeamSpline::Interpolation interpolation;
            if (method == RADIAL_METHOD)
            {
                if (keepGeometry)
                    throw base::UnsupportedCardError(base::concatenate(
                        {name,
                         ": the design derivatives of the radial interpolation of an AeroBeamSplineBoxList are not "
                         "supported by this version; use the beam method in a design"}));
                const SurfaceSpline::Kernel kernel = radialKernelOf(
                    cardRowOf(snapshot, spline.card, spline.elementId, 0, {"functionKind", "coreRadius"}, name),
                    spline.card, name);
                interpolation = RadialBeamSpline::interpolate(stations, flexibility, kernel, targets, budget);
            }
            else
            {
                if (keepGeometry)
                    spline.beamGeometry = std::make_unique<BeamSpline::Geometry>();
                interpolation =
                    BeamSpline::interpolate(stations, flexibility, targets, budget, spline.beamGeometry.get());
            }
            const std::size_t unknowns = 3 * points.size();
            spline.matrix = linalg::DenseMatrix(budget, 2 * spline.boxes.size(), unknowns, "spline matrix");
            for (std::size_t b = 0; b < spline.boxes.size(); ++b)
                for (std::size_t u = 0; u < unknowns; ++u)
                {
                    spline.matrix(2 * b, u) = interpolation.plunge(b, u);
                    spline.matrix(2 * b + 1, u) =
                        alongX * interpolation.slope(b, u) + alongY * interpolation.spanSlope(b, u);
                }
            for (const std::int32_t nodeId : points)
            {
                spline.nodes.insert(spline.nodes.end(), {nodeId, nodeId, nodeId});
                spline.directions.insert(spline.directions.end(), {z, x, y});
                spline.isRotation.insert(spline.isRotation.end(), {0, 1, 1});
            }
        }
        m_splines.push_back(std::move(spline));
    }
}

SplineMatrix SplineMatrix::derivative(const Velocity& velocity, base::MemoryBudget& budget) const
{
    SplineMatrix out(*m_boxes, m_reference);
    for (const auto& spline : m_splines)
    {
        if (std::none_of(spline.nodes.begin(), spline.nodes.end(),
                         [&](auto id) { return base::norm(velocity(id)) != 0; }))
            continue;
        // The matrix of an AeroSplineEquation is its coefficients, which no grid point moves: its rate is zero. That
        // of an AeroRigidSpline follows its points, and its rate is not written.
        if (spline.card == "AeroRigidSpline")
            throw base::UnsupportedCardError(base::concatenate(
                {"AeroRigidSpline ", std::to_string(spline.elementId),
                 ": the derivative of a rigid spline with the positions of its grid points is not supported by this "
                 "version; leave its grid points out of the shape variables"}));
        auto& rate = out.m_splines.emplace_back();
        rate.nodes = spline.nodes;
        rate.boxes = spline.boxes;
        rate.movesBoxes = spline.movesBoxes;
        rate.loadsStructure = spline.loadsStructure;
        rate.isRotation = spline.isRotation;
        rate.directions = spline.directions;
        rate.matrix = linalg::DenseMatrix(budget, 2 * rate.boxes.size(), rate.nodes.size(), "spline transfer rates");
        if (spline.geometry)
        {
            std::vector<std::array<double, 2>> speeds;
            for (auto id : spline.nodes)
            {
                const auto v = m_reference.directionInAeroFrame(velocity(id));
                speeds.push_back({base::dot(v, spline.xAxis), base::dot(v, spline.yAxis)});
            }
            const auto rates = spline.geometry->derivative(speeds, budget);
            for (std::size_t b = 0; b < rate.boxes.size(); ++b)
                for (std::size_t i = 0; i < rate.nodes.size(); ++i)
                {
                    rate.matrix(2 * b, i) = rates.plunge(b, i);
                    rate.matrix(2 * b + 1, i) = rates.slope(b, i);
                }
        }
        else if (spline.beamGeometry)
        {
            std::vector<double> speeds;
            for (std::size_t i = 0; i < spline.nodes.size(); i += 3)
                speeds.push_back(base::dot(m_reference.directionInAeroFrame(velocity(spline.nodes[i])), spline.yAxis));
            const auto rates = spline.beamGeometry->derivative(speeds, budget);
            for (std::size_t b = 0; b < rate.boxes.size(); ++b)
                for (std::size_t i = 0; i < rate.nodes.size(); ++i)
                {
                    rate.matrix(2 * b, i) = rates.plunge(b, i);
                    rate.matrix(2 * b + 1, i) =
                        spline.alongX * rates.slope(b, i) + spline.alongY * rates.spanSlope(b, i);
                }
        }
        else
            throw base::SolverError("spline interpolation factors were not retained");
    }
    return out;
}

BoxMotion SplineMatrix::boxMotion(const std::function<PointMotion(std::int32_t)>& motionOf) const
{
    BoxMotion motion{std::vector<double>(m_boxes->size(), 0.0), std::vector<double>(m_boxes->size(), 0.0)};
    for (const Spline& spline : m_splines)
    {
        if (!spline.movesBoxes)
            continue;
        for (std::size_t u = 0; u < spline.nodes.size(); ++u)
        {
            const PointMotion point = motionOf(spline.nodes[u]);
            const base::Vec3 vector =
                m_reference.directionInAeroFrame(spline.isRotation[u] != 0 ? point.rotation : point.translation);
            const double value = base::dot(spline.directions[u], vector);
            if (value == 0.0)
                continue;
            for (std::size_t b = 0; b < spline.boxes.size(); ++b)
            {
                motion.plunge[spline.boxes[b]] += spline.matrix(2 * b, u) * value;
                motion.slope[spline.boxes[b]] += spline.matrix(2 * b + 1, u) * value;
            }
        }
    }
    return motion;
}

std::vector<SplineMatrix::PointLoad> SplineMatrix::structuralLoads(std::span<const double> boxForces) const
{
    const AeroBoxes& boxes = *m_boxes;
    std::vector<PointLoad> loads;
    for (const Spline& spline : m_splines)
    {
        if (!spline.loadsStructure)
            continue;
        for (std::size_t u = 0; u < spline.nodes.size(); ++u)
        {
            double load = 0.0;
            for (std::size_t b = 0; b < spline.boxes.size(); ++b)
            {
                const AeroBox& box = boxes[spline.boxes[b]];
                // The force at the force point is the force and the moment F (x_f − x_c) at the center, along the flow
                // in the plane of the box.
                const base::Vec3 flowInPlane = base::normalized(FLOW - base::dot(FLOW, box.normal) * box.normal);
                const double arm = base::dot(box.forcePoint - box.center, flowInPlane);
                const double force = boxForces[spline.boxes[b]];
                load += spline.matrix(2 * b, u) * force + spline.matrix(2 * b + 1, u) * force * arm;
            }
            loads.push_back(pointLoadOf(spline, u, load));
        }
    }
    return loads;
}

std::vector<SplineMatrix::PointLoad> SplineMatrix::structuralLoads(std::span<const double> centerForces,
                                                                   std::span<const double> centerMoments) const
{
    std::vector<PointLoad> loads;
    for (const Spline& spline : m_splines)
    {
        if (!spline.loadsStructure)
            continue;
        for (std::size_t u = 0; u < spline.nodes.size(); ++u)
        {
            // The transpose of the plunge and slope rows of each box.
            double load = 0.0;
            for (std::size_t b = 0; b < spline.boxes.size(); ++b)
                load += spline.matrix(2 * b, u) * centerForces[spline.boxes[b]] +
                        spline.matrix(2 * b + 1, u) * centerMoments[spline.boxes[b]];
            loads.push_back(pointLoadOf(spline, u, load));
        }
    }
    return loads;
}

std::vector<SplineMatrix::PointLoad> SplineMatrix::slopeLoads(std::span<const double> weights) const
{
    std::vector<PointLoad> loads;
    for (const Spline& spline : m_splines)
    {
        if (!spline.movesBoxes)
            continue;
        for (std::size_t u = 0; u < spline.nodes.size(); ++u)
        {
            double load = 0.0;
            for (std::size_t b = 0; b < spline.boxes.size(); ++b)
                load += spline.matrix(2 * b + 1, u) * weights[spline.boxes[b]];
            loads.push_back(pointLoadOf(spline, u, load));
        }
    }
    return loads;
}

SplineMatrix::PointLoad SplineMatrix::pointLoadOf(const Spline& spline, std::size_t unknown, double load) const
{
    PointLoad point;
    point.nodeId = spline.nodes[unknown];
    const base::Vec3 vector = m_reference.aeroFrame.axes * (load * spline.directions[unknown]);
    if (spline.isRotation[unknown] != 0)
        point.moment = vector;
    else
        point.force = vector;
    return point;
}

} // namespace oos::aero
