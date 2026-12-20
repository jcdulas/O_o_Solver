#include "oos/elements/mixedHybrid/families/MixedHybridShellFamily.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/elements/mixedHybrid/families/LocalMap.hpp"
#include "oos/elements/mixedHybrid/geometry/ReferenceShapes.hpp"
#include "oos/elements/mixedHybrid/model/MixedHybridModel.hpp"
#include "oos/elements/mixedHybrid/shell/ShellElement.hpp"
#include "oos/elements/mixedHybrid/shell/ShellGeometry.hpp"
#include "oos/elements/mixedHybrid/shell/ShellPointLaw.hpp"
#include "oos/elements/shells/Laminate.hpp"
#include "oos/elements/shells/ShellPressure.hpp"
#include "oos/elements/shells/ShellRecovery.hpp"
#include "oos/elements/shells/ShellTemperature.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace oos::elements::mixedHybrid
{

namespace
{

// The coupling of a laminate about the middle of its stack below this fraction of its membrane stiffness times its
// thickness is the round-off of its plies (couplesMembraneAndBending).
constexpr double COUPLING_RATIO = 1e-6;

// A distance from the surface of the grid points to the middle of the material below this fraction of the thickness
// is the round-off of the plies of a centred laminate (materialDistanceOf).
constexpr double OFF_SURFACE_RATIO = 1e-6;

// The model's shell of a batch row, which check() accepted (a row it refused is a bug of the caller).
const MixedShell& requiredShell(const MixedHybridModel& model, const ElementBatchView& view, std::int64_t row)
{
    const MixedShell* shell = model.shellOf(view.card(), row);
    if (shell == nullptr)
        throw std::logic_error(
            base::concatenate({"MixedHybridShellFamily: element ", std::to_string(view.elementId(row)), " of ",
                               view.card(), " was not accepted by check() (a bug of O_o_Solver: report it)"}));
    return *shell;
}

// What the facets ask of an element beside the operators of the stress recovery: the stiffness, the mass, or
// neither (the recovery, the thermal loads and the geometric stiffness).
constexpr ShellMatrixRequest WITH_STIFFNESS{true, false};
constexpr ShellMatrixRequest WITH_MASS{false, true};
constexpr ShellMatrixRequest RECOVERY_OPERATORS{false, false};

// The element of a shell with its matrices (those `request` asks).
ShellElementData shellElementOf(const MixedHybridModel& model, const MixedShell& shell,
                                const ShellMatrixRequest& request)
{
    std::variant<ShellElementData, std::string> element =
        model.shellPart()->elementWithMatrices(shell.partIndex, request);
    // check() builds the matrices of the elements the model keeps; in a larger model it checks the section and the
    // geometry of the others, and their matrices may refuse them here.
    if (const std::string* message = std::get_if<std::string>(&element))
        throw base::SolverError(
            base::concatenate({"shell element ", std::to_string(shell.elementId), " of ", MIXED_HYBRID_FORMULATION,
                               ": ", *message, "; its geometry or its section makes its matrices singular: check "
                                               "its grid points, its thickness and its material"}));
    return std::get<ShellElementData>(std::move(element));
}

// The map of the local unknowns of a shell to its DOFs.
LocalMap shellMapOf(const ElementBatchView& view, const MixedHybridModel& model, const MixedShell& shell)
{
    const ShellPart& part = *model.shellPart();
    return localMapOf(view, model.partDofs(part.localUnknowns(shell.partIndex), part.localSigns(shell.partIndex)));
}

// The iterations of the search of the point of the patch of a quadrilateral's corners closest to a position, and the
// step in the reference coordinates below which it stops (Gauss-Newton converges quadratically from the centre on an
// element that the formulation accepts: a few iterations).
constexpr int CLOSEST_POINT_ITERATIONS = 30;
constexpr double CLOSEST_POINT_STEP = 1.0e-13;

// The weights of the corners of a shell at the point of the patch of its corner positions X_k closest to the position
// x, for the temperatures the card's other families give at the corners (interpolated by their shape functions): on a
// triangle the barycentric coordinates of x projected on its plane; on a quadrilateral the bilinear functions
// N_k = (1 + r r_k)(1 + s s_k) / 4 at the (r, s) that minimise |Σ N_k X_k − x| (Gauss-Newton from the centre: the
// patch of a warped element is curved, and the formulation reads the temperatures at the points of its own surface).
std::array<double, 4> cornerWeightsAt(const std::array<SpaceVector, 4>& corners, std::size_t cornerCount,
                                      const SpaceVector& x)
{
    const auto dot = [](const SpaceVector& a, const SpaceVector& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    const auto minus = [](const SpaceVector& a, const SpaceVector& b)
    { return SpaceVector{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; };
    // The solution of the 2 × 2 normal equations [aa ab; ab bb] [u v] = [ra rb].
    const auto solve = [](double aa, double ab, double bb, double ra, double rb)
    {
        const double determinant = aa * bb - ab * ab;
        return std::array<double, 2>{(bb * ra - ab * rb) / determinant, (aa * rb - ab * ra) / determinant};
    };
    if (cornerCount == 3)
    {
        const SpaceVector e1 = minus(corners[1], corners[0]);
        const SpaceVector e2 = minus(corners[2], corners[0]);
        const SpaceVector d = minus(x, corners[0]);
        const std::array<double, 2> l = solve(dot(e1, e1), dot(e1, e2), dot(e2, e2), dot(e1, d), dot(e2, d));
        return {1.0 - l[0] - l[1], l[0], l[1], 0.0};
    }
    double r = 0.0;
    double s = 0.0;
    const auto weights = [&](double rr, double ss)
    {
        std::array<double, 4> n{};
        for (std::size_t k = 0; k < 4; ++k)
            n[k] = 0.25 * (1.0 + REFERENCE_SQUARE[k][0] * rr) * (1.0 + REFERENCE_SQUARE[k][1] * ss);
        return n;
    };
    for (int iteration = 0; iteration < CLOSEST_POINT_ITERATIONS; ++iteration)
    {
        SpaceVector residual{-x[0], -x[1], -x[2]};
        SpaceVector alongR{};
        SpaceVector alongS{};
        const std::array<double, 4> n = weights(r, s);
        for (std::size_t k = 0; k < 4; ++k)
        {
            const double dr = 0.25 * REFERENCE_SQUARE[k][0] * (1.0 + REFERENCE_SQUARE[k][1] * s);
            const double ds = 0.25 * REFERENCE_SQUARE[k][1] * (1.0 + REFERENCE_SQUARE[k][0] * r);
            for (std::size_t c = 0; c < 3; ++c)
            {
                residual[c] += n[k] * corners[k][c];
                alongR[c] += dr * corners[k][c];
                alongS[c] += ds * corners[k][c];
            }
        }
        const std::array<double, 2> step = solve(dot(alongR, alongR), dot(alongR, alongS), dot(alongS, alongS),
                                                 -dot(alongR, residual), -dot(alongS, residual));
        r += step[0];
        s += step[1];
        if (std::abs(step[0]) + std::abs(step[1]) < CLOSEST_POINT_STEP)
            break;
    }
    return weights(r, s);
}

// The corner positions of a shell (basic system).
std::array<SpaceVector, 4> cornerPositionsOf(const ShellPart& part, const MixedShell& shell)
{
    std::array<SpaceVector, 4> corners{};
    for (std::size_t k = 0; k < shell.cornerCount; ++k)
        corners[k] = part.input().grids[shell.part.corners.at(k)].position;
    return corners;
}

// The temperatures of a shell in a case as the formulation reads them (T0 the change at the reference surface, T1 the
// gradient through the thickness, at a position), from the change the card's other families read
// (resolveShellTemperature: uniform or at the corners), and the thermal terms of the element; empty without
// temperatures or with a zero change.
struct ShellCaseTemperatures
{
    TemperatureAtPosition at;
    std::optional<ShellThermalLoad> load;
};

ShellCaseTemperatures caseTemperaturesOf(const ElementBatchView& view, std::int64_t row, const ShellPart& part,
                                         const MixedShell& shell, const ShellElementData& element,
                                         const ElementTemperatures* temperatures)
{
    ShellCaseTemperatures result;
    if (temperatures == nullptr)
        return result;
    const std::span<const std::int32_t> cornerRows(shell.gridRows.data(), shell.cornerCount);
    const ShellTemperatureChange change =
        resolveShellTemperature(view, row, *temperatures, cornerRows, shell.classicSection).required();
    if (change.isZero())
        return result;
    if (change.hasCornerValues)
    {
        const std::array<SpaceVector, 4> corners = cornerPositionsOf(part, shell);
        const std::size_t count = shell.cornerCount;
        result.at = [corners, count, change](const SpaceVector& x)
        {
            const std::array<double, 4> weights = cornerWeightsAt(corners, count, x);
            double rise = 0.0;
            for (std::size_t k = 0; k < count; ++k)
                rise += weights[k] * change.atCorners[k];
            return std::array<double, 2>{rise, change.gradient};
        };
    }
    else
    {
        const std::array<double, 2> uniform{change.deltaT, change.gradient};
        result.at = [uniform](const SpaceVector&) { return uniform; };
    }
    result.load = part.thermalLoad(element, result.at);
    return result;
}

// The mass of a non-structural mass m per unit area of the surface of the grid points (the NSM cards): m ∫ uᵀ u dA, u
// the displacement of the local unknowns there (pointKinematics), on the rule of the element (the rule of its own
// mass).
Matrix addedMassOf(const ShellPart& part, const ShellElementData& element, double massPerArea)
{
    const ShellReferenceElement& re = part.referenceElement(element);
    const ShellElementDefinition definition = element.definition();
    const std::size_t n = element.matrices.unknownCount;
    Matrix mass(n, n);
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry g = volumeGeometry(definition, re.h1Count, q);
        const Matrix u = pointKinematics(re, definition, q, g, n).first;
        const double weight = massPerArea * re.weights[q] * g.j;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                mass(i, j) += weight * (u(0, i) * u(0, j) + u(1, i) * u(1, j) + u(2, i) * u(2, j));
    }
    return mass;
}

// The volume of a shell, ∫ t μ dA on the rule of the element (the rule of its mass): t the thickness of the section
// at the point, μ the area of the middle surface of its material over that of the grid points (offsetArea at the
// offset and the middle of a laminate off its reference surface; 1 on a flat element and without either). It is what
// the translational inertia of the element is the density times (the I0 of sectionAtGeometry without the
// non-structural mass), and a sum over the points of a symmetric rule: the corner the element starts from changes
// only the order of its terms.
double shellVolumeOf(const ShellPart& part, const MixedShell& shell)
{
    const ShellElementData element = part.element(shell.partIndex);
    const ShellReferenceElement& re = part.referenceElement(element);
    const ShellElementDefinition definition = element.definition();
    double volume = 0.0;
    for (std::size_t q = 0; q < re.points.size(); ++q)
    {
        const PointGeometry g = volumeGeometry(definition, re.h1Count, q);
        const double thickness = definition.section->thicknessAt(re.points[q][0], re.points[q][1]);
        const double middle = definition.offset + definition.section->at(re.points[q][0], re.points[q][1], g.e).middle;
        const double areaRatio = middle == 0.0 || isFlatPoint(g) ? 1.0 : offsetArea(g, middle);
        volume += re.weights[q] * g.j * thickness * areaRatio;
    }
    return volume;
}

// The components (11, 22, 12) of a plane symmetric tensor in the frame turned by the angle φ (cosine c, sine s) about
// the normal: t'11 = c² t11 + s² t22 + 2cs t12, t'22 = s² t11 + c² t22 − 2cs t12, t'12 = cs (t22 − t11) + (c² − s²)
// t12. `engineering`: the third component is the engineering shear 2 t12.
std::array<double, 3> turnedTensor(const std::array<double, 3>& t, double c, double s, bool engineering)
{
    const double shear = engineering ? 0.5 * t[2] : t[2];
    const double t11 = c * c * t[0] + s * s * t[1] + 2.0 * c * s * shear;
    const double t22 = s * s * t[0] + c * c * t[1] - 2.0 * c * s * shear;
    const double t12 = c * s * (t[1] - t[0]) + (c * c - s * s) * shear;
    return {t11, t22, engineering ? 2.0 * t12 : t12};
}

// The state of a shell at one place in the output frame of the card's other families (spec section 10.2), and the
// angle φ of that frame from the local frame of the element (e1, e2) there: its x axis the side G1-G2 projected on
// the tangent plane, e1' = unit(side − (side · n) n) = cos φ e1 + sin φ e2. The formulation's curvature has the sign
// of ε(z) = e + z κ, the output's that of ε(z) = ε_m − z κ (ShellRecovery.hpp): κ_out = −κ. The moments are ∫σ z dz
// in both, the shear forces ∫τ dz on the faces of normal e1', e2'.
struct OutputPlace
{
    ShellPlaceState state;
    double angle = 0.0; // φ
};

OutputPlace outputPlaceOf(const ShellPointState& point, const SpaceVector& side, std::int32_t nodeId)
{
    const SpaceVector& n = point.normal;
    const double along = side[0] * n[0] + side[1] * n[1] + side[2] * n[2];
    const SpaceVector projected{side[0] - along * n[0], side[1] - along * n[1], side[2] - along * n[2]};
    const SpaceVector& e1 = point.frame[0];
    const SpaceVector& e2 = point.frame[1];
    const double x1 = projected[0] * e1[0] + projected[1] * e1[1] + projected[2] * e1[2];
    const double x2 = projected[0] * e2[0] + projected[1] * e2[1] + projected[2] * e2[2];
    const double angle = std::atan2(x2, x1);
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const std::array<double, 8>& r = point.resultants;
    const std::array<double, 8>& e = point.strains;
    OutputPlace place;
    place.angle = angle;
    ShellPlaceState& state = place.state;
    state.nodeId = nodeId;
    state.thickness = point.thickness;
    state.membraneStrain = turnedTensor({e[0], e[1], e[2]}, c, s, true);
    const std::array<double, 3> curvature = turnedTensor({e[3], e[4], e[5]}, c, s, true);
    state.curvature = {-curvature[0], -curvature[1], -curvature[2]};
    state.membraneForce = turnedTensor({r[0], r[1], r[2]}, c, s, false);
    state.moment = turnedTensor({r[3], r[4], r[5]}, c, s, false);
    state.shearForce = {c * r[6] + s * r[7], -s * r[6] + c * r[7]};
    state.temperature.deltaT = point.thermal[0];
    state.temperature.gradient = point.thermal[1];
    return place;
}

// The places of a shell for its displacements (its centre, then its corners in the order of the card) in the output
// frame, and its section in that frame at the centre (the ply angles from the output x axis).
struct OutputPlaces
{
    std::vector<ShellPlaceState> states;
    elements::ShellSection section;
};

OutputPlaces outputPlacesOf(const ElementBatchView& view, const MixedHybridModel& model, const MixedShell& shell,
                            const NodalDisplacements& displacements)
{
    const ShellPart& part = *model.shellPart();
    // PERFORMANCE: the recovery reads the element at its centre and its corners, not at the points of its rule: a
    // case without temperatures (whose thermal load is integrated on the rule) takes the element as the part keeps
    // it, without building the tables of its points nor copying its matrices, once per case (each mode of an
    // eigenvalue analysis).
    const std::shared_ptr<const ShellElementData> kept =
        displacements.temperatures == nullptr ? part.keptElement(shell.partIndex) : nullptr;
    const std::optional<ShellElementData> built =
        kept ? std::nullopt : std::optional<ShellElementData>(shellElementOf(model, shell, RECOVERY_OPERATORS));
    const ShellElementData& element = kept ? *kept : *built;
    const Vector x = localUnknowns(shellMapOf(view, model, shell), displacements);
    const ShellCaseTemperatures temperatures =
        caseTemperaturesOf(view, shell.batchRow, part, shell, element, displacements.temperatures);
    const ShellRecovery recovery =
        part.recover(element, x, temperatures.load ? &temperatures.load->momentTerm : nullptr, temperatures.at, {});
    const SpaceVector& g1 = part.input().grids[shell.part.corners.at(0)].position;
    const SpaceVector& g2 = part.input().grids[shell.part.corners.at(1)].position;
    const SpaceVector side{g2[0] - g1[0], g2[1] - g1[1], g2[2] - g1[2]};
    OutputPlaces places;
    const OutputPlace centre = outputPlaceOf(recovery.centre.state, side, 0);
    places.states.push_back(centre.state);
    for (std::size_t c = 0; c < recovery.corners.size(); ++c)
        places.states.push_back(
            outputPlaceOf(recovery.corners[c].state, side, part.input().grids[shell.part.corners.at(c)].id).state);
    // ShellPointState::angle is the material axis from e1: from the output x axis it is angle − φ.
    places.section = shell.classicSection.rotatedToElementFrame(recovery.centre.state.angle - centre.angle);
    return places;
}

} // namespace

ShellInteriorDefect shellDefects(const ElementBatchView& view, std::int64_t row, const NodalDisplacements& field,
                                 bool testInterior, std::vector<ShellEdgeDefect>& defects)
{
    const auto& model = MixedHybridModel::of(view.index());
    const ShellPart& part = *model.shellPart();
    const MixedShell& shell = requiredShell(model, view, row);
    const auto& edges = part.elementAtPoints(shell.partIndex).edges;
    if (std::none_of(edges.begin(), edges.end(), [&](auto edge) { return part.edgeDegree(edge) == 3; }))
        return {shell.partIndex};
    const auto kept = field.temperatures ? nullptr : part.keptElement(shell.partIndex);
    const auto built =
        kept ? std::nullopt : std::optional<ShellElementData>(shellElementOf(model, shell, RECOVERY_OPERATORS));
    const auto& element = kept ? *kept : *built;
    const Vector x = localUnknowns(shellMapOf(view, model, shell), field);
    const auto thermal = caseTemperaturesOf(view, row, part, shell, element, field.temperatures);
    const auto coefficients = solutionCoefficients(part.referenceElement(element), element, x,
                                                   thermal.load ? &thermal.load->momentTerm : nullptr, thermal.at);
    appendTraceDefects(part, shell.partIndex, element, x, coefficients, thermal.at, defects);
    if (testInterior && element.degree == 3 && !element.kirchhoff && part.carriesMoments(shell.partIndex))
        return directorEquilibrium(part, shell.partIndex, element, x, coefficients, field.bodyAcceleration);
    return {shell.partIndex};
}

MixedHybridShellFamily::MixedHybridShellFamily(std::unique_ptr<ElementFamily> classic) : m_classic(std::move(classic))
{
}

void MixedHybridShellFamily::check(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    if (view.rowCount() == 0)
        return;
    if (view.entities() == nullptr)
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "formulation-layout-missing";
        diagnostic.card = view.card();
        diagnostic.message = base::concatenate(
            {"expected the ", view.card(), " elements of ", MIXED_HYBRID_FORMULATION,
             " to be computed with the entities of the model's edges, found an element view without them (a path "
             "that does not carry the formulation yet: run the model on the full path)"});
        sink.report(std::move(diagnostic));
        return;
    }
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    for (base::Diagnostic& problem : model.elementProblems(view.card()))
        sink.report(std::move(problem));
    std::int32_t warnedProperty = 0;
    for (std::int64_t row = 0; row < view.rowCount(); ++row)
        if (const MixedShell* shell = model.shellOf(view.card(), row))
            reportSectionWarnings(shell->classicSection, warnedProperty, sink);
    // Every row read: the ShellPart refused the whole mesh when it is not usable (the model's problems say why).
    if (model.shellPart() == nullptr || !model.shellPart()->usable())
        return;
}

void MixedHybridShellFamily::computeStiffness(const ElementBatchView& view, ElementRange range,
                                              ElementMatrixBlock& block) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const MixedShell& shell = requiredShell(model, view, row);
        const LocalMap map = shellMapOf(view, model, shell);
        // PERFORMANCE: the stiffness of an element the part keeps is read where it is kept. Asking the element
        // (shellElementOf) copies its matrices and forms the tables of its points again, which the assembly does not
        // read: a third of the time of the assembly of the stiffness on the roof of Scordelis and Lo.
        const std::shared_ptr<const ShellElementData> kept = model.shellPart()->keptElement(shell.partIndex);
        if (kept && !kept->matrices.stiffness.empty())
        {
            block.append(row, map.dofs, congruent(kept->matrices.stiffness, map));
            continue;
        }
        const ShellElementData element = shellElementOf(model, shell, WITH_STIFFNESS);
        block.append(row, map.dofs, congruent(element.matrices.stiffness, map));
    }
}

bool MixedHybridShellFamily::appendStiffnessDofs(const ElementBatchView& view, ElementRange range,
                                                 ElementMatrixBlock& block) const
{
    // the DOFs of the map of each shell, which computeStiffness appends with the matrix carried to them
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    for (std::int64_t row = range.first; row < range.last; ++row)
        block.appendDofs(row, shellMapOf(view, model, requiredShell(model, view, row)).dofs);
    return true;
}

FieldUse MixedHybridShellFamily::designFieldUse(const DesignedField& field) const
{
    // The surface pressure is integrated on fixed geometry for a ShellProp thickness field.
    return isShellThickness(field) ? FieldUse::all().withoutDistributedLoads() : ElementFamily::designFieldUse(field);
}

namespace
{

// Whether the surface of an element is flat at every point of its rule (ShellPointLaw::isFlatPoint).
bool isFlatElement(const MixedHybridModel& model, const ShellElementData& element)
{
    const ShellReferenceElement& re = model.shellPart()->referenceElement(element);
    const ShellElementDefinition definition = element.definition();
    for (std::size_t q = 0; q < re.points.size(); ++q)
        if (!isFlatPoint(volumeGeometry(definition, re.h1Count, q)))
            return false;
    return true;
}

} // namespace

bool MixedHybridShellFamily::stiffnessFieldDerivative(const ElementBatchView& view, std::int64_t row,
                                                      const DesignedField& field, ElementMatrixBlock& block) const
{
    if (!isShellThickness(field))
        return false;
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const MixedShell& shell = requiredShell(model, view, row);
    const auto& section = shell.classicSection;
    const auto flag = view.columns().values<std::int32_t>("thicknessFlag")[static_cast<std::size_t>(row)];
    const auto corners = view.columns().fixedLists<double>("cornerThickness")[row].first(shell.cornerCount);
    if (section.propId != field.id || section.hasCoupling || shell.part.offset.value_or(shell.part.section.offset) != 0.0 ||
        !cornersFollowThickness(section, flag, corners))
        return false;

    // At fixed geometry and proportional corner thicknesses, the membrane and shear terms scale with t.
    // For a centred uncoupled section the moment pairing G is geometric and its compliance scales with t^-3.
    // Thus the eliminated bending term B = G^T C^-1 G scales with t^3, and dK/dt = (K + 2 B)/t. On a curved element
    // the law of the section has the terms of its curvature (ShellPointLaw.hpp), which couple t and t³: no closed form.
    const ShellElementData element = shellElementOf(model, shell, WITH_STIFFNESS);
    if (!isFlatElement(model, element))
        return false;
    const auto& matrices = element.matrices;
    Matrix rate = matrices.stiffness;
    if (section.hasBending)
        rate += 2.0 * symmetricPart(transposeTimes(matrices.pairing, matrices.complianceInverse * matrices.pairing));
    rate *= 1.0 / section.thickness;
    const LocalMap map = shellMapOf(view, model, shell);
    block.append(row, map.dofs, congruent(rate, map));
    return true;
}

namespace
{

// The mass of a shell on its local unknowns: the consistent mass whatever options.formulation asks (spec section 8),
// with the mass per area that the NSM cards add (that of the property is in the section).
Matrix localMassOf(const MixedHybridModel& model, const MixedShell& shell, std::int64_t row, const MassOptions& options)
{
    const double added =
        options.addedNonStructuralMass.empty() ? 0.0 : options.addedNonStructuralMass[static_cast<std::size_t>(row)];
    // PERFORMANCE: the mass of an element the part keeps with it is read where it is kept (a second use of the
    // mass: shellElementOf copies the matrices and forms the tables of the points again). The added mass is
    // integrated on these tables: it takes the element whole.
    const std::shared_ptr<const ShellElementData> kept = model.shellPart()->keptElement(shell.partIndex);
    if (kept && kept->matrices.mass.has_value() && added == 0.0)
        return *kept->matrices.mass;
    const ShellElementData element = shellElementOf(model, shell, WITH_MASS);
    if (!element.matrices.mass)
        throw std::logic_error("MixedHybridShellFamily: the ShellPart was built without the masses");
    Matrix mass = *element.matrices.mass;
    if (added != 0.0)
        mass += addedMassOf(*model.shellPart(), element, added);
    return mass;
}

} // namespace

void MixedHybridShellFamily::computeMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                                         ElementMatrixBlock& block) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const MixedShell& shell = requiredShell(model, view, row);
        const LocalMap map = shellMapOf(view, model, shell);
        block.append(row, map.dofs, congruent(localMassOf(model, shell, row, options), map));
    }
}

void MixedHybridShellFamily::computeCentrifugalStiffness(const ElementBatchView& view, ElementRange range,
                                                         const MassOptions& options, const base::Mat3& gradient,
                                                         ElementMatrixBlock& block) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const ShellPart& part = *model.shellPart();
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const MixedShell& shell = requiredShell(model, view, row);
        // The displacement functions come first among the local unknowns, then the rotations.
        const std::size_t functions = part.referenceElement(part.element(shell.partIndex)).h1Count;
        const Matrix mass = localMassOf(model, shell, row, options);
        const LocalMap map = shellMapOf(view, model, shell);
        block.append(row, map.dofs, congruent(localCentrifugalStiffness(mass, functions, gradient), map));
    }
}

bool MixedHybridShellFamily::computeVolumes(const ElementBatchView& view, ElementRange range,
                                            std::span<double> volumes) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    for (std::int64_t row = range.first; row < range.last; ++row)
        volumes[static_cast<std::size_t>(row - range.first)] =
            shellVolumeOf(*model.shellPart(), requiredShell(model, view, row));
    return true;
}

void MixedHybridShellFamily::checkPressureLoads(const ElementBatchView& view,
                                                std::span<const ElementPressure> pressures,
                                                base::DiagnosticSink& sink) const
{
    checkShellPressures(view, pressures, sink);
}

void MixedHybridShellFamily::computePressureLoads(const ElementBatchView& view,
                                                  std::span<const ElementPressure> pressures,
                                                  ElementVectorBlock& block) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const ShellPart& part = *model.shellPart();
    for (const ElementPressure& pressure : pressures)
    {
        const MixedShell& shell = requiredShell(model, view, pressure.elementRow);
        // The load of a pressure reads the tables of the element, not its matrices (which take most of its build).
        const ShellElementData element = part.element(shell.partIndex);
        Vector load;
        if (!pressure.hasDirection)
            load = part.pressureLoad(element, pressure.cornerPressures);
        else
        {
            // The unit direction in the basic system (the element frame of pressureDirectionOf taken as the basic one).
            const PressureDirection direction = pressureDirectionOf(view, pressure, base::Mat3::identity());
            if (!direction.inElementFrame)
                throw std::invalid_argument(base::concatenate(
                    {"MixedHybridShellFamily: ", direction.problem, " (checkPressureLoads() refuses it)"}));
            const base::Vec3 unit = *direction.inElementFrame;
            const std::size_t count = shell.cornerCount;
            load = part.areaForceLoad(element,
                                      [&](const ShellLoadPoint& point)
                                      {
                                          const double p =
                                              cornerInterpolation(count, pressure.cornerPressures, point.xi, point.eta);
                                          return SpaceVector{p * unit[0], p * unit[1], p * unit[2]};
                                      });
        }
        const LocalMap map = shellMapOf(view, model, shell);
        block.append(pressure.elementRow, map.dofs, onDofs(load, map));
    }
}

void MixedHybridShellFamily::checkThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                                               base::DiagnosticSink& sink) const
{
    // The temperatures are read as the card's other families read them: their checks apply.
    m_classic->checkThermalLoads(view, temperatures, sink);
}

void MixedHybridShellFamily::computeThermalLoads(const ElementBatchView& view, ElementRange range,
                                                 const ElementTemperatures& temperatures,
                                                 ElementVectorBlock& block) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const ShellPart& part = *model.shellPart();
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const MixedShell& shell = requiredShell(model, view, row);
        const ShellElementData element = shellElementOf(model, shell, RECOVERY_OPERATORS);
        const ShellCaseTemperatures caseTemperatures =
            caseTemperaturesOf(view, row, part, shell, element, &temperatures);
        if (!caseTemperatures.load)
            continue;
        const LocalMap map = shellMapOf(view, model, shell);
        block.append(row, map.dofs, onDofs(caseTemperatures.load->forces, map));
    }
}

namespace
{

// Whether the section of a shell couples its membrane and its bending about the middle of its material: the
// coupling B = Σ Q̄_k (z_k² − z_{k−1}²) / 2 of its plies, z from the middle of the stack, above 1e-6 of A t, or the
// coupling material of a ShellProp.
bool couplesMembraneAndBending(const elements::ShellSection& section)
{
    if (!section.isLaminate())
        return section.hasCoupling;
    const Laminate& laminate = *section.laminate;
    if (laminate.option != LaminateOption::Full || laminate.plies.empty())
        return false;
    const double middle = section.middleOffset();
    base::Mat3 coupling{};
    base::Mat3 membrane{};
    for (const LaminatePly& ply : laminate.plies)
    {
        const double z0 = ply.zBottom - middle;
        const double z1 = ply.zTop - middle;
        coupling += 0.5 * (z1 * z1 - z0 * z0) * ply.stiffness;
        membrane += (z1 - z0) * ply.stiffness;
    }
    double largestCoupling = 0.0;
    double largestMembrane = 0.0;
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            largestCoupling = std::max(largestCoupling, std::fabs(coupling(i, j)));
            largestMembrane = std::max(largestMembrane, std::fabs(membrane(i, j)));
        }
    }
    return largestCoupling > COUPLING_RATIO * largestMembrane * laminate.thickness;
}

// The side of a shell: the square root of its area (the corners' polygon, split along its first diagonal).
double sideOf(const std::array<SpaceVector, 4>& corners, std::size_t count)
{
    const auto area = [&](std::size_t a, std::size_t b, std::size_t c)
    { return 0.5 * norm3(cross3(sub3(corners[b], corners[a]), sub3(corners[c], corners[a]))); };
    return std::sqrt(count == 4 ? area(0, 1, 2) + area(0, 2, 3) : area(0, 1, 2));
}

// The distance from the surface of the grid points of a shell to the middle of its material, along the normal: the
// offset of the element (or of its section) plus the middle of a laminate whose bottomOffset puts it off its
// reference surface.
double materialDistanceOf(const MixedShell& shell)
{
    const Section& section = shell.part.section;
    return shell.part.offset.value_or(section.offset) + section.middle;
}

// The second variation of the moments of the preload over the bending measure and the kinks gives a shell whose
// laminate couples membrane and bending, on cells smaller than its thickness, buckling factors that fall as the mesh
// is refined, to negative ones under a pure compression (spec section 9): warned once, with the count of those shells
// and the first of them.
void warnCellsBelowThickness(const ElementBatchView& view, const MixedHybridModel& model, const ShellPart& part,
                             base::DiagnosticSink& sink)
{
    std::int64_t count = 0;
    const MixedShell* first = nullptr;
    double firstSide = 0.0;
    double firstThickness = 0.0;
    for (std::int64_t row = 0; row < view.rowCount(); ++row)
    {
        const MixedShell* shell = model.shellOf(view.card(), row);
        if (shell == nullptr || !couplesMembraneAndBending(shell->classicSection))
            continue;
        const elements::ShellSection& section = shell->classicSection;
        const double thickness = section.isLaminate() ? section.laminate->thickness : section.thickness;
        const double side = sideOf(cornerPositionsOf(part, *shell), shell->cornerCount);
        if (!(side < thickness))
            continue;
        if (count++ == 0)
        {
            first = shell;
            firstSide = side;
            firstThickness = thickness;
        }
    }
    if (count == 0)
        return;
    base::Diagnostic warning;
    warning.severity = base::Severity::Warning;
    warning.code = "buckling-cells-below-thickness";
    warning.card = view.card();
    warning.id = first->elementId;
    warning.message = base::concatenate(
        {"expected the shells of ", MIXED_HYBRID_FORMULATION, " whose section couples membrane and bending to be "
         "larger than their thickness under a differential stiffness, found ", std::to_string(count), " smaller (",
         std::string(view.card()), " ", std::to_string(first->elementId), ": side ", base::formatReal(firstSide),
         " for a thickness ", base::formatReal(firstThickness), "); there the moments of the preload give "
         "spurious buckling factors that fall as the mesh is refined, to negative ones: take cells larger than the "
         "thickness, or ClassicFormulation"});
    sink.report(std::move(warning));
}

// A shell whose material is off the surface of its grid points has its geometric stiffness on the middle surface of
// its material, on the displacement u + z β of that surface read inside the elements, where a bending with kinks
// between the elements tears it: the surface of the grid points can buckle in its plane, from a distance that depends
// on the section (spec section 9). Warned once, with the count of those shells and the first of them.
void warnMaterialOffGridSurface(const ElementBatchView& view, const MixedHybridModel& model,
                                base::DiagnosticSink& sink)
{
    std::int64_t count = 0;
    const MixedShell* first = nullptr;
    double firstDistance = 0.0;
    double firstThickness = 0.0;
    for (std::int64_t row = 0; row < view.rowCount(); ++row)
    {
        const MixedShell* shell = model.shellOf(view.card(), row);
        if (shell == nullptr)
            continue;
        const double distance = materialDistanceOf(*shell);
        const double thickness = shell->part.section.referenceThickness;
        if (!(std::fabs(distance) > OFF_SURFACE_RATIO * thickness))
            continue;
        if (count++ == 0)
        {
            first = shell;
            firstDistance = distance;
            firstThickness = thickness;
        }
    }
    if (count == 0)
        return;
    base::Diagnostic warning;
    warning.severity = base::Severity::Warning;
    warning.code = "buckling-material-off-grid-surface";
    warning.card = view.card();
    warning.id = first->elementId;
    warning.message = base::concatenate(
        {"expected the shells of ", MIXED_HYBRID_FORMULATION, " to have the middle of their material on the surface "
         "of their grid points under a differential stiffness, found ", std::to_string(count), " off it (",
         std::string(view.card()), " ", std::to_string(first->elementId), ": middle ",
         base::formatReal(firstDistance), " from that surface for a thickness ", base::formatReal(firstThickness),
         "); there that surface can buckle in its plane, and the buckling factors are low by an amount that depends "
         "on the section and grows with the distance and the refinement: put the grid points on the middle of the "
         "material, or take ClassicFormulation"});
    sink.report(std::move(warning));
}

} // namespace

void MixedHybridShellFamily::checkDifferentialStiffness(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    if (view.rowCount() == 0 || view.entities() == nullptr)
        return;
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const ShellPart* part = model.shellPart();
    if (part == nullptr || !part->usable())
        return;
    warnCellsBelowThickness(view, model, *part, sink);
    warnMaterialOffGridSurface(view, model, sink);
}

void MixedHybridShellFamily::computeDifferentialStiffness(const ElementBatchView& view, ElementRange range,
                                                          const NodalDisplacements& preload,
                                                          ElementMatrixBlock& block) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const ShellPart& part = *model.shellPart();
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const MixedShell& shell = requiredShell(model, view, row);
        const ShellElementData element = shellElementOf(model, shell, RECOVERY_OPERATORS);
        const LocalMap map = shellMapOf(view, model, shell);
        const Vector x = localUnknowns(map, preload);
        const ShellCaseTemperatures temperatures =
            caseTemperaturesOf(view, row, part, shell, element, preload.temperatures);
        const Vector* momentTerm = temperatures.load ? &temperatures.load->momentTerm : nullptr;
        const Vector* membraneTerm = temperatures.load ? &temperatures.load->membraneTerm : nullptr;
        block.append(row, map.dofs,
                     congruent(part.geometricStiffness(element, x, momentTerm, membraneTerm, temperatures.at), map));
    }
}

void MixedHybridShellFamily::computeFollowerStiffness(const ElementBatchView& view,
                                                      std::span<const ElementPressure> pressures,
                                                      ElementMatrixBlock& block) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const ShellPart& part = *model.shellPart();
    for (const ElementPressure& pressure : pressures)
    {
        if (pressure.hasDirection)
            continue;
        const MixedShell& shell = requiredShell(model, view, pressure.elementRow);
        const LocalMap map = shellMapOf(view, model, shell);
        block.append(pressure.elementRow, map.dofs,
                     congruent(part.followerStiffness(part.element(shell.partIndex), pressure.cornerPressures), map));
    }
}

bool MixedHybridShellFamily::differentialStiffnessPreloadGradient(const ElementBatchView& view, std::int64_t row,
                                                                  const NodalDisplacements& shape,
                                                                  ElementVectorBlock& block) const
{
    // K_e(u) = Tᵀ K(T u) T (computeDifferentialStiffness), so φ_eᵀ K_e(e_k) φ_e = (T e_k) · ∇_x(φᵀ K(x) φ) at
    // φ = T φ_e. A material off the surface of the grid points has its geometric stiffness on its middle surface
    // (elementGeometricStiffness), which that gradient does not follow: no product then.
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const MixedShell& shell = requiredShell(model, view, row);
    const ShellElementData element = shellElementOf(model, shell, RECOVERY_OPERATORS);
    if (element.offset != 0.0 || element.section.section().middle != 0.0)
        return false;
    const LocalMap map = shellMapOf(view, model, shell);
    const Vector phi = localUnknowns(map, shape);
    block.append(row, map.dofs, onDofs(model.shellPart()->geometricStiffnessGradient(element, phi), map));
    return true;
}

void MixedHybridShellFamily::recover(const ElementBatchView& view, ElementRange range, ElementOutput output,
                                     const NodalDisplacements& displacements, ElementResultBlock& block) const
{
    block.reset(outputColumns(output));
    if (block.columns().empty())
        return;
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const CompositeOutput composite = compositeOutputOf(view.snapshot());
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const OutputPlaces places = outputPlacesOf(view, model, requiredShell(model, view, row), displacements);
        for (const ShellPlaceState& state : places.states)
            appendShellRows(block, row, view.elementId(row), state, places.section, output, composite);
    }
}

namespace
{

// The axes of the rows of a shell at one point of its surface: the normal there, and the side G1→G2 of the element
// projected on the tangent plane (the x axis outputPlaceOf turns the rows to).
ElementRowAxes rowAxesAt(std::int64_t row, std::int32_t nodeId, const ShellPointState& point, const SpaceVector& side)
{
    const base::Vec3 normal{point.normal[0], point.normal[1], point.normal[2]};
    const base::Vec3 along{side[0], side[1], side[2]};
    return {row, nodeId, base::normalized(along - base::dot(along, normal) * normal), normal};
}

} // namespace

bool MixedHybridShellFamily::recoverRowAxes(const ElementBatchView& view, ElementRange range,
                                            std::vector<ElementRowAxes>& axes) const
{
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const ShellPart& part = *model.shellPart();
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const MixedShell& shell = requiredShell(model, view, row);
        // The frames of the places are those of the geometry: the results at rest give them.
        const std::shared_ptr<const ShellElementData> kept = part.keptElement(shell.partIndex);
        const std::optional<ShellElementData> built =
            kept ? std::nullopt : std::optional<ShellElementData>(shellElementOf(model, shell, RECOVERY_OPERATORS));
        const ShellElementData& element = kept ? *kept : *built;
        const Vector atRest(shellMapOf(view, model, shell).toLocal.rows());
        const ShellRecovery recovery = part.recover(element, atRest, nullptr, {}, {});
        const SpaceVector& g1 = part.input().grids[shell.part.corners.at(0)].position;
        const SpaceVector& g2 = part.input().grids[shell.part.corners.at(1)].position;
        const SpaceVector side{g2[0] - g1[0], g2[1] - g1[1], g2[2] - g1[2]};
        axes.push_back(rowAxesAt(row, 0, recovery.centre.state, side));
        for (std::size_t c = 0; c < recovery.corners.size(); ++c)
            axes.push_back(rowAxesAt(row, part.input().grids[shell.part.corners.at(c)].id, recovery.corners[c].state,
                                     side));
    }
    return true;
}

void MixedHybridShellFamily::recoverLayers(const ElementBatchView& view, ElementRange range, LayerOutput output,
                                           const NodalDisplacements& displacements, ElementResultBlock& block) const
{
    block.reset(layerOutputColumns(output));
    const MixedHybridModel& model = MixedHybridModel::of(view.index());
    const CompositeOutput composite = compositeOutputOf(view.snapshot());
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const MixedShell& shell = requiredShell(model, view, row);
        if (!shell.classicSection.isLaminate())
            continue;
        const OutputPlaces places = outputPlacesOf(view, model, shell, displacements);
        appendLaminateRows(block, row, view.elementId(row), places.states.front(), places.section, output, composite);
    }
}

} // namespace oos::elements::mixedHybrid
