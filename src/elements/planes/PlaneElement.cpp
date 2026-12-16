#include "oos/elements/planes/PlaneElement.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/planes/PlaneGrids.hpp"
#include "oos/elements/planes/PlaneSides.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

namespace oos::elements
{

namespace
{

// The thickness of a plane strain element whose PlaneProp gives none: the unit depth of the slice.
constexpr double UNIT_DEPTH = 1.0;

std::string text(double value)
{
    return std::to_string(value);
}

} // namespace

PlaneElement::Columns::Columns(const ElementBatchView& view, std::size_t cornerCount)
    : connectivity(view), properties(view, "PlaneProp"), materials(view)
{
    const base::ContractReader& card = view.columns();
    if (card.hasColumn("thicknessFlag"))
    {
        thicknessFlag = card.values<std::int32_t>("thicknessFlag", base::NullPolicy::Allow);
        isThicknessFlagGiven = card.validity("thicknessFlag");
        for (std::size_t i = 0; i < cornerCount; ++i)
        {
            const std::string name = std::string("thickness").append(std::to_string(i + 1));
            if (!card.hasColumn(name))
                break;
            cornerThickness.push_back(card.values<double>(name, base::NullPolicy::Allow));
            isCornerThicknessGiven.push_back(card.validity(name));
        }
    }
    if (card.hasColumn("materialAngle"))
    {
        materialAngle = card.values<double>("materialAngle", base::NullPolicy::Allow);
        isMaterialAngleGiven = card.validity("materialAngle");
    }
    if (properties.table == nullptr)
        return;
    const base::ContractReader& planeProp = properties.table->reader();
    matId = planeProp.values<std::int32_t>("matId");
    thickness = planeProp.values<double>("thickness", base::NullPolicy::Allow);
    nonStructMass = planeProp.values<double>("nonStructMass", base::NullPolicy::Allow);
    isThicknessGiven = planeProp.validity("thickness");
    isNonStructMassGiven = planeProp.validity("nonStructMass");
}

Resolution<PlaneElement::Data> PlaneElement::resolve(const ElementBatchView& view, const Columns& columns,
                                                     std::int64_t row) const
{
    using Result = Resolution<Data>;
    const auto r = static_cast<std::size_t>(row);
    Resolution<PlaneGridPoints> points =
        resolvePlaneGridPoints(view, columns.connectivity, row, planeNodeCount(m_shape));
    if (!points)
        return Result::failure(std::move(points.problem));
    Resolution<PropertyRef> property = resolveProperty(view, columns.properties, row);
    if (!property)
        return Result::failure(std::move(property.problem));
    const auto p = static_cast<std::size_t>(property.value->row);
    const auto pRow = static_cast<std::int64_t>(p);
    Resolution<IsotropicMaterial> material =
        resolveIsotropicMaterial(view, columns.materials, row, columns.matId[p], "PlaneProp.matId");
    if (!material)
        return Result::failure(std::move(material.problem));
    const std::string propId = std::to_string(columns.properties.propIds[r]);

    Data data;
    PlaneElementData& element = data.element;
    element.shape = m_shape;
    element.state = m_state;
    element.youngModulus = material.value->youngModulus;
    element.poissonRatio = material.value->poissonRatio;
    element.density = material.value->density;
    element.expansion = material.value->expansion;
    element.referenceTemperature = material.value->referenceTemperature;
    element.nonStructuralMass = givenRealValue(columns.nonStructMass, columns.isNonStructMassGiven, pRow).value_or(0.0);
    if (!(element.youngModulus > 0.0))
        return Result::failure(elementProblem(
            view, row, problem_code::INVALID_FIELD, "PlaneProp.matId",
            base::concatenate({"expected a IsoMat with a positive IsoMat.youngsModulus for PlaneProp ", propId,
                               ", found ", text(element.youngModulus), "; give E on the IsoMat"})));
    const double nu = element.poissonRatio;
    const double nuLimit = m_state == PlaneState::Strain ? 0.5 : 1.0;
    if (!(nu > -1.0 && nu < nuLimit))
        return Result::failure(elementProblem(
            view, row, problem_code::INVALID_FIELD, "PlaneProp.matId",
            base::concatenate({"expected IsoMat.poissonRatio between -1 and ", text(nuLimit), " (excluded) for ",
                               m_state == PlaneState::Strain ? "a plane strain" : "a plane stress",
                               " element of PlaneProp ", propId, ", found ", text(nu),
                               "; correct the IsoMat (an incompressible material has no plane strain matrix)"})));
    const std::optional<double> angle = givenRealValue(columns.materialAngle, columns.isMaterialAngleGiven, row);
    if (angle && *angle != 0.0)
        return Result::failure(
            elementProblem(view, row, problem_code::UNSUPPORTED_FIELD, "materialAngle",
                           base::concatenate({"expected no material angle, found ", text(*angle),
                                              "; the plane elements take an isotropic material, which no angle turns: "
                                              "remove the angle"})));

    const std::optional<BasicPlane> plane = basicPlaneOf(points.value->positions);
    if (!plane)
        return Result::failure(elementProblem(
            view, row, problem_code::UNSUPPORTED_FIELD, "node1",
            base::concatenate({"expected the grid points of ", view.card(),
                               " in the X-Z or the X-Y plane of the basic system (one Y or one Z for all), found "
                               "them off both; move the grid points to one of these planes"})));
    element.plane = *plane;
    const base::Vec3 firstAxis = element.firstAxis();
    const base::Vec3 secondAxis = element.secondAxis();
    for (const base::Vec3& position : points.value->positions)
    {
        element.a.push_back(base::dot(position, firstAxis));
        element.b.push_back(base::dot(position, secondAxis));
    }

    // The thickness: PlaneProp T, the corner values of the card, the unit depth of a plane strain slice.
    const std::optional<double> givenThickness = givenRealValue(columns.thickness, columns.isThicknessGiven, pRow);
    const bool isThicknessGiven = givenThickness.has_value();
    const double propertyThickness = givenThickness.value_or(m_state == PlaneState::Strain ? UNIT_DEPTH : 0.0);
    const std::size_t cornerCount = planeCornerCount(m_shape);
    element.cornerThickness.assign(cornerCount, propertyThickness);
    const int flag =
        columns.thicknessFlag.empty() || !columns.isThicknessFlagGiven.isValid(row) ? 0 : columns.thicknessFlag[r];
    if (flag != 0 && flag != 1)
        return Result::failure(elementProblem(
            view, row, problem_code::INVALID_FIELD, "thicknessFlag",
            base::concatenate({"expected a thickness flag of 0 (corner values) or 1 (factors of PlaneProp T), "
                               "found ",
                               std::to_string(flag), "; correct the card"})));
    for (std::size_t i = 0; i < columns.cornerThickness.size() && i < cornerCount; ++i)
    {
        const std::optional<double> given =
            givenRealValue(columns.cornerThickness[i], columns.isCornerThicknessGiven[i], row);
        if (!given)
            continue;
        const double value = *given;
        if (flag == 1 && !isThicknessGiven)
            return Result::failure(elementProblem(
                view, row, problem_code::INVALID_FIELD, "thicknessFlag",
                base::concatenate({"expected PlaneProp ", propId,
                                   " to give T, which the corner thicknesses of the card multiply (thicknessFlag 1), "
                                   "found it blank; give T or the thicknesses themselves"})));
        element.cornerThickness[i] = flag == 1 ? value * propertyThickness : value;
    }
    for (std::size_t i = 0; i < cornerCount; ++i)
        if (!(element.cornerThickness[i] > 0.0))
            return Result::failure(
                elementProblem(view, row, problem_code::INVALID_FIELD, "PlaneProp.thickness",
                               base::concatenate({"expected a positive thickness at every corner, found ",
                                                  text(element.cornerThickness[i]), " at grid point ",
                                                  std::to_string(points.value->ids[i]),
                                                  "; give PlaneProp T or the corner thicknesses of the card"})));

    switch (checkPlaneGeometry(element))
    {
    case PlaneGeometryProblem::None:
        break;
    case PlaneGeometryProblem::ZeroArea:
        return Result::failure(elementProblem(
            view, row, problem_code::DEGENERATE_GEOMETRY, "node1",
            "expected an element of positive area, found its grid points on one line or a corner folded on another; "
            "correct the grid point positions or their order"));
    case PlaneGeometryProblem::Distorted:
    case PlaneGeometryProblem::NegativeRadius: // an axisymmetric element only
        return Result::failure(elementProblem(
            view, row, problem_code::DEGENERATE_GEOMETRY, "node1",
            "expected a convex element with its corners ordered around it and its mid-side nodes near the middle of "
            "the sides, found its map from the parent element turning over; correct the grid point positions or "
            "their order"));
    }

    data.gridRows = std::move(points.value->rows);
    data.gridIds = std::move(points.value->ids);
    data.cdFrames = std::move(points.value->cdFrames);
    return Result::success(std::move(data));
}

std::vector<ElementDof> PlaneElement::Data::dofs() const
{
    return planeTranslationDofs(gridRows);
}

std::vector<double> PlaneElement::Data::toDisplacementSystems(const PlaneMatrix& local) const
{
    return planeToDisplacementSystems(local, element.plane, cdFrames);
}

std::vector<double> PlaneElement::Data::inPlaneDisplacements(const NodalDisplacements& displacements) const
{
    return planeDisplacementsOf(displacements, element.plane, gridRows, cdFrames);
}

void PlaneElement::check(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    const Columns columns = columnsOf(view);
    checkEveryRow(view, sink, [&](std::int64_t row) { return resolve(view, columns, row); });
}

void PlaneElement::computeStiffness(const ElementBatchView& view, ElementRange range, ElementMatrixBlock& block) const
{
    const Columns columns = columnsOf(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::vector<ElementDof> dofs = data.dofs();
        const std::vector<double> matrix = data.toDisplacementSystems(planeStiffness(data.element));
        block.append(row, dofs, matrix);
    }
}

void PlaneElement::computeMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                               ElementMatrixBlock& block) const
{
    const Columns columns = columnsOf(view);
    const bool lumped = options.formulation == MassFormulation::Lumped;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const double added = options.addedNonStructuralMass.empty()
                                 ? 0.0
                                 : options.addedNonStructuralMass[static_cast<std::size_t>(row)];
        const std::vector<ElementDof> dofs = data.dofs();
        const std::vector<double> matrix = data.toDisplacementSystems(planeMass(data.element, added, lumped));
        block.append(row, dofs, matrix);
    }
}

void PlaneElement::checkThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                                     base::DiagnosticSink& sink) const
{
    const Columns columns = columnsOf(view);
    for (std::int64_t row = 0; row < view.rowCount(); ++row)
    {
        const Resolution<Data> data = resolve(view, columns, row);
        if (!data)
            continue; // check() reports the element itself
        if (temperatures.load.ofElement(view.elementId(row)) != nullptr)
        {
            sink.report(elementProblem(view, row, problem_code::UNSUPPORTED_FIELD, "TemperatureSelection(LOAD)",
                                       "expected temperatures at the grid points, found an element-wise one "
                                       "(PlateTemperatureLoad), which this element does not take; give the grid points "
                                       "their temperatures"));
            continue;
        }
        Resolution<std::vector<double>> changes =
            resolvePlaneTemperatures(view, row, data.value->gridRows, data.value->gridIds,
                                     data.value->element.referenceTemperature, temperatures);
        if (!changes)
            sink.report(std::move(changes.problem));
    }
}

void PlaneElement::computeThermalLoads(const ElementBatchView& view, ElementRange range,
                                       const ElementTemperatures& temperatures, ElementVectorBlock& block) const
{
    const Columns columns = columnsOf(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::vector<double> changes = resolvePlaneTemperatures(view, row, data.gridRows, data.gridIds,
                                                                     data.element.referenceTemperature, temperatures)
                                                .required();
        const std::vector<ElementDof> dofs = planeTranslationDofs(data.gridRows);
        const std::vector<double> loads = planeForcesToDisplacementSystems(planeThermalLoads(data.element, changes),
                                                                           data.element.plane, data.cdFrames);
        block.append(row, dofs, loads);
    }
}

void PlaneElement::checkPressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                      base::DiagnosticSink& sink) const
{
    const Columns columns = columnsOf(view);
    for (const ElementPressure& pressure : pressures)
    {
        const Resolution<Data> data = resolve(view, columns, pressure.elementRow);
        if (data && !planeSideOf(m_shape, data.value->gridIds, pressure)) // check() reports the element itself
            sink.report(planeSideProblem(view, pressure));
    }
}

void PlaneElement::computePressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                        ElementVectorBlock& block) const
{
    constexpr double RADIANS_PER_DEGREE = std::numbers::pi / 180.0;
    const Columns columns = columnsOf(view);
    for (const ElementPressure& pressure : pressures)
    {
        const Data data = resolve(view, columns, pressure.elementRow).required();
        const std::optional<PlaneSide> side = planeSideOf(m_shape, data.gridIds, pressure);
        if (!side)
            throw std::invalid_argument(
                "PlaneElement: the loads facet was called on a traction checkPressureLoads() refuses");
        // The thickness is linear along the side, as it is over the element.
        const double atFirst = data.element.cornerThickness[side->first];
        const double atSecond = data.element.cornerThickness[side->second];
        const std::vector<double> loads = planeSideTractionLoads(
            m_shape, data.element.a, data.element.b, *side, {pressure.cornerPressures[0], pressure.cornerPressures[1]},
            *pressure.tractionAngle * RADIANS_PER_DEGREE,
            [&](double s, double) { return 0.5 * ((1.0 - s) * atFirst + (1.0 + s) * atSecond); });
        block.append(pressure.elementRow, data.dofs(),
                     planeForcesToDisplacementSystems(loads, data.element.plane, data.cdFrames));
    }
}

std::vector<std::string> PlaneElement::outputColumns(ElementOutput output) const
{
    switch (output)
    {
    case ElementOutput::Stresses:
        return {"oxx", "oyy", "ozz", "shear", "vonMises"};
    case ElementOutput::Strains:
        return {"exx", "eyy", "ezz", "shear", "vonMises"};
    case ElementOutput::Forces:
    case ElementOutput::StrainCurvatures:
        break;
    }
    return {};
}

namespace
{

// The row of a state: the normal components along X, Y, Z of the basic system (one of them the normal to the plane),
// the in-plane shear, the von Mises value.
std::array<double, 5> rowOf(const PlaneElementData& element, const PlaneState3D& state, ElementOutput output)
{
    const bool isStress = output == ElementOutput::Stresses;
    const double a = isStress ? state.stressA : state.strainA;
    const double b = isStress ? state.stressB : state.strainB;
    const double n = isStress ? state.stressN : state.strainN;
    const double shear = isStress ? state.shearStress : state.shearStrain;
    const double vonMises = isStress ? planeVonMisesStress(state) : planeVonMisesStrain(state);
    // X-Z: (a, n, b) along (X, Y, Z); X-Y: (a, b, n).
    if (element.plane == BasicPlane::XZ)
        return {a, n, b, shear, vonMises};
    return {a, b, n, shear, vonMises};
}

} // namespace

void PlaneElement::recover(const ElementBatchView& view, ElementRange range, ElementOutput output,
                           const NodalDisplacements& displacements, ElementResultBlock& block) const
{
    requireOutput(output);
    block.reset(outputColumns(output));
    const Columns columns = columnsOf(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::vector<double> changes =
            displacements.temperatures == nullptr
                ? std::vector<double>{}
                : resolvePlaneTemperatures(view, row, data.gridRows, data.gridIds, data.element.referenceTemperature,
                                           *displacements.temperatures)
                      .required();
        const std::vector<PlaneState3D> states =
            planeStates(data.element, data.inPlaneDisplacements(displacements), changes);
        const std::int32_t elementId = view.elementId(row);
        for (std::size_t k = 0; k < states.size(); ++k)
        {
            ResultPlace place;
            place.nodeId = k == 0 ? 0 : data.gridIds[k - 1];
            const std::array<double, 5> values = rowOf(data.element, states[k], output);
            block.append(row, elementId, place, values);
        }
    }
}

FieldUse PlaneElement::designFieldUse(const DesignedField& field) const
{
    // PlaneProp: T enters every computation, NSM the mass only (the rules every family shares).
    return findFieldUse(field, {{"PlaneProp", "nonStructMass", FieldUse::massOnly()}});
}

} // namespace oos::elements
