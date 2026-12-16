#include "oos/elements/planes/AxisymElement.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/core/ElementReferences.hpp"
#include "oos/elements/planes/PlaneGrids.hpp"

#include <array>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace oos::elements
{

namespace
{

std::string text(double value)
{
    return std::to_string(value);
}

// The grid points of an AxisymTria6, its corners G1, G3, G5 first then G2, G4, G6 (the order of the shape); its three
// corners alone when none of G2, G4, G6 is given (a blank grid point is 0, or the list holds the corners only).
Resolution<PlaneGridPoints> axisymTriangleGridPoints(const ElementBatchView& view,
                                                     const ShellConnectivity& connectivity, std::int64_t row)
{
    using Result = Resolution<PlaneGridPoints>;
    const std::span<const std::int32_t> rows = connectivity.rows[row];
    const std::span<const std::int32_t> ids = connectivity.ids[row];
    std::vector<std::size_t> order;
    if (ids.size() == 6 && ids[1] != 0 && ids[3] != 0 && ids[5] != 0)
        order = {0, 2, 4, 1, 3, 5};
    else if (ids.size() == 6 && ids[1] == 0 && ids[3] == 0 && ids[5] == 0)
        order = {0, 2, 4};
    else if (ids.size() == 3)
        order = {0, 1, 2};
    else
        return Result::failure(elementProblem(
            view, row, problem_code::INVALID_FIELD, "node2",
            "expected the three corners G1, G3, G5 with all the grid points at the middle of the sides G2, G4, G6 or "
            "none of them, found some of them only; give the three or none"));
    const bool hasRows = connectivity.valid.isValid(row) && rows.size() == ids.size();
    PlaneGridPoints points;
    for (const std::size_t index : order)
    {
        const std::int32_t id = ids[index];
        const std::string field = std::string("node").append(std::to_string(index + 1));
        const std::optional<std::int32_t> found = view.index().points().findGrid(id);
        if (id == 0 || !found)
            return Result::failure(elementProblem(
                view, row, problem_code::MISSING_POINT, field,
                base::concatenate({"expected the ID of a grid point, found ", std::to_string(id),
                                   ", which the model does not define; define it or correct the card"})));
        for (const std::int32_t other : points.ids)
            if (other == id)
                return Result::failure(
                    elementProblem(view, row, problem_code::DEGENERATE_GEOMETRY, field,
                                   base::concatenate({"expected distinct grid points, found ", std::to_string(id),
                                                      " twice; correct the card"})));
        const std::int32_t gridRow = checkedGridRow(view, hasRows ? rows[index] : *found, id);
        points.rows.push_back(gridRow);
        points.ids.push_back(id);
        points.positions.push_back(view.positionInBasic(gridRow));
        points.cdFrames.push_back(view.displacementFrame(gridRow));
    }
    return Result::success(std::move(points));
}

// The side of an element between two of its corners: their places in the order of the shape.
struct Side
{
    std::size_t first = 0;
    std::size_t second = 0;
};

// The side a traction names, or nothing when its two grid points are not two neighbouring corners.
std::optional<Side> sideOf(PlaneShape shape, std::span<const std::int32_t> gridIds, const ElementPressure& pressure)
{
    if (!pressure.tractionAngle || pressure.faceNodes.size() != 2)
        return std::nullopt;
    const std::size_t corners = planeCornerCount(shape);
    for (std::size_t c = 0; c < corners; ++c)
    {
        const std::size_t next = (c + 1) % corners;
        if (gridIds[c] == pressure.faceNodes[0] && gridIds[next] == pressure.faceNodes[1])
            return Side{c, next};
        if (gridIds[next] == pressure.faceNodes[0] && gridIds[c] == pressure.faceNodes[1])
            return Side{next, c};
    }
    return std::nullopt;
}

} // namespace

AxisymElement::Columns::Columns(const ElementBatchView& view, bool hasProperty) : connectivity(view), materials(view)
{
    const base::ContractReader& card = view.columns();
    if (card.hasColumn("materialAngle"))
    {
        materialAngle = card.values<double>("materialAngle", base::NullPolicy::Allow);
        isMaterialAngleGiven = card.validity("materialAngle");
    }
    if (!hasProperty)
    {
        matId = card.values<std::int32_t>("matId");
        return;
    }
    properties.emplace(view, "SolidProp");
    if (properties->table != nullptr)
        matId = properties->table->reader().values<std::int32_t>("matId");
}

Resolution<AxisymElement::Data> AxisymElement::resolve(const ElementBatchView& view, const Columns& columns,
                                                       std::int64_t row) const
{
    using Result = Resolution<Data>;
    Resolution<PlaneGridPoints> points =
        m_shape == PlaneShape::Tria6 ? axisymTriangleGridPoints(view, columns.connectivity, row)
                                     : resolvePlaneGridPoints(view, columns.connectivity, row, planeNodeCount(m_shape));
    if (!points)
        return Result::failure(std::move(points.problem));

    // The material: on the card, or on the SolidProp.
    std::int32_t matId = 0;
    const char* matIdField = "matId";
    if (columns.properties)
    {
        Resolution<PropertyRef> property = resolveProperty(view, *columns.properties, row);
        if (!property)
            return Result::failure(std::move(property.problem));
        matId = columns.matId[static_cast<std::size_t>(property.value->row)];
        matIdField = "SolidProp.matId";
    }
    else
    {
        matId = columns.matId[static_cast<std::size_t>(row)];
    }
    Resolution<IsotropicMaterial> material = resolveIsotropicMaterial(view, columns.materials, row, matId, matIdField);
    if (!material)
        return Result::failure(std::move(material.problem));

    Data data;
    AxisymElementData& element = data.element;
    element.shape = points.value->ids.size() == 3 ? PlaneShape::Tria3 : m_shape;
    element.youngModulus = material.value->youngModulus;
    element.poissonRatio = material.value->poissonRatio;
    element.density = material.value->density;
    element.expansion = material.value->expansion;
    element.referenceTemperature = material.value->referenceTemperature;
    if (!(element.youngModulus > 0.0))
        return Result::failure(
            elementProblem(view, row, problem_code::INVALID_FIELD, matIdField,
                           base::concatenate({"expected a IsoMat with a positive IsoMat.youngsModulus, found ",
                                              text(element.youngModulus), "; give E on the IsoMat"})));
    const double nu = element.poissonRatio;
    if (!(nu > -1.0 && nu < 0.5))
        return Result::failure(elementProblem(
            view, row, problem_code::INVALID_FIELD, matIdField,
            base::concatenate({"expected IsoMat.poissonRatio between -1 and 0.5 (excluded), found ", text(nu),
                               "; correct the IsoMat (an incompressible material has no matrix here)"})));
    const std::optional<double> angle = givenRealValue(columns.materialAngle, columns.isMaterialAngleGiven, row);
    if (angle && *angle != 0.0)
        return Result::failure(elementProblem(
            view, row, problem_code::UNSUPPORTED_FIELD, "materialAngle",
            base::concatenate({"expected no material angle, found ", text(*angle),
                               "; the axisymmetric elements take an isotropic material, which no angle turns: "
                               "remove the angle"})));

    const std::optional<BasicPlane> plane = basicPlaneOf(points.value->positions);
    if (!plane)
        return Result::failure(elementProblem(
            view, row, problem_code::UNSUPPORTED_FIELD, "node1",
            base::concatenate({"expected the grid points of ", view.card(),
                               " in the X-Z or the X-Y plane of the basic system (one Y or one Z for all), found "
                               "them off both; move the grid points to one of these planes"})));
    element.plane = *plane;
    for (const base::Vec3& position : points.value->positions)
    {
        element.r.push_back(base::dot(position, firstPlaneAxis()));
        element.z.push_back(base::dot(position, secondPlaneAxis(element.plane)));
    }
    switch (checkAxisymGeometry(element))
    {
    case PlaneGeometryProblem::None:
        break;
    case PlaneGeometryProblem::NegativeRadius:
        return Result::failure(elementProblem(
            view, row, problem_code::INVALID_FIELD, "node1",
            "expected every grid point at a radius X of 0 or more, found one at a negative X; the axis of revolution "
            "is the Z axis (X-Z plane) or the Y axis (X-Y plane) of the basic system: move the grid points"));
    case PlaneGeometryProblem::ZeroArea:
        return Result::failure(elementProblem(
            view, row, problem_code::DEGENERATE_GEOMETRY, "node1",
            "expected an element of positive area, found its grid points on one line or a corner folded on another; "
            "correct the grid point positions or their order"));
    case PlaneGeometryProblem::Distorted:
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

void AxisymElement::check(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    const Columns columns(view, m_hasProperty);
    checkEveryRow(view, sink, [&](std::int64_t row) { return resolve(view, columns, row); });
}

void AxisymElement::computeStiffness(const ElementBatchView& view, ElementRange range, ElementMatrixBlock& block) const
{
    const Columns columns(view, m_hasProperty);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::vector<ElementDof> dofs = planeTranslationDofs(data.gridRows);
        const std::vector<double> matrix =
            planeToDisplacementSystems(axisymStiffness(data.element), data.element.plane, data.cdFrames);
        block.append(row, dofs, matrix);
    }
}

void AxisymElement::computeMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                                ElementMatrixBlock& block) const
{
    const Columns columns(view, m_hasProperty);
    const bool lumped = options.formulation == MassFormulation::Lumped;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::vector<ElementDof> dofs = planeTranslationDofs(data.gridRows);
        const std::vector<double> matrix =
            planeToDisplacementSystems(axisymMass(data.element, lumped), data.element.plane, data.cdFrames);
        block.append(row, dofs, matrix);
    }
}

void AxisymElement::checkThermalLoads(const ElementBatchView& view, const ElementTemperatures& temperatures,
                                      base::DiagnosticSink& sink) const
{
    const Columns columns = Columns(view, m_hasProperty);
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

void AxisymElement::computeThermalLoads(const ElementBatchView& view, ElementRange range,
                                        const ElementTemperatures& temperatures, ElementVectorBlock& block) const
{
    const Columns columns = Columns(view, m_hasProperty);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::vector<double> changes = resolvePlaneTemperatures(view, row, data.gridRows, data.gridIds,
                                                                     data.element.referenceTemperature, temperatures)
                                                .required();
        const std::vector<ElementDof> dofs = planeTranslationDofs(data.gridRows);
        const std::vector<double> loads = planeForcesToDisplacementSystems(axisymThermalLoads(data.element, changes),
                                                                           data.element.plane, data.cdFrames);
        block.append(row, dofs, loads);
    }
}

void AxisymElement::checkPressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                       base::DiagnosticSink& sink) const
{
    const Columns columns(view, m_hasProperty);
    for (const ElementPressure& pressure : pressures)
    {
        const Resolution<Data> data = resolve(view, columns, pressure.elementRow);
        if (!data || sideOf(data.value->element.shape, data.value->gridIds, pressure))
            continue; // check() reports the element itself
        base::Diagnostic diagnostic;
        diagnostic.code = "unsupported-load";
        diagnostic.card = std::string(pressure.card);
        diagnostic.id = pressure.setId;
        diagnostic.field = "elemId";
        diagnostic.message = base::concatenate(
            {"expected an AxisymTractionLoad between two neighbouring corners of ", view.card(), " ",
             std::to_string(view.elementId(pressure.elementRow)),
             ", found another card or another pair of grid points; give the traction on a side of the element"});
        sink.report(std::move(diagnostic));
    }
}

void AxisymElement::computePressureLoads(const ElementBatchView& view, std::span<const ElementPressure> pressures,
                                         ElementVectorBlock& block) const
{
    constexpr double RADIANS_PER_DEGREE = std::numbers::pi / 180.0;
    const Columns columns(view, m_hasProperty);
    for (const ElementPressure& pressure : pressures)
    {
        const Data data = resolve(view, columns, pressure.elementRow).required();
        const std::optional<Side> side = sideOf(data.element.shape, data.gridIds, pressure);
        if (!side)
            throw std::invalid_argument(
                "AxisymElement: the loads facet was called on a traction checkPressureLoads() refuses");
        const std::vector<double> loads =
            axisymTractionLoads(data.element, side->first, side->second, pressure.cornerPressures[0],
                                pressure.cornerPressures[1], *pressure.tractionAngle * RADIANS_PER_DEGREE);
        const std::vector<ElementDof> dofs = planeTranslationDofs(data.gridRows);
        block.append(pressure.elementRow, dofs,
                     planeForcesToDisplacementSystems(loads, data.element.plane, data.cdFrames));
    }
}

std::vector<std::string> AxisymElement::outputColumns(ElementOutput output) const
{
    switch (output)
    {
    case ElementOutput::Stresses:
        return {"radial", "azimuthal", "axial", "shear", "omax", "oms", "ovm"};
    case ElementOutput::Strains:
        return {"radial", "azimuthal", "axial", "shear", "emax", "ems", "evm"};
    case ElementOutput::Forces:
    case ElementOutput::StrainCurvatures:
        break;
    }
    return {};
}

void AxisymElement::recover(const ElementBatchView& view, ElementRange range, ElementOutput output,
                            const NodalDisplacements& displacements, ElementResultBlock& block) const
{
    requireOutput(output);
    block.reset(outputColumns(output));
    const Columns columns(view, m_hasProperty);
    const bool isStress = output == ElementOutput::Stresses;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::vector<double> changes =
            displacements.temperatures == nullptr
                ? std::vector<double>{}
                : resolvePlaneTemperatures(view, row, data.gridRows, data.gridIds, data.element.referenceTemperature,
                                           *displacements.temperatures)
                      .required();
        const std::vector<AxisymState> states = axisymStates(
            data.element, planeDisplacementsOf(displacements, data.element.plane, data.gridRows, data.cdFrames),
            changes);
        const std::int32_t elementId = view.elementId(row);
        for (std::size_t k = 0; k < states.size(); ++k)
        {
            const AxisymState& s = states[k];
            const AxisymDerived derived = isStress ? axisymStressValues(s) : axisymStrainValues(s);
            const std::array<double, 7> values = isStress ? std::array<double, 7>{s.stressR,
                                                                                  s.stressTheta,
                                                                                  s.stressZ,
                                                                                  s.shearStress,
                                                                                  derived.largestPrincipal,
                                                                                  derived.largestShear,
                                                                                  derived.vonMises}
                                                          : std::array<double, 7>{s.strainR,
                                                                                  s.strainTheta,
                                                                                  s.strainZ,
                                                                                  s.shearStrain,
                                                                                  derived.largestPrincipal,
                                                                                  derived.largestShear,
                                                                                  derived.vonMises};
            ResultPlace place;
            place.nodeId = k == 0 ? 0 : data.gridIds[k - 1];
            block.append(row, elementId, place, values);
        }
    }
}

} // namespace oos::elements
