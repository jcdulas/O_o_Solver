#include "oos/elements/bars_beams/curvedBeam2/CurvedBeam2Element.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/core/ElementReferences.hpp"
#include "oos/elements/core/MarginOfSafety.hpp"
#include "oos/elements/core/MatrixKernels.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <string>
#include <utility>

namespace oos::elements
{

namespace
{

// The pipe form of the property (CurvedBeamProp form 1 in O_o_Model's table: FSI, the mean radius and the wall).
constexpr std::uint8_t PIPE_FORM = 1;

std::string text(double value)
{
    return std::to_string(value);
}

std::optional<double> given(std::span<const double> values, const base::ValidityView& valid, std::int64_t row)
{
    if (values.empty() || !valid.isValid(row))
        return std::nullopt;
    const double value = values[static_cast<std::size_t>(row)];
    return std::isnan(value) ? std::nullopt : std::optional<double>(value);
}

std::string arcProblemText(ArcProblem problem)
{
    switch (problem)
    {
    case ArcProblem::UnknownOption:
        return "expected CurvedBeam2.geometryOption 1 to 4, found another value; correct the card";
    case ArcProblem::NoPlane:
        return "expected an orientation vector out of the line from CurvedBeam2.nodeA to CurvedBeam2.nodeB, found "
               "one along it (or zero, or the two grid points at one place): it gives no plane to the arc; correct the "
               "orientation";
    case ArcProblem::NoCentre:
        return "expected an orientation vector that places the centre of curvature as far from CurvedBeam2.nodeA as "
               "from CurvedBeam2.nodeB, found one normal to the chord (geometryOption 1) or along it "
               "(geometryOption 2); correct the orientation";
    case ArcProblem::MissingRadius:
        return "expected CurvedBeamProp.bendRadius for geometryOption 3, found it blank or not positive; give the "
               "radius";
    case ArcProblem::RadiusTooSmall:
        return "expected CurvedBeamProp.bendRadius of at least half the distance between the two grid points, found "
               "a smaller one; correct the radius or the grid points";
    case ArcProblem::MissingAngle:
        return "expected CurvedBeamProp.arcAngle for geometryOption 4, found it blank; give the angle";
    case ArcProblem::InvalidAngle:
        return "expected CurvedBeamProp.arcAngle between 0 and 360 degrees (excluded); correct the angle";
    case ArcProblem::None:
        break;
    }
    return {};
}

} // namespace

CurvedBeam2Element::Columns::Columns(const ElementBatchView& view)
    : nodeA(view.columns().values<std::int32_t>("nodeA")),
      nodeB(view.columns().values<std::int32_t>("nodeB")),
      orientationNode(view.columns().values<std::int32_t>("orientationNode", base::NullPolicy::Allow)),
      geometryOption(view.columns().values<std::int32_t>("geometryOption", base::NullPolicy::Allow)),
      orientation(view.columns().fixedLists<double>("orientation", base::NullPolicy::Allow)),
      isOrientationNodeGiven(view.columns().validity("orientationNode")),
      isGeometryOptionGiven(view.columns().validity("geometryOption")),
      properties(view, "CurvedBeamProp"),
      materials(view)
{
    if (properties.table == nullptr)
        return;
    const base::ContractReader& prop = properties.table->reader();
    const auto real = [&](const char* name, std::span<const double>& values, base::ValidityView& valid)
    {
        if (!prop.hasColumn(name))
            return;
        values = prop.values<double>(name, base::NullPolicy::Allow);
        valid = prop.validity(name);
    };
    matId = prop.values<std::int32_t>("matId");
    form = prop.values<std::uint8_t>("form");
    sectionValues = prop.fixedLists<double>("section", base::NullPolicy::Allow);
    stressPoints = prop.fixedLists<double>("stressPoints", base::NullPolicy::Allow);
    shearFactor = prop.fixedLists<double>("shearFactor", base::NullPolicy::Allow);
    real("neutralAxisOffset", neutralAxisOffset, isNeutralAxisOffsetGiven);
    real("bendRadius", bendRadius, isBendRadiusGiven);
    real("arcAngle", arcAngle, isArcAngleGiven);
    real("nonStructMass", nonStructMass, isNonStructMassGiven);
    real("centroidRadialOffset", centroidRadialOffset, isCentroidRadialOffsetGiven);
    real("centerZ", centerZ, isCenterZGiven);
}

Resolution<CurvedBeam2Element::Data> CurvedBeam2Element::resolve(const ElementBatchView& view, const Columns& columns,
                                                                 std::int64_t row)
{
    using Result = Resolution<Data>;
    const auto r = static_cast<std::size_t>(row);
    Resolution<std::int32_t> rowA = resolveGridRow(view, row, columns.nodeA[r], "nodeA");
    if (!rowA)
        return Result::failure(std::move(rowA.problem));
    Resolution<std::int32_t> rowB = resolveGridRow(view, row, columns.nodeB[r], "nodeB");
    if (!rowB)
        return Result::failure(std::move(rowB.problem));
    Data data;
    data.gridRows = {*rowA.value, *rowB.value};
    data.gridIds = {columns.nodeA[r], columns.nodeB[r]};
    data.cdFrames = {view.displacementFrame(data.gridRows[0]), view.displacementFrame(data.gridRows[1])};
    const base::Vec3 positionA = view.positionInBasic(data.gridRows[0]);
    const base::Vec3 positionB = view.positionInBasic(data.gridRows[1]);

    // The orientation vector in basic: from GA to G0, or X1-X3 in the displacement system of GA.
    base::Vec3 orientation;
    if (columns.isOrientationNodeGiven.isValid(row) && columns.orientationNode[r] > 0)
    {
        Resolution<std::int32_t> rowO = resolveGridRow(view, row, columns.orientationNode[r], "orientationNode");
        if (!rowO)
            return Result::failure(std::move(rowO.problem));
        orientation = view.positionInBasic(*rowO.value) - positionA;
    }
    else
    {
        const std::span<const double> x = columns.orientation[row];
        orientation = data.cdFrames[0] * base::Vec3{x[0], x[1], x[2]};
    }

    Resolution<PropertyRef> property = resolveProperty(view, columns.properties, row);
    if (!property)
        return Result::failure(std::move(property.problem));
    const auto p = static_cast<std::size_t>(property.value->row);
    const auto pRow = static_cast<std::int64_t>(p);
    const std::string propId = std::to_string(columns.properties.propIds[r]);
    if (columns.form[p] == PIPE_FORM)
        return Result::failure(elementProblem(
            view, row, problem_code::UNSUPPORTED_FIELD, "CurvedBeamProp.flexibilityOption",
            base::concatenate({"expected the section form of CurvedBeamProp ", propId,
                               " (its area and moments of inertia), found the form of a pipe; the flexibility of "
                               "elbows is not supported: give the section of the pipe"})));
    Resolution<IsotropicMaterial> material =
        resolveIsotropicMaterial(view, columns.materials, row, columns.matId[p], "CurvedBeamProp.matId");
    if (!material)
        return Result::failure(std::move(material.problem));

    CurvedBeamSection& section = data.section;
    const std::span<const double> values = columns.sectionValues[pRow];
    section.area = values[0];
    section.inertia1 = values[1];
    section.inertia2 = values[2];
    section.torsion = values[3];
    const std::span<const double> points = columns.stressPoints[pRow];
    for (std::size_t k = 0; k < 8; ++k)
        section.stressPoints[k] = std::isnan(points[k]) ? 0.0 : points[k];
    const std::span<const double> factors = columns.shearFactor[pRow];
    section.shearFactor1 = std::isnan(factors[0]) ? 0.0 : factors[0];
    section.shearFactor2 = std::isnan(factors[1]) ? 0.0 : factors[1];
    section.youngModulus = material.value->youngModulus;
    section.shearModulus = material.value->shearModulus;
    section.density = material.value->density;
    section.tensionLimit = material.value->tensionLimit;
    section.compressionLimit = material.value->compressionLimit;
    section.nonStructuralMass = given(columns.nonStructMass, columns.isNonStructMassGiven, pRow).value_or(0.0);
    for (const auto& [value, name] :
         {std::pair{section.area, "area"}, std::pair{section.inertia1, "bendingInertia1"},
          std::pair{section.inertia2, "bendingInertia2"}, std::pair{section.torsion, "torsionConstant"},
          std::pair{section.youngModulus, "IsoMat.youngsModulus"},
          std::pair{section.shearModulus, "IsoMat.shearModulus"}})
        if (!(value > 0.0))
            return Result::failure(
                elementProblem(view, row, problem_code::INVALID_FIELD, "CurvedBeamProp.section",
                               base::concatenate({"expected a positive ", name, " for CurvedBeamProp ", propId,
                                                  ", found ", text(value), "; correct the property or its IsoMat"})));
    for (const auto& [value, name] :
         {std::pair{given(columns.centroidRadialOffset, columns.isCentroidRadialOffsetGiven, pRow), "RC"},
          std::pair{given(columns.centerZ, columns.isCenterZGiven, pRow), "ZC"}})
        if (value && *value != 0.0)
            return Result::failure(elementProblem(
                view, row, problem_code::UNSUPPORTED_FIELD, "CurvedBeamProp.centroidRadialOffset",
                base::concatenate({"expected no offset of the centroid (", name, ") on CurvedBeamProp ", propId,
                                   ", found ", text(*value), "; an offset centroid is not supported: remove it"})));

    const int option = columns.isGeometryOptionGiven.isValid(row) ? columns.geometryOption[r] : 0;
    const ArcResolution arc = curvedBeamArc(positionA, positionB, orientation, option,
                                            given(columns.bendRadius, columns.isBendRadiusGiven, pRow),
                                            given(columns.arcAngle, columns.isArcAngleGiven, pRow));
    if (!arc.arc)
        return Result::failure(elementProblem(view, row, problem_code::DEGENERATE_GEOMETRY, "geometryOption",
                                              arcProblemText(arc.problem)));
    data.arc = *arc.arc;
    // The offset of the neutral axis: DELTAN, or I1 / (A R) (the factor of Winkler and Bach of two areas at
    // ±√(I1/A)).
    const std::optional<double> offset = given(columns.neutralAxisOffset, columns.isNeutralAxisOffsetGiven, pRow);
    section.neutralAxisOffset = offset ? *offset : section.inertia1 / (section.area * data.arc.radius);
    if (!(section.neutralAxisOffset > 0.0 && section.neutralAxisOffset < data.arc.radius))
        return Result::failure(
            elementProblem(view, row, problem_code::INVALID_FIELD, "CurvedBeamProp.neutralAxisOffset",
                           base::concatenate({"expected an offset of the neutral axis between 0 and the radius ",
                                              text(data.arc.radius), ", found ", text(section.neutralAxisOffset),
                                              "; correct DELTAN on CurvedBeamProp ", propId})));
    return Result::success(std::move(data));
}

std::array<ElementDof, 12> CurvedBeam2Element::Data::dofs() const
{
    std::array<ElementDof, 12> result;
    for (std::size_t end = 0; end < 2; ++end)
        for (std::size_t k = 0; k < 6; ++k)
            result[6 * end + k] = ElementDof::grid(gridRows[end], static_cast<int>(k + 1));
    return result;
}

base::MatN<12> CurvedBeam2Element::Data::toDisplacementSystems(const base::MatN<12>& basic) const
{
    // T = diag(R_A, R_A, R_B, R_B): u_basic = R u_CD.
    base::MatN<12> t;
    for (std::size_t block = 0; block < 4; ++block)
    {
        const base::Mat3& frame = cdFrames[block / 2];
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j)
                t(3 * block + i, 3 * block + j) = frame(i, j);
    }
    return t.transposed() * basic * t;
}

std::array<double, 12> CurvedBeam2Element::Data::basicDisplacements(const NodalDisplacements& displacements) const
{
    std::array<double, 12> result{};
    for (std::size_t block = 0; block < 4; ++block)
    {
        const std::size_t end = block / 2;
        std::array<double, 3> local{};
        for (std::size_t k = 0; k < 3; ++k)
            local[k] =
                displacements.valueAt(ElementDof::grid(gridRows[end], static_cast<int>(3 * (block % 2) + k + 1)));
        const base::Vec3 inBasic = cdFrames[end] * base::Vec3{local[0], local[1], local[2]};
        for (std::size_t k = 0; k < 3; ++k)
            result[3 * block + k] = inBasic[k];
    }
    return result;
}

void CurvedBeam2Element::check(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    const Columns columns(view);
    checkEveryRow(view, sink, [&](std::int64_t row) { return resolve(view, columns, row); });
}

void CurvedBeam2Element::computeStiffness(const ElementBatchView& view, ElementRange range,
                                          ElementMatrixBlock& block) const
{
    const Columns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        appendMatrix(block, row, data.dofs(), data.toDisplacementSystems(arcStiffness(data.arc, data.section)));
    }
}

// Half the mass of the arc, (ρ A + NSM) R θ, at the translations of each end, lumped and coupled alike.
void CurvedBeam2Element::computeMass(const ElementBatchView& view, ElementRange range, const MassOptions& options,
                                     ElementMatrixBlock& block) const
{
    const Columns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const double added = options.addedNonStructuralMass.empty()
                                 ? 0.0
                                 : options.addedNonStructuralMass[static_cast<std::size_t>(row)];
        const double half = 0.5 * (data.section.density * data.section.area + data.section.nonStructuralMass + added) *
                            data.arc.length();
        base::MatN<12> mass;
        for (std::size_t end = 0; end < 2; ++end)
            for (std::size_t k = 0; k < 3; ++k)
                mass(6 * end + k, 6 * end + k) = half;
        appendMatrix(block, row, data.dofs(), data.toDisplacementSystems(mass));
    }
}

std::vector<std::string> CurvedBeam2Element::outputColumns(ElementOutput output) const
{
    switch (output)
    {
    case ElementOutput::Forces:
        return {"bendingMoment1", "bendingMoment2", "shear1", "shear2", "axial", "torque"};
    case ElementOutput::Stresses:
        return {"angle", "sc", "sd", "se", "sf", "omax", "omin", "msTension", "msCompression"};
    case ElementOutput::Strains:
        return {"angle", "sc", "sd", "se", "sf", "emax", "emin", "msTension", "msCompression"};
    case ElementOutput::StrainCurvatures:
        break;
    }
    return {};
}

void CurvedBeam2Element::recover(const ElementBatchView& view, ElementRange range, ElementOutput output,
                                 const NodalDisplacements& displacements, ElementResultBlock& block) const
{
    requireOutput(output);
    block.reset(outputColumns(output));
    const Columns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::array<double, 6> load = arcLoadAtB(data.arc, data.section, data.basicDisplacements(displacements));
        const std::int32_t elementId = view.elementId(row);
        std::array<ArcSectionForces, 2> forces{};
        for (std::size_t end = 0; end < 2; ++end)
            forces[end] = arcSectionForces(data.arc, load, end == 0 ? 0.0 : data.arc.angle);
        if (output == ElementOutput::Forces)
        {
            for (std::size_t end = 0; end < 2; ++end)
            {
                const ArcSectionForces& f = forces[end];
                const std::array<double, 6> values{f.moment1, f.moment2, f.shear1, f.shear2, f.axial, f.torque};
                ResultPlace place;
                place.nodeId = data.gridIds[end];
                block.append(row, elementId, place, values);
            }
            continue;
        }
        // The stresses of the four points at each end and their extremes. The margins of safety are those of the
        // element: in tension of its largest stress, in compression of its smallest, each on the row of the end that
        // has it, undefined on the other (as the files of the format give them). The strains are the stresses over E,
        // with the same margins.
        const std::array<std::array<double, 4>, 2> stresses{arcPointStresses(data.arc, data.section, forces[0]),
                                                            arcPointStresses(data.arc, data.section, forces[1])};
        std::array<double, 2> largest{};
        std::array<double, 2> smallest{};
        for (std::size_t end = 0; end < 2; ++end)
        {
            largest[end] = *std::max_element(stresses[end].begin(), stresses[end].end());
            smallest[end] = *std::min_element(stresses[end].begin(), stresses[end].end());
        }
        const std::size_t tensionEnd = largest[1] > largest[0] ? 1 : 0;
        const std::size_t compressionEnd = smallest[1] < smallest[0] ? 1 : 0;
        const double tensionMargin = largest[tensionEnd] > 0.0 && data.section.tensionLimit > 0.0
                                         ? data.section.tensionLimit / largest[tensionEnd] - 1.0
                                         : UNDEFINED_MARGIN;
        const double compressionMargin =
            smallest[compressionEnd] < 0.0 && data.section.compressionLimit != 0.0
                ? std::abs(data.section.compressionLimit) / std::abs(smallest[compressionEnd]) - 1.0
                : UNDEFINED_MARGIN;
        const double scale = output == ElementOutput::Strains ? 1.0 / data.section.youngModulus : 1.0;
        for (std::size_t end = 0; end < 2; ++end)
        {
            const std::array<double, 4>& s = stresses[end];
            const std::array<double, 9> values{0.0,
                                               scale * s[0],
                                               scale * s[1],
                                               scale * s[2],
                                               scale * s[3],
                                               scale * largest[end],
                                               scale * smallest[end],
                                               end == tensionEnd ? tensionMargin : UNDEFINED_MARGIN,
                                               end == compressionEnd ? compressionMargin : UNDEFINED_MARGIN};
            ResultPlace place;
            place.nodeId = data.gridIds[end];
            block.append(row, elementId, place, values);
        }
    }
}

} // namespace oos::elements
