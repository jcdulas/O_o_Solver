// The facets of EdgeShearShellFamily (EdgeShearShellFamily.hpp): the resolution of an element, its check, stiffness,
// mass, loads and differential stiffness. Included by the translation unit of each element
// (shellQuad4/ShellQuad4Element.cpp, shellTria3/ShellTria3Element.cpp), which instantiates the family once.

#pragma once

#include "oos/elements/shells/EdgeShearShellFamily.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/core/ElementReferences.hpp"
#include "oos/elements/core/MatrixKernels.hpp"
#include "oos/elements/shells/ShellDirectors.hpp"
#include "oos/elements/shells/ShellPressure.hpp"
#include "oos/elements/shells/ShellTemperature.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

namespace oos::elements
{

namespace edge_shear_detail
{

// O_o_Model gives MCID −1 when the field holds THETA.
inline constexpr std::int32_t NO_MAT_FRAME_ID = -1;
// An MCID whose x axis projects on the element plane to less than this (for a unit axis) has no direction there.
inline constexpr double MATERIAL_FRAME_MIN_PROJECTION = 1.0e-8;

template <std::size_t N>
[[nodiscard]] base::MatN<N> matrixOf(const ScalarMatrix<double, N, N>& k)
{
    base::MatN<N> m;
    m.values = k.values;
    return m;
}

template <typename T, std::size_t N>
[[nodiscard]] T meanOf(const std::array<T, N>& values)
{
    T sum{};
    for (const T& value : values)
        sum += value;
    return sum / static_cast<double>(N);
}

// The fibre distances Z1, Z2 at the centre: as given on the ShellProp, or ∓t̄/2 of the mean thickness when blank.
template <typename T, std::size_t N>
[[nodiscard]] std::array<T, 2> fibresOf(const ShellSection& section, const std::array<T, N>& thickness)
{
    const T half = 0.5 * meanOf(thickness);
    return {section.hasFiberDistance1 ? T(section.fiberDistance1) : -half,
            section.hasFiberDistance2 ? T(section.fiberDistance2) : half};
}

// The free thermal strain of an element (PlateConstitutive.hpp) at its mean thickness.
template <typename Data>
[[nodiscard]] PlateThermalStrain thermalStrainOf(const Data& data, const ShellTemperatureChange& temperature)
{
    return plateThermalStrainOf(data.section, data.materialAngle, data.constitutive, temperature,
                                meanOf(data.thickness));
}

// The free thermal strain of an element for its thermal loads: that of its mean temperature change and, when the
// model takes the change of each grid point (TemperatureField::GridPoints) and the changes are given at the grid
// points, the strain per unit of change with the departure of each grid point from the mean.
template <typename Data>
[[nodiscard]] PlateThermalStrain loadedThermalStrainOf(const Data& data, const ShellTemperatureChange& temperature)
{
    PlateThermalStrain thermal = thermalStrainOf(data, temperature);
    if (data.temperatureField != TemperatureField::GridPoints || !temperature.hasCornerValues)
        return thermal;
    ShellTemperatureChange unit;
    unit.deltaT = 1.0;
    const PlateThermalStrain perDegree = thermalStrainOf(data, unit);
    thermal.membranePerDegree = perDegree.membrane;
    thermal.gradientPerDegree = perDegree.gradient;
    for (std::size_t k = 0; k < data.thickness.size(); ++k)
    {
        thermal.departure[k] = temperature.atCorners[k] - temperature.deltaT;
        thermal.hasDeparture = thermal.hasDeparture || thermal.departure[k] != 0.0;
    }
    thermal.isZero = thermal.isZero && !thermal.hasDeparture;
    return thermal;
}

// The centre recovery operator of the kernel turned from the element frame to the frame at `angle` from it (the
// output frame): the forces, moments and stresses as stresses, the strains and curvatures as engineering strains,
// the transverse shear forces as a vector.
template <typename T, std::size_t COLUMNS>
[[nodiscard]] ScalarMatrix<T, CENTRE_RECOVERY_ROWS, COLUMNS> inOutputFrame(
    const ScalarMatrix<T, CENTRE_RECOVERY_ROWS, COLUMNS>& element, double angle)
{
    constexpr std::size_t DOFS = COLUMNS - 1;
    const Matrix3<double> stress = stressRotation(angle);
    const Matrix3<double> strain = engineeringStrainRotation(angle);
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    ScalarMatrix<T, CENTRE_RECOVERY_ROWS, COLUMNS> output;
    const auto rotate = [&](std::size_t first, const Matrix3<double>& rotation)
    {
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j)
                for (std::size_t k = 0; k <= DOFS; ++k)
                    output(first + i, k) += rotation(i, j) * element(first + j, k);
    };
    rotate(centre_row::MEMBRANE_FORCE, stress);
    rotate(centre_row::MOMENT, stress);
    rotate(centre_row::STRESS_FIBER1, stress);
    rotate(centre_row::STRESS_FIBER2, stress);
    rotate(centre_row::MEMBRANE_STRAIN, strain);
    rotate(centre_row::CURVATURE, strain);
    for (std::size_t k = 0; k <= DOFS; ++k)
    {
        const T qx = element(centre_row::SHEAR_FORCE, k);
        const T qy = element(centre_row::SHEAR_FORCE + 1, k);
        output(centre_row::SHEAR_FORCE, k) = c * qx + s * qy;
        output(centre_row::SHEAR_FORCE + 1, k) = -s * qx + c * qy;
    }
    return output;
}

// The centre values R·[q; 1] of a recovery operator at the local displacements q.
template <typename T, std::size_t COLUMNS>
[[nodiscard]] std::array<T, CENTRE_RECOVERY_ROWS> centreValuesOf(
    const ScalarMatrix<T, CENTRE_RECOVERY_ROWS, COLUMNS>& recovery, const std::array<double, COLUMNS - 1>& q)
{
    constexpr std::size_t DOFS = COLUMNS - 1;
    std::array<T, CENTRE_RECOVERY_ROWS> values{};
    for (std::size_t i = 0; i < CENTRE_RECOVERY_ROWS; ++i)
    {
        T sum = recovery(i, DOFS);
        for (std::size_t k = 0; k < DOFS; ++k)
            sum += recovery(i, k) * q[k];
        values[i] = sum;
    }
    return values;
}

} // namespace edge_shear_detail

template <typename Shell>
EdgeShearShellFamily<Shell>::Columns::Columns(const ElementBatchView& view)
    : connectivity(view),
      sections(view),
      theta(view.columns().values<double>("materialAngle")),
      matFrameId(view.columns().values<std::int32_t>("matFrameId")),
      offset(view.columns().values<double>("offset")),
      thicknessFlag(view.columns().values<std::int32_t>("thicknessFlag")),
      cornerThickness(view.columns().fixedLists<double>("cornerThickness"))
{
}

// Document section 11: the nodes of the reference surface are X_i + d n_i, and u_reference = u_i + θ_i × d n_i. The
// element is built again on them, so that its axes, its widths and its area are those of that surface; the directors,
// the same vectors, and the reference direction are written in its axes. An element whose directors are all its normal
// only moves along it: its geometry is the same and the offset is d e_z at every grid point.
template <typename Shell>
std::string EdgeShearShellFamily<Shell>::moveToOffset(Data& data, const ShellCorners<NODES>& corners, double offset)
{
    const typename Shell::Geometry onGrids = data.geometry;
    const bool isFlat = std::all_of(onGrids.normal.begin(), onGrids.normal.end(), [](const Vector3<double>& n)
                                    { return std::hypot(n[0], n[1]) <= SAME_SHELL_NORMAL_SINE; });
    if (offset == 0.0 || isFlat)
    {
        data.frames = ShellNodeFrames<NODES>::build(corners.rows, corners.cdFrames, onGrids.axes, offset);
        return {};
    }

    std::array<base::Vec3, NODES> director{}; // in basic
    std::array<base::Vec3, NODES> position{};
    for (std::size_t i = 0; i < NODES; ++i)
    {
        const Vector3<double>& n = onGrids.normal[i];
        director[i] = onGrids.axes * base::Vec3{n[0], n[1], n[2]};
        position[i] = corners.positions[i] + offset * director[i];
    }
    auto built = Shell::buildGeometry(position);
    const auto normalOf = [](const base::Mat3& axes) { return base::Vec3{axes(0, 2), axes(1, 2), axes(2, 2)}; };
    if (!built.problem.empty() || base::dot(normalOf(built.geometry.axes), normalOf(onGrids.axes)) <= 0.0)
        return base::concatenate(
            {"expected an offset smaller than the radius of curvature of the surface, found an offset = ",
             std::to_string(offset),
             ", at which the normals of the grid points cross and the element folds over; correct "
             "the offset, or the normals of the surface there"});

    const base::Mat3 toElement = built.geometry.axes.transposed();
    const auto inElement = [&](const base::Vec3& v)
    {
        const base::Vec3 local = toElement * v;
        return Vector3<double>{local[0], local[1], local[2]};
    };
    // The reference direction stays that of the side of the grid points, from which the card gives the material angle.
    const base::Vec3 reference =
        toElement * (onGrids.axes * base::Vec3{std::cos(onGrids.userAngle), std::sin(onGrids.userAngle), 0.0});
    built.geometry.userAngle = std::atan2(reference[1], reference[0]);
    std::array<base::Vec3, NODES> arm{};
    for (std::size_t i = 0; i < NODES; ++i)
    {
        built.geometry.normal[i] = inElement(director[i]);
        arm[i] = toElement * (offset * director[i]);
    }
    data.onGridPoints = typename Data::OnGridPoints{
        onGrids, ShellNodeFrames<NODES>::build(corners.rows, corners.cdFrames, onGrids.axes, 0.0)};
    data.geometry = built.geometry;
    data.frames = ShellNodeFrames<NODES>::buildWithNodeOffsets(corners.rows, corners.cdFrames, data.geometry.axes, arm);
    return {};
}

template <typename Shell>
Resolution<typename EdgeShearShellFamily<Shell>::Data> EdgeShearShellFamily<Shell>::resolve(
    const ElementBatchView& view, const Columns& columns, std::int64_t row) const
{
    using Result = Resolution<Data>;
    const auto r = static_cast<std::size_t>(row);
    Resolution<ShellCorners<NODES>> corners = resolveShellCorners<NODES>(view, columns.connectivity, row);
    if (!corners)
        return Result::failure(std::move(corners.problem));
    Resolution<ShellSection> section = resolveShellSection(view, columns.sections, row);
    if (!section)
        return Result::failure(std::move(section.problem));
    auto geometry = Shell::buildGeometry(corners.value->positions);
    if (!geometry.problem.empty())
        return Result::failure(elementProblem(view, row, problem_code::DEGENERATE_GEOMETRY, geometry.problemField,
                                              std::move(geometry.problem)));

    Data data;
    data.geometry = geometry.geometry;
    // The normals the grid points share with the neighbouring elements, in the element frame.
    const ShellDirectors& directors = shellDirectors(view.index());
    for (std::size_t corner = 0; corner < NODES; ++corner)
        if (const std::optional<base::Vec3> shared = directors.sharedNormal(Shell::CARD, row, corner))
        {
            const base::Mat3& axes = data.geometry.axes;
            for (std::size_t k = 0; k < 3; ++k)
                data.geometry.normal[corner][k] =
                    axes(0, k) * (*shared)[0] + axes(1, k) * (*shared)[1] + axes(2, k) * (*shared)[2];
        }
    data.section = *section.value;
    if (std::optional<std::string> problem = offsetSectionProblem(data.section, columns.offset[r]))
        return Result::failure(elementProblem(view, row, problem_code::INVALID_FIELD, "offset", std::move(*problem)));
    if (const double middle = data.section.middleOffset(); middle != 0.0)
    {
        Data onMiddle = data;
        if (std::string problem = moveToOffset(onMiddle, *corners.value, columns.offset[r] + middle); !problem.empty())
            return Result::failure(
                elementProblem(view, row, problem_code::INVALID_FIELD, "offset", std::move(problem)));
        data.atMiddle = typename Data::OnGridPoints{onMiddle.geometry, onMiddle.frames};
    }
    if (std::string problem = moveToOffset(data, *corners.value, columns.offset[r]); !problem.empty())
        return Result::failure(elementProblem(view, row, problem_code::INVALID_FIELD, "offset", std::move(problem)));
    data.gridIds = corners.value->ids;
    // A free rise dilates the material, which is about the middle of the section: the homothety of the surface at
    // its middle (the laminate off its reference surface by its bottomOffset), carried by the normals. With that of
    // the reference surface, a curved laminate offset by e of its radius R took a strain e/R times the dilatation,
    // which a ply across its fibres multiplies: 29 % of the radial expansion of a ring of fibres around it, e/R = 1 %.
    if (const double middle = data.section.middleOffset(); middle != 0.0)
        for (std::size_t i = 0; i < NODES; ++i)
            for (std::size_t k = 0; k < 3; ++k)
                data.geometry.dilatation[i][k] = data.geometry.position[i][k] + middle * data.geometry.normal[i][k];
    Resolution<std::array<double, NODES>> thickness = resolveCornerThicknesses<NODES>(
        view, row, data.section, columns.thicknessFlag[r], columns.cornerThickness[row]);
    if (!thickness)
        return Result::failure(std::move(thickness.problem));
    data.thickness = *thickness.value;
    data.followsThickness =
        cornersFollowThickness(data.section, columns.thicknessFlag[r], columns.cornerThickness[row]);

    // The material axis from the element x axis: THETA from the user x axis (G1→G2), or the projection of MCID's x
    // axis on the element plane, measured and applied in the element frame.
    if (columns.matFrameId[r] == edge_shear_detail::NO_MAT_FRAME_ID)
    {
        data.materialAngle = data.geometry.userAngle + columns.theta[r] * std::numbers::pi / 180.0;
    }
    else
    {
        Resolution<input::CoordinateFrame> system =
            resolveRectangularFrame(view, row, columns.matFrameId[r], "matFrameId");
        if (!system)
            return Result::failure(std::move(system.problem));
        const base::Mat3& e = data.geometry.axes;
        const base::Mat3& axes = system.value->axes;
        const double alongX = axes(0, 0) * e(0, 0) + axes(1, 0) * e(1, 0) + axes(2, 0) * e(2, 0);
        const double alongY = axes(0, 0) * e(0, 1) + axes(1, 0) * e(1, 1) + axes(2, 0) * e(2, 1);
        if (std::hypot(alongX, alongY) <= edge_shear_detail::MATERIAL_FRAME_MIN_PROJECTION)
            return Result::failure(elementProblem(
                view, row, problem_code::DEGENERATE_GEOMETRY, "matFrameId",
                base::concatenate({"expected the x axis of coordinate system ", std::to_string(columns.matFrameId[r]),
                                   " to cross the element plane at an angle, found it normal to the element; give "
                                   "another ShellQuad4.matFrameId or a ShellQuad4.materialAngle"})));
        data.materialAngle = std::atan2(alongY, alongX);
    }
    data.values = plateSectionValuesOf(data.section);
    data.values.drillingFactor = directors.drillingFactor();
    data.values.drillingRule = directors.drillingRule();
    data.temperatureField = directors.temperatureField();
    data.constitutive = plateConstitutiveOf(data.values, data.materialAngle);
    if (std::optional<std::string> problem = Shell::integrationProblem(data.geometry, data.thickness))
        return Result::failure(
            elementProblem(view, row, problem_code::DEGENERATE_GEOMETRY, "node1", std::move(*problem)));
    return Result::success(std::move(data));
}

template <typename Shell>
typename EdgeShearShellFamily<Shell>::Data EdgeShearShellFamily<Shell>::resolved(const ElementBatchView& view,
                                                                                 std::int64_t row) const
{
    const Columns columns(view);
    return resolve(view, columns, row).required();
}

template <typename Shell>
void EdgeShearShellFamily<Shell>::check(const ElementBatchView& view, base::DiagnosticSink& sink) const
{
    checkRows(view, wholeBatch(view), sink);
}

template <typename Shell>
void EdgeShearShellFamily<Shell>::checkRows(const ElementBatchView& view, ElementRange range,
                                            base::DiagnosticSink& sink) const
{
    const Columns columns(view);
    std::int32_t warnedProperty = 0;
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        Resolution<Data> resolution = resolve(view, columns, row);
        if (!resolution)
            sink.report(std::move(resolution.problem));
        else
            reportSectionWarnings(resolution.value->section, warnedProperty, sink);
    }
}

// The design fields: ShellProp Z1 and Z2 move the stress fibres only, an AnisoMat2D stiffness term the stiffness,
// thermal loads and recovery (not the mass, which reads ρ and the thickness), NSM the mass only (the shared rules of
// core/DesignFieldUse); a pressure reads the element's own geometry only.
template <typename Shell>
FieldUse EdgeShearShellFamily<Shell>::designFieldUse(const DesignedField& field) const
{
    constexpr FieldUse ANISO_MAT2D_TERM_USE{true, false, true, true, false};
    const FieldUse use = findFieldUse(field, {{"ShellProp", "fiberDistance1", FieldUse::recoveryOnly()},
                                              {"ShellProp", "fiberDistance2", FieldUse::recoveryOnly()},
                                              {"AnisoMat2D", "stiffness", ANISO_MAT2D_TERM_USE}});
    return field.card == card() ? use : use.withoutDistributedLoads();
}

// The kernel's K in the element frame, carried to the displacement systems of the grid points through ZOFFS.
template <typename Shell>
void EdgeShearShellFamily<Shell>::computeStiffness(const ElementBatchView& view, ElementRange range,
                                                   ElementMatrixBlock& block) const
{
    const Columns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const ScalarMatrix<double, DOFS> k = Shell::stiffness(data.geometry, data.constitutive, data.thickness);
        appendMatrix(block, row, data.frames.dofs(), data.frames.toDisplacementSystems(edge_shear_detail::matrixOf(k)));
    }
}

template <typename Shell>
bool EdgeShearShellFamily<Shell>::computeStabilisationEnergies(const ElementBatchView& view, ElementRange range,
                                                               const NodalDisplacements& displacements,
                                                               std::span<double> energies) const
{
    const Columns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        energies[static_cast<std::size_t>(row - range.first)] = Shell::drillingEnergy(
            data.geometry, data.constitutive, data.thickness, data.frames.localDisplacements(displacements));
    }
    return true;
}

// The kernel's translational mass, ρ t + NSM per unit area (the ShellProp's NSM and the NSM cards' share; ρ of MID1, of
// MID2 without MID1, ShellSection), on the middle surface of the section, through its offset from the grid points.
template <typename Shell>
void EdgeShearShellFamily<Shell>::computeMass(const ElementBatchView& view, ElementRange range,
                                              const MassOptions& options, ElementMatrixBlock& block) const
{
    const Columns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const std::span<const double> addedMass = options.addedNonStructuralMass;
        const double added = addedMass.empty() ? 0.0 : addedMass[static_cast<std::size_t>(row)];
        const ScalarMatrix<double, DOFS> m = Shell::mass(data.middleGeometry(), data.values.density,
                                                         data.values.nonStructuralMass + added, data.thickness,
                                                         options.formulation);
        appendMatrix(block, row, data.frames.dofs(),
                     data.middleFrames().massMatrixToDisplacementSystems(edge_shear_detail::matrixOf(m),
                                                                         view.isMassOnOffsets()));
    }
}

template <typename Shell>
void EdgeShearShellFamily<Shell>::checkPressureLoads(const ElementBatchView& view,
                                                     std::span<const ElementPressure> pressures,
                                                     base::DiagnosticSink& sink) const
{
    checkShellPressures(view, pressures, sink);
}

// The kernel's pressure loads (FacePressureLoad, and ShellPressureLoad as a uniform FacePressureLoad), without the
// offset unless ModelParams OffsetDefinition puts the loads on it.
template <typename Shell>
void EdgeShearShellFamily<Shell>::computePressureLoads(const ElementBatchView& view,
                                                       std::span<const ElementPressure> pressures,
                                                       ElementVectorBlock& block) const
{
    const Columns columns(view);
    for (const ElementPressure& pressure : pressures)
    {
        const Data data = resolve(view, columns, pressure.elementRow).required();
        const typename Shell::Geometry& geometry = data.geometryOfLoads(view.areLoadsOnOffsets());
        const PressureDirection direction = pressureDirectionOf(view, pressure, geometry.axes);
        if (!direction.problem.empty())
            throw std::invalid_argument(base::concatenate(
                {std::string(card()), " ", std::to_string(view.elementId(pressure.elementRow)), ": ", direction.problem,
                 " (the loads facet was called on a pressure checkPressureLoads() refuses: a bug "
                 "of O_o_Solver, report it)"}));
        const std::array<double, DOFS> loads =
            Shell::pressureLoads(geometry, pressure.cornerPressures, direction.inElementFrame);
        block.append(
            pressure.elementRow, data.frames.dofs(),
            data.framesOfLoads(view.areLoadsOnOffsets()).loadsToDisplacementSystems(loads, view.areLoadsOnOffsets()));
    }
}

template <typename Shell>
std::optional<PressureSurface> EdgeShearShellFamily<Shell>::pressureSurfaceOf(const ElementBatchView& view,
                                                                              const ElementPressure& pressure) const
{
    return shellPressureSurface(view, pressure.elementRow, Shell::NODES, Shell::NODES);
}

template <typename Shell>
void EdgeShearShellFamily<Shell>::checkThermalLoads(const ElementBatchView& view,
                                                    const ElementTemperatures& temperatures,
                                                    base::DiagnosticSink& sink) const
{
    const Columns columns(view);
    for (std::int64_t row = 0; row < view.rowCount(); ++row)
    {
        Resolution<Data> data = resolve(view, columns, row);
        if (!data)
            continue; // check() reports it
        Resolution<ShellTemperatureChange> change =
            resolveShellTemperature(view, row, temperatures, data.value->frames.gridRows, data.value->section);
        if (!change)
            sink.report(std::move(change.problem));
    }
}

// The kernel's thermal loads of the element's mean temperature change and gradient, through the offset under every
// ModelParams OffsetDefinition. They are not loads applied to the element, which that parameter places, but K d of
// its free thermal deformation d: with the stiffness Tᵀ K T of the offset element they are Tᵀ f, and a free element
// with an offset has no stress under a temperature rise. Without the moments ZOFFS·n × F of the thermal forces F it
// would bend (a free plate by the curvature 12 α ΔT ZOFFS / t²).
template <typename Shell>
void EdgeShearShellFamily<Shell>::computeThermalLoads(const ElementBatchView& view, ElementRange range,
                                                      const ElementTemperatures& temperatures,
                                                      ElementVectorBlock& block) const
{
    const Columns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const ShellTemperatureChange change =
            resolveShellTemperature(view, row, temperatures, data.frames.gridRows, data.section).required();
        if (change.isZero())
            continue;
        const PlateThermalStrain thermal = edge_shear_detail::loadedThermalStrainOf(data, change);
        const std::array<double, DOFS> loads =
            Shell::thermalLoads(data.geometry, data.constitutive, data.thickness, thermal);
        block.append(row, data.frames.dofs(),
                     data.frames.loadsToDisplacementSystems(loads, input::THERMAL_LOADS_ON_OFFSETS));
    }
}

// The membrane forces of the preload at the points of the kernel (the thermal force removed), then the
// kernel's membrane-stress differential stiffness, carried to the displacement systems through ZOFFS.
template <typename Shell>
void EdgeShearShellFamily<Shell>::computeDifferentialStiffness(const ElementBatchView& view, ElementRange range,
                                                               const NodalDisplacements& preload,
                                                               ElementMatrixBlock& block) const
{
    const Columns columns(view);
    for (std::int64_t row = range.first; row < range.last; ++row)
    {
        const Data data = resolve(view, columns, row).required();
        const ShellTemperatureChange temperature =
            preload.temperatures == nullptr
                ? ShellTemperatureChange{}
                : resolveShellTemperature(view, row, *preload.temperatures, data.frames.gridRows, data.section)
                      .required();
        const auto forces = Shell::preloadForces(data.geometry, data.constitutive, data.thickness,
                                                 edge_shear_detail::loadedThermalStrainOf(data, temperature),
                                                 data.frames.localDisplacements(preload));
        // The forces of the reference surface turn the translations of the middle surface, where the material is:
        // a laminate whose reference surface is a skin buckles as the same laminate centred on its grid points.
        appendMatrix(block, row, data.frames.dofs(),
                     data.middleFrames().toDisplacementSystems(
                         Shell::differentialStiffness(data.middleGeometry(), forces)));
    }
}

} // namespace oos::elements
