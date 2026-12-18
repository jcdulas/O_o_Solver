#include "oos/elements/planes/PlaneGrids.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace oos::elements
{

namespace
{

// The relative distance from a coordinate plane below which a grid point is on it: a fraction of the largest extent
// of the element.
constexpr double PLANE_TOLERANCE = 1.0e-6;

template <std::size_t N>
Resolution<PlaneGridPoints> gridPointsOf(const ElementBatchView& view, const ShellConnectivity& connectivity,
                                         std::int64_t row)
{
    Resolution<ShellCorners<N>> corners = resolveShellCorners<N>(view, connectivity, row);
    if (!corners)
        return Resolution<PlaneGridPoints>::failure(std::move(corners.problem));
    PlaneGridPoints points;
    points.rows.assign(corners.value->rows.begin(), corners.value->rows.end());
    points.ids.assign(corners.value->ids.begin(), corners.value->ids.end());
    points.positions.assign(corners.value->positions.begin(), corners.value->positions.end());
    points.cdFrames.assign(corners.value->cdFrames.begin(), corners.value->cdFrames.end());
    return Resolution<PlaneGridPoints>::success(std::move(points));
}

// T_i = [e_aᵀ; e_bᵀ] R_i: the in-plane components of a translation of a grid point given in its displacement system.
std::array<std::array<double, 3>, 2> inPlaneMap(BasicPlane plane, const base::Mat3& cdFrame)
{
    const std::array<base::Vec3, 2> axes{firstPlaneAxis(), secondPlaneAxis(plane)};
    std::array<std::array<double, 3>, 2> map{};
    for (std::size_t m = 0; m < 2; ++m)
        for (std::size_t k = 0; k < 3; ++k)
            map[m][k] = axes[m].x() * cdFrame(0, k) + axes[m].y() * cdFrame(1, k) + axes[m].z() * cdFrame(2, k);
    return map;
}

} // namespace

std::optional<double> givenRealValue(std::span<const double> values, const base::ValidityView& valid, std::int64_t row)
{
    if (values.empty() || !valid.isValid(row))
        return std::nullopt;
    const double value = values[static_cast<std::size_t>(row)];
    if (std::isnan(value))
        return std::nullopt;
    return value;
}

std::optional<BasicPlane> basicPlaneOf(std::span<const base::Vec3> positions)
{
    double extent = 0.0;
    for (const base::Vec3& p : positions)
        for (const base::Vec3& q : positions)
            extent = std::max({extent, std::abs(p.x() - q.x()), std::abs(p.y() - q.y()), std::abs(p.z() - q.z())});
    const double tolerance = PLANE_TOLERANCE * extent;
    const auto isConstant = [&](auto coordinate)
    {
        for (const base::Vec3& p : positions)
            if (std::abs(coordinate(p) - coordinate(positions.front())) > tolerance)
                return false;
        return true;
    };
    if (isConstant([](const base::Vec3& p) { return p.y(); }))
        return BasicPlane::XZ;
    if (isConstant([](const base::Vec3& p) { return p.z(); }))
        return BasicPlane::XY;
    return std::nullopt;
}

base::Vec3 firstPlaneAxis() noexcept
{
    return {1.0, 0.0, 0.0};
}

base::Vec3 secondPlaneAxis(BasicPlane plane) noexcept
{
    return plane == BasicPlane::XZ ? base::Vec3{0.0, 0.0, 1.0} : base::Vec3{0.0, 1.0, 0.0};
}

Resolution<PlaneGridPoints> resolvePlaneGridPoints(const ElementBatchView& view, const ShellConnectivity& connectivity,
                                                   std::int64_t row, std::size_t count)
{
    switch (count)
    {
    case 3:
        return gridPointsOf<3>(view, connectivity, row);
    case 4:
        return gridPointsOf<4>(view, connectivity, row);
    case 6:
        return gridPointsOf<6>(view, connectivity, row);
    default:
        break;
    }
    return gridPointsOf<8>(view, connectivity, row);
}

std::vector<ElementDof> planeTranslationDofs(std::span<const std::int32_t> gridRows)
{
    std::vector<ElementDof> result;
    result.reserve(3 * gridRows.size());
    for (const std::int32_t gridRow : gridRows)
        for (int k = 1; k <= 3; ++k)
            result.push_back(ElementDof::grid(gridRow, k));
    return result;
}

std::vector<double> planeToDisplacementSystems(const PlaneMatrix& local, BasicPlane plane,
                                               std::span<const base::Mat3> cdFrames)
{
    const std::size_t n = cdFrames.size();
    std::vector<std::array<std::array<double, 3>, 2>> maps;
    maps.reserve(n);
    for (const base::Mat3& frame : cdFrames)
        maps.push_back(inPlaneMap(plane, frame));
    const std::size_t size = 3 * n;
    std::vector<double> result(size * size, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t r = 0; r < 3; ++r)
                for (std::size_t c = 0; c < 3; ++c)
                {
                    double sum = 0.0;
                    for (std::size_t m = 0; m < 2; ++m)
                        for (std::size_t k = 0; k < 2; ++k)
                            sum += maps[i][m][r] * local(2 * i + m, 2 * j + k) * maps[j][k][c];
                    result[(3 * i + r) * size + 3 * j + c] = sum;
                }
    return result;
}

std::vector<double> planeDisplacementsOf(const NodalDisplacements& displacements, BasicPlane plane,
                                         std::span<const std::int32_t> gridRows, std::span<const base::Mat3> cdFrames)
{
    const std::size_t n = gridRows.size();
    std::vector<double> q(2 * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto map = inPlaneMap(plane, cdFrames[i]);
        for (std::size_t k = 0; k < 3; ++k)
        {
            const double u = displacements.valueAt(ElementDof::grid(gridRows[i], static_cast<int>(k + 1)));
            q[2 * i] += map[0][k] * u;
            q[2 * i + 1] += map[1][k] * u;
        }
    }
    return q;
}

Resolution<std::vector<double>> resolvePlaneTemperatures(const ElementBatchView& view, std::int64_t row,
                                                         std::span<const std::int32_t> gridRows,
                                                         std::span<const std::int32_t> gridIds,
                                                         double referenceTemperature,
                                                         const ElementTemperatures& temperatures)
{
    using Result = Resolution<std::vector<double>>;
    std::vector<double> changes(gridRows.size(), 0.0);
    if (temperatures.isCombination())
        return combinedChangeOf(
            temperatures, std::move(changes),
            [&](const ElementTemperatures& term)
            { return resolvePlaneTemperatures(view, row, gridRows, gridIds, referenceTemperature, term); },
            [](std::vector<double>& sum, const std::vector<double>& part, double factor)
            {
                for (std::size_t i = 0; i < sum.size(); ++i)
                    sum[i] += factor * part[i];
            });
    if (!temperatures.hasTemperatureLoad)
        return Result::success(std::move(changes));
    for (std::size_t i = 0; i < gridRows.size(); ++i)
    {
        const std::optional<double> load = temperatures.load.atGridRow(gridRows[i]);
        if (!load)
            return Result::failure(elementProblem(
                view, row, problem_code::INVALID_FIELD, "TemperatureSelection(LOAD)",
                base::concatenate({"expected a temperature at grid point ", std::to_string(gridIds[i]),
                                   " in the thermal load set, found none; give the grid point a NodeTemperatureLoad or "
                                   "the set a DefaultTemperatureLoad"})));
        changes[i] = *load - temperatures.initial.atGridRow(gridRows[i]).value_or(referenceTemperature);
    }
    return Result::success(std::move(changes));
}

std::vector<double> planeForcesToDisplacementSystems(std::span<const double> forces, BasicPlane plane,
                                                     std::span<const base::Mat3> cdFrames)
{
    std::vector<double> values;
    for (std::size_t i = 0; i < cdFrames.size(); ++i)
    {
        const base::Vec3 basic = forces[2 * i] * firstPlaneAxis() + forces[2 * i + 1] * secondPlaneAxis(plane);
        const base::Vec3 inFrame = cdFrames[i].transposed() * basic;
        values.insert(values.end(), inFrame.components.begin(), inFrame.components.end());
    }
    return values;
}

} // namespace oos::elements
