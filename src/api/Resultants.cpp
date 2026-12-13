#include "oos/api/Resultants.hpp"

#include "FastenerAuxiliaryPoints.hpp"
#include "oos/base/math/Mat3.hpp"
#include "oos/base/math/Vec3.hpp"

namespace oos::api
{

namespace
{

constexpr std::size_t COMPONENTS = output::NodalResultTable::COMPONENT_COUNT;
constexpr std::size_t ROTATION_TERMS = 9;

// The rows of the components of the forces, and the columns of the resultant.
enum Row : std::size_t
{
    FX = 0,
    FY = 1,
    FZ = 2,
    MX = 3,
    MY = 4,
    MZ = 5
};
enum Column : std::size_t
{
    T1 = 0,
    T2 = 1,
    T3 = 2,
    R1 = 3,
    R2 = 4,
    R3 = 5
};

// The CD-to-basic rotation of a grid point row (the identity when the snapshot has none).
base::Mat3 rotationOf(const input::NodeTable& nodes, std::int64_t row)
{
    if (!nodes.hasCdRotations())
        return base::Mat3::identity();
    base::Mat3 rotation;
    const std::span<const double> values =
        nodes.cdRotations().subspan(ROTATION_TERMS * static_cast<std::size_t>(row), ROTATION_TERMS);
    for (std::size_t k = 0; k < ROTATION_TERMS; ++k)
        rotation.values[k] = values[k];
    return rotation;
}

} // namespace

NodalResultants::NodalResultants(const input::ModelSnapshot& snapshot)
{
    const input::NodeTable& nodes = snapshot.nodes();
    const std::span<const std::int32_t> ids = nodes.ids();
    const base::FixedListView<double> positions = nodes.positionsInBasic();
    for (std::size_t row = 0; row < ids.size(); ++row)
    {
        const std::span<const double> xyz = positions[static_cast<std::int64_t>(row)];
        m_points.emplace(ids[row], Point{{xyz[0], xyz[1], xyz[2]}, rotationOf(nodes, static_cast<std::int64_t>(row))});
    }
    for (const auto& [id, position] : fastenerAuxiliaryPositions(snapshot))
        m_points.emplace(id, Point{position, base::Mat3::identity()});
}

NodalResultant NodalResultants::of(std::span<const std::int32_t> ids, std::span<const std::int8_t> pointTypes,
                                   std::span<const double> values) const
{
    NodalResultant resultant;
    const auto add = [&resultant](Row row, Column column, double value)
    { resultant.contributions[row * COMPONENTS + column] += value; };
    for (std::size_t point = 0; point < ids.size(); ++point)
    {
        if (pointTypes[point] != static_cast<std::int8_t>(output::PointType::Grid))
            continue;
        const auto found = m_points.find(ids[point]);
        if (found == m_points.end())
            continue;
        const double* row = values.data() + point * COMPONENTS;
        const base::Vec3 force = found->second.rotation * base::Vec3{row[0], row[1], row[2]};
        const base::Vec3 moment = found->second.rotation * base::Vec3{row[3], row[4], row[5]};
        const double x = found->second.position[0];
        const double y = found->second.position[1];
        const double z = found->second.position[2];
        add(FX, T1, force[0]);
        add(FX, R2, z * force[0]);
        add(FX, R3, -y * force[0]);
        add(FY, T2, force[1]);
        add(FY, R1, -z * force[1]);
        add(FY, R3, x * force[1]);
        add(FZ, T3, force[2]);
        add(FZ, R1, y * force[2]);
        add(FZ, R2, -x * force[2]);
        add(MX, R1, moment[0]);
        add(MY, R2, moment[1]);
        add(MZ, R3, moment[2]);
    }
    for (std::size_t row = 0; row < COMPONENTS; ++row)
    {
        for (std::size_t column = 0; column < COMPONENTS; ++column)
            resultant.totals[column] += resultant.contributions[row * COMPONENTS + column];
    }
    return resultant;
}

NodalResultant nodalResultantOf(const input::ModelSnapshot& snapshot, const output::NodalResultTable& table)
{
    return NodalResultants(snapshot).of({table.ids.data(), table.rowCount()},
                                        {table.pointTypes.data(), table.rowCount()},
                                        {table.values.data(), table.rowCount() * COMPONENTS});
}

} // namespace oos::api
