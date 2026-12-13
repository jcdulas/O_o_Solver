#include "FastenerAuxiliaryPoints.hpp"

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/elements/core/ElementRegistry.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/elements/fasteners/fastener/FastenerElement.hpp"
#include "oos/input/tables/FastenerPiercingTable.hpp"
#include "oos/input/tables/ParamTable.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <string>
#include <utility>

namespace oos::api
{

namespace
{

constexpr std::string_view DIAGNOSTIC_CODE = "fastener-auxiliary-points";
constexpr std::size_t COMPONENTS = output::NodalResultTable::COMPONENT_COUNT;
constexpr std::size_t CORNERS_PER_SIDE = 4;
constexpr std::string_view MOTION_KINDS[] = {"displacements", "eigenvectors"};
constexpr std::string_view MULTI_POINT_FORCES = "multiPointConstrForces";

// The ID of the first auxiliary point the model asks for, 0 for none. A value that is not an integer of zero or more
// is reported and asks for none.
std::int64_t firstIdOf(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& diagnostics)
{
    if (!snapshot.hasTable(input::TableRole::Params))
        return 0;
    const std::optional<input::ParamValue> value = snapshot.params().find(FASTENER_AUXILIARY_POINTS_PARAMETER);
    if (!value)
        return 0;
    if (value->kind == input::ParamValue::Kind::Integer && value->integer >= 0)
        return value->integer;
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Warning;
    diagnostic.code = std::string(DIAGNOSTIC_CODE);
    diagnostic.message =
        base::concatenate({"expected the model parameter ", FASTENER_AUXILIARY_POINTS_PARAMETER,
                           " to be the ID of the first auxiliary point of the fasteners (an integer, 0 for none); "
                           "the nodal tables have no auxiliary point: give an integer, or remove the parameter"});
    diagnostics.push_back(std::move(diagnostic));
    return 0;
}

bool isMotionKind(std::string_view kind)
{
    return std::find(std::begin(MOTION_KINDS), std::end(MOTION_KINDS), kind) != std::end(MOTION_KINDS);
}

// Whether a table holds every grid point of the model (a request of every point, not of a set).
bool holdsEveryGridPoint(const output::NodalResultTable& table, const input::ModelSnapshot& snapshot)
{
    std::int64_t grids = 0;
    for (std::size_t row = 0; row < table.rowCount(); ++row)
        grids += table.pointTypes.data()[row] == static_cast<std::int8_t>(output::PointType::Grid) ? 1 : 0;
    return grids == snapshot.nodes().rowCount();
}

// The six values of each auxiliary point of the fasteners in one table, ten points a fastener.
using PointValues = std::vector<std::array<double, COMPONENTS>>;

// The values of the auxiliary points under the motions of a table of displacements or mode shapes, and the forces of
// the fasteners on A and B under them.
struct CaseValues
{
    PointValues motions;
    PointValues forces;
};

CaseValues caseValuesOf(const output::NodalResultTable& table, const input::ModelSnapshot& snapshot,
                        const elements::SnapshotIndex& index, const elements::FastenerElement& family,
                        const elements::ElementBatchView& view, std::span<const std::int64_t> rows)
{
    // The displacements in the order of the node table, six per grid point in its displacement system: the values of
    // the table, which hold every grid point.
    std::vector<double> grid(COMPONENTS * static_cast<std::size_t>(snapshot.nodes().rowCount()), 0.0);
    for (std::size_t row = 0; row < table.rowCount(); ++row)
    {
        if (table.pointTypes.data()[row] != static_cast<std::int8_t>(output::PointType::Grid))
            continue;
        const std::optional<std::int32_t> gridRow = index.points().findGrid(table.ids.data()[row]);
        if (!gridRow)
            continue;
        std::copy_n(table.values.data() + row * COMPONENTS, COMPONENTS,
                    grid.begin() + static_cast<std::ptrdiff_t>(COMPONENTS * static_cast<std::size_t>(*gridRow)));
    }
    elements::NodalDisplacements displacements;
    displacements.grid = grid;

    CaseValues values;
    const std::size_t count = rows.size() * static_cast<std::size_t>(FASTENER_AUXILIARY_POINT_COUNT);
    values.motions.assign(count, {});
    values.forces.assign(count, {});
    for (std::size_t k = 0; k < rows.size(); ++k)
    {
        const std::optional<elements::FastenerElement::AuxiliaryPoints> points =
            family.auxiliaryPoints(view, rows[k], displacements);
        if (!points)
            continue;
        const std::size_t first = k * static_cast<std::size_t>(FASTENER_AUXILIARY_POINT_COUNT);
        for (std::size_t side = 0; side < 2; ++side)
        {
            for (std::size_t c = 0; c < COMPONENTS; ++c)
            {
                values.motions[first + side][c] = points->motions[COMPONENTS * side + c];
                values.forces[first + side][c] = points->forces[COMPONENTS * side + c];
            }
            const std::vector<base::Vec3>& corners = points->corners[side];
            for (std::size_t corner = 0; corner < corners.size() && corner < CORNERS_PER_SIDE; ++corner)
            {
                for (std::size_t c = 0; c < 3; ++c)
                    values.motions[first + 2 + CORNERS_PER_SIDE * side + corner][c] = corners[corner][c];
            }
        }
    }
    return values;
}

// The rows of the Fastener batch of a set in the order of their element IDs, and that batch; none without one.
std::pair<const assembly::AssemblyBatch*, std::vector<std::int64_t>> fastenerRowsOf(const assembly::ElementSet& set)
{
    for (const assembly::AssemblyBatch& batch : set.batches())
    {
        if (dynamic_cast<const elements::FastenerElement*>(batch.family) == nullptr || batch.view.rowCount() == 0)
            continue;
        std::vector<std::int64_t> rows(static_cast<std::size_t>(batch.view.rowCount()));
        for (std::size_t row = 0; row < rows.size(); ++row)
            rows[row] = static_cast<std::int64_t>(row);
        std::stable_sort(rows.begin(), rows.end(), [&batch](std::int64_t left, std::int64_t right)
                         { return batch.view.elementId(left) < batch.view.elementId(right); });
        return {&batch, std::move(rows)};
    }
    return {nullptr, {}};
}

// The table with the auxiliary points appended, their values `values` (zeros when empty), in buffers of the budget.
void appendPoints(output::NodalResultTable& table, std::int64_t firstId, std::size_t fasteners,
                  const PointValues& values, base::MemoryBudget& budget)
{
    const std::size_t added = fasteners * static_cast<std::size_t>(FASTENER_AUXILIARY_POINT_COUNT);
    const std::size_t rows = table.rowCount() + added;
    base::BudgetedBuffer<std::int32_t> ids(budget, rows, "fastener auxiliary point IDs");
    base::BudgetedBuffer<std::int8_t> types(budget, rows, "fastener auxiliary point types");
    base::BudgetedBuffer<double> numbers(budget, rows * COMPONENTS, "fastener auxiliary point values");
    std::copy_n(table.ids.data(), table.rowCount(), ids.data());
    std::copy_n(table.pointTypes.data(), table.rowCount(), types.data());
    std::copy_n(table.values.data(), table.rowCount() * COMPONENTS, numbers.data());
    for (std::size_t point = 0; point < added; ++point)
    {
        const std::size_t row = table.rowCount() + point;
        ids.data()[row] = static_cast<std::int32_t>(firstId + static_cast<std::int64_t>(point));
        types.data()[row] = static_cast<std::int8_t>(output::PointType::Grid);
        for (std::size_t c = 0; c < COMPONENTS; ++c)
            numbers.data()[row * COMPONENTS + c] = values.empty() ? 0.0 : values[point][c];
    }
    table.ids = std::move(ids);
    table.pointTypes = std::move(types);
    table.values = std::move(numbers);
}

} // namespace

void addFastenerAuxiliaryPoints(const input::ModelSnapshot& snapshot, output::ResultArrays& tables,
                                base::MemoryBudget& budget, std::vector<base::Diagnostic>& diagnostics)
{
    const std::int64_t firstId = firstIdOf(snapshot, diagnostics);
    if (firstId == 0 || tables.nodalTables.empty())
        return;
    const elements::SnapshotIndex index(snapshot, budget);
    const elements::ElementRegistry registry = elements::ElementRegistry::forModel(snapshot);
    const assembly::ElementSet set(index, registry);
    const auto [fasteners, rows] = fastenerRowsOf(set);
    if (fasteners != nullptr)
    {
        const assembly::AssemblyBatch& batch = *fasteners;
        const auto* family = dynamic_cast<const elements::FastenerElement*>(batch.family);

        // the values of each case with motions, by its subcase and its step
        std::vector<std::pair<std::pair<std::int32_t, std::int32_t>, CaseValues>> cases;
        for (const output::NodalResultTable& table : tables.nodalTables)
        {
            if (isMotionKind(table.kind) && holdsEveryGridPoint(table, snapshot))
                cases.emplace_back(std::pair{table.subcase, table.step},
                                   caseValuesOf(table, snapshot, index, *family, batch.view, rows));
        }
        const auto caseOf = [&cases](const output::NodalResultTable& table) -> const CaseValues*
        {
            for (const auto& [key, values] : cases)
            {
                if (key == std::pair{table.subcase, table.step})
                    return &values;
            }
            return nullptr;
        };
        for (output::NodalResultTable& table : tables.nodalTables)
        {
            if (!holdsEveryGridPoint(table, snapshot))
                continue;
            const CaseValues* values = caseOf(table);
            if (isMotionKind(table.kind))
                appendPoints(table, firstId, rows.size(), values->motions, budget);
            else if (table.kind == MULTI_POINT_FORCES)
            {
                if (values != nullptr)
                    appendPoints(table, firstId, rows.size(), values->forces, budget);
            }
            else
                appendPoints(table, firstId, rows.size(), {}, budget);
        }
    }
}

std::unordered_map<std::int32_t, base::Vec3> fastenerAuxiliaryPositions(const input::ModelSnapshot& snapshot)
{
    std::unordered_map<std::int32_t, base::Vec3> positions;
    std::vector<base::Diagnostic> ignored; // addFastenerAuxiliaryPoints reports a parameter that is not an integer
    const std::int64_t firstId = firstIdOf(snapshot, ignored);
    if (firstId == 0 || !snapshot.hasTable(input::TableRole::FastenerPiercings))
        return positions;
    base::MemoryBudget budget(base::MemoryBudget::UNLIMITED);
    const elements::SnapshotIndex index(snapshot, budget);
    const elements::ElementRegistry registry = elements::ElementRegistry::forModel(snapshot);
    const assembly::ElementSet set(index, registry);
    const auto [fasteners, rows] = fastenerRowsOf(set);
    if (fasteners == nullptr)
        return positions;
    const input::FastenerPiercingTable& table = snapshot.fastenerPiercings();
    const base::FixedListView<double> grids = snapshot.nodes().positionsInBasic();
    const auto idOf = [firstId](std::size_t fastener, std::size_t point)
    {
        return static_cast<std::int32_t>(
            firstId +
            static_cast<std::int64_t>(fastener * static_cast<std::size_t>(FASTENER_AUXILIARY_POINT_COUNT) + point));
    };
    for (std::size_t k = 0; k < rows.size(); ++k)
    {
        const std::optional<input::FastenerPiercingRows> sides = table.findFastener(fasteners->view.elementId(rows[k]));
        if (!sides)
            continue;
        for (std::size_t side = 0; side < 2; ++side)
        {
            const input::PiercingRows sideRows = side == 0 ? sides->sideA : sides->sideB;
            if (sideRows.isEmpty())
                continue;
            const std::span<const double> point = table.piercingPoints()[sideRows.first];
            positions[idOf(k, side)] = {point[0], point[1], point[2]};
            const input::FootprintSamples& corners = table.cornerFootprint();
            if (sideRows.first >= corners.rowCount())
                continue;
            for (std::int64_t corner = 0;
                 corner < corners.count(sideRows.first) && corner < static_cast<std::int64_t>(CORNERS_PER_SIDE);
                 ++corner)
            {
                const input::FootprintSample sample = corners.at(sideRows.first, corner);
                base::Vec3 position;
                for (std::size_t j = 0; j < sample.grids.size(); ++j)
                {
                    const std::optional<std::int32_t> gridRow = index.points().findGrid(sample.grids[j]);
                    if (!gridRow)
                        continue;
                    const std::span<const double> xyz = grids[*gridRow];
                    position = position + sample.shapeValues[j] * base::Vec3{xyz[0], xyz[1], xyz[2]};
                }
                positions[idOf(k, 2 + CORNERS_PER_SIDE * side + static_cast<std::size_t>(corner))] = position;
            }
        }
    }
    return positions;
}

} // namespace oos::api
