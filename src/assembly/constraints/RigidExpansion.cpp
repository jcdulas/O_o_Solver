#include "oos/assembly/constraints/RigidExpansion.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <utility>
#include <vector>

namespace oos::assembly
{

namespace
{

// The growth of one element at a grid point, in the basic system, and its rate: the share of the arm it grows by.
struct PointGrowth
{
    base::Vec3 move;
    double rate = 0.0;
};
// The growth of one element at its grid points (their rows).
using ElementGrowth = std::map<std::int32_t, PointGrowth>;

bool isRigidElement(ConstraintSource source)
{
    return source == ConstraintSource::RigidBodyMulti || source == ConstraintSource::RigidBodyStar ||
           source == ConstraintSource::RigidInterpolation || source == ConstraintSource::RigidBar ||
           source == ConstraintSource::RigidRod;
}

double coefficientAt(const input::RigidTable& table, std::int64_t row)
{
    const double value = table.expansionCoefficients()[static_cast<std::size_t>(row)];
    return table.expansionValidity().isValid(row) && std::isfinite(value) ? value : 0.0;
}

double referenceAt(const input::RigidTable& table, std::int64_t row)
{
    constexpr const char* COLUMN = "referenceTemperature";
    const base::ContractReader& reader = table.reader();
    if (!reader.hasColumn(COLUMN) || !reader.validity(COLUMN).isValid(row))
        return 0.0;
    const double value = reader.values<double>(COLUMN, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
    return std::isfinite(value) ? value : 0.0;
}

// The growth of the element on the rows [begin, end) of the table.
ElementGrowth growthOf(const input::RigidTable& table, std::int64_t begin, std::int64_t end, const DofMap& dofMap,
                       const input::PointIndex& points, const elements::ElementTemperatures& temperatures)
{
    const double coefficient = coefficientAt(table, begin);
    const double reference = referenceAt(table, begin);
    // The arms start at the reference point of an interpolation (its dependent rows), at the first independent point
    // of the others.
    const bool isInterpolation = table.types()[begin] == "RigidInterpolation";
    const base::DictionaryView roles = table.roles();
    const std::span<const std::int32_t> ids = table.nodeIds();
    std::optional<std::int32_t> origin;
    for (std::int64_t row = begin; row < end && !origin; ++row)
        if ((roles[row] == "dependent") == isInterpolation)
            origin = points.findGrid(ids[static_cast<std::size_t>(row)]);
    ElementGrowth growth;
    if (!origin)
        return growth;
    const auto riseAt = [&](std::int32_t grid)
    {
        const std::optional<double> load = temperatures.load.atGridRow(grid);
        const std::optional<double> initial = temperatures.initial.atGridRow(grid);
        const double start = initial.value_or(reference);
        return load.value_or(start) - start;
    };
    const double riseAtOrigin = riseAt(*origin);
    const base::Vec3 from = dofMap.positionInBasic(*origin);
    for (std::int64_t row = begin; row < end; ++row)
        if (const std::optional<std::int32_t> grid = points.findGrid(ids[static_cast<std::size_t>(row)]))
        {
            const double rate = coefficient * 0.5 * (riseAtOrigin + riseAt(*grid));
            growth[*grid] = {rate * (dofMap.positionInBasic(*grid) - from), rate};
        }
    return growth;
}

// The unknowns of the edges and faces of an element formulation in the displacement u(x) = x, which a growth scales:
// what their curves add to the straight lines between their grid points grows as these do. Made when a relation names
// such an unknown (a RigidInterpolation read over the faces of solids).
class EntityPositions
{
public:
    explicit EntityPositions(const DofMap& dofMap) : m_dofMap(&dofMap) {}

    [[nodiscard]] double at(base::DofIndex dof)
    {
        if (m_values.empty())
        {
            m_values.assign(static_cast<std::size_t>(m_dofMap->gSetSize()), 0.0);
            m_dofMap->addAffineEntityField(base::Mat3::identity(), base::Vec3{}, m_values);
        }
        return m_values[static_cast<std::size_t>(dof)];
    }

private:
    const DofMap* m_dofMap;
    std::vector<double> m_values; // the g set, once
};

// The growth at a DOF: the component of w of a translation, zero for a rotation; at an unknown of an edge or of a face,
// that of its curve, at the mean rate of its grid points.
double componentOf(const ElementGrowth& growth, const DofMap& dofMap, EntityPositions& entityPositions,
                   base::DofIndex dof)
{
    const DofLabel label = dofMap.labelOf(dof);
    if (label.kind == input::PointKind::Entity)
    {
        const std::vector<std::int32_t> grids = dofMap.formulation()->entityGridRows(dofMap.layoutKind(), label.row);
        double rates = 0.0;
        for (const std::int32_t grid : grids)
            if (const auto found = growth.find(grid); found != growth.end())
                rates += found->second.rate;
        return grids.empty() ? 0.0 : rates / static_cast<double>(grids.size()) * entityPositions.at(dof);
    }
    if (label.kind != input::PointKind::Grid || label.component > 3)
        return 0.0;
    const auto found = growth.find(label.row);
    if (found == growth.end())
        return 0.0;
    const base::Vec3 inFrame = dofMap.cdToBasic(label.row).transposed() * found->second.move;
    return inFrame[static_cast<std::size_t>(label.component - 1)];
}

// Adds to each relation the growth of the dependent DOFs its terms name, the children before their parents (the reverse
// of chainOrder). `takesFormulation` false: the relations of the model alone, as if those of the element formulation
// had no growth.
void carryThroughChains(const RigidElimination& gm, std::span<double> growthG, bool takesFormulation)
{
    std::map<base::DofIndex, std::size_t> rowsOfFormulation; // bounded by the relations of the formulation
    for (std::size_t i = 0; i < gm.rowCount() && !takesFormulation; ++i)
        if (gm.sourceOf(i) == ConstraintSource::Formulation)
            rowsOfFormulation.emplace(gm.mDofs()[i], i);
    const std::span<const std::int64_t> order = gm.chainOrder();
    for (std::size_t k = order.size(); k-- > 0;)
    {
        const auto parent = static_cast<std::size_t>(order[k]);
        if (!takesFormulation && gm.sourceOf(parent) == ConstraintSource::Formulation)
            continue;
        double& value = growthG[static_cast<std::size_t>(gm.mDofs()[parent])];
        for (const ConstraintTerm& term : gm.relationTerms(parent))
            if (gm.isDependent(term.dof) && rowsOfFormulation.count(term.dof) == 0)
                value += term.coefficient * growthG[static_cast<std::size_t>(term.dof)];
    }
}

} // namespace

bool hasRigidExpansion(const input::RigidTable& table)
{
    if (!table.hasExpansionCoefficients())
        return false;
    for (std::int64_t row = 0; row < table.rowCount(); ++row)
        if (coefficientAt(table, row) != 0.0)
            return true;
    return false;
}

void addRigidExpansion(const input::RigidTable& table, const RigidElimination& gm, const DofMap& dofMap,
                       const input::PointIndex& points, const elements::ElementTemperatures& temperatures,
                       std::span<double> growthG, const FormulationRelations* formulation)
{
    if (!hasRigidExpansion(table) || !temperatures.hasTemperatureLoad)
        return;
    // The elements that grow, by ID (the rows of an element are contiguous).
    std::map<std::int32_t, ElementGrowth> growths; // bounded by the rigid elements
    const std::span<const std::int32_t> ids = table.ids();
    for (std::int64_t begin = 0, end = 0; begin < table.rowCount(); begin = end)
    {
        const std::int32_t id = ids[static_cast<std::size_t>(begin)];
        while (end < table.rowCount() && ids[static_cast<std::size_t>(end)] == id)
            ++end;
        if (coefficientAt(table, begin) != 0.0)
            growths.emplace(id, growthOf(table, begin, end, dofMap, points, temperatures));
    }
    // The growth of each relation alone, at its dependent DOF.
    EntityPositions entityPositions(dofMap);
    for (std::size_t i = 0; i < gm.rowCount(); ++i)
    {
        if (!isRigidElement(gm.sourceOf(i)))
            continue;
        const auto element = growths.find(gm.sourceIdOf(i));
        if (element == growths.end())
            continue;
        double value = componentOf(element->second, dofMap, entityPositions, gm.mDofs()[i]);
        for (const ConstraintTerm& term : gm.relationTerms(i))
            value -= term.coefficient * componentOf(element->second, dofMap, entityPositions, term.dof);
        growthG[static_cast<std::size_t>(gm.mDofs()[i])] += value;
    }
    // The relations of the formulation take the growth their terms stand for: that of the relations of the model alone.
    if (formulation != nullptr && !formulation->empty())
    {
        std::vector<double> ofModel(growthG.begin(), growthG.end());
        carryThroughChains(gm, ofModel, false);
        for (std::size_t i = 0; i < formulation->rowCount(); ++i)
            for (const ConstraintTerm& term : formulation->growthTerms(i))
                growthG[static_cast<std::size_t>(formulation->dependentDof(i))] +=
                    term.coefficient * ofModel[static_cast<std::size_t>(term.dof)];
    }
    carryThroughChains(gm, growthG, true);
}

} // namespace oos::assembly
