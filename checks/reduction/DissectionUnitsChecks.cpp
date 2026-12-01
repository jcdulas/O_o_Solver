// The checks of the bound of the automatic units (reduction::DissectionUnits) on the node graph of a square panel of
// quadrilaterals: a bound gives the maximal subtrees it admits, and a preferred count of units lowers the bound to
// the largest one that gives the count, within the least bound of the caller.

#include "CheckRunner.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/ordering/NodeGroupList.hpp"
#include "oos/reduction/units/DissectionUnits.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace reduction = oos::reduction;

namespace
{

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 30;
constexpr int CELLS = 48; // the panel has CELLS × CELLS quadrilaterals
constexpr std::int32_t GRID_POINT_DOFS = 6;
constexpr std::uint64_t ANY_BOUND = std::uint64_t{1} << 40; // above the recovery of the whole panel
constexpr std::uint64_t SMALL_BOUND = 1024;                 // below the recovery of every unit the checks ask
constexpr std::int64_t PREFERRED_UNITS = 8;

// The node graph of the panel with what the dissection reads of it.
class Panel
{
public:
    explicit Panel(oos::base::MemoryBudget& budget)
    {
        for (int j = 0; j <= CELLS; ++j)
            for (int i = 0; i <= CELLS; ++i)
            {
                m_positions.push_back({static_cast<double>(i), static_cast<double>(j), 0.0});
                m_dofs.push_back(GRID_POINT_DOFS);
            }
        const auto grid = [](int i, int j) { return static_cast<std::int32_t>(i + j * (CELLS + 1)); };
        m_firsts.push_back(0);
        for (int j = 0; j < CELLS; ++j)
            for (int i = 0; i < CELLS; ++i)
            {
                for (const std::int32_t node : {grid(i, j), grid(i + 1, j), grid(i + 1, j + 1), grid(i, j + 1)})
                    m_nodes.push_back(node);
                m_firsts.push_back(static_cast<std::int64_t>(m_nodes.size()));
                m_elementIds.push_back(static_cast<std::int32_t>(m_elementIds.size()) + 1);
            }
        const oos::linalg::NodeGroupList elements{m_firsts, m_nodes};
        m_graph = oos::linalg::NodeGraph(static_cast<std::int32_t>(m_positions.size()),
                                         std::span<const oos::linalg::NodeGroupList>(&elements, 1), budget);
    }

    [[nodiscard]] std::size_t elementCount() const { return m_elementIds.size(); }

    [[nodiscard]] reduction::DissectionUnits units(const reduction::DissectionRequest& request,
                                                   oos::base::MemoryBudget& budget) const
    {
        reduction::DissectionInputs inputs;
        inputs.graph = &m_graph;
        inputs.dofCounts = m_dofs;
        inputs.positions = m_positions;
        inputs.elementNodes = oos::linalg::NodeGroupList{m_firsts, m_nodes};
        inputs.elementIds = m_elementIds;
        inputs.placedElements = m_elementIds; // increasing: sorted
        return reduction::DissectionUnits(inputs, request, budget);
    }

private:
    std::vector<oos::base::Vec3> m_positions;
    std::vector<std::int32_t> m_dofs;
    std::vector<std::int64_t> m_firsts;
    std::vector<std::int32_t> m_nodes;
    std::vector<std::int32_t> m_elementIds;
    oos::linalg::NodeGraph m_graph;
};

std::size_t placedElementsOf(const reduction::DissectionUnits& dissection)
{
    std::size_t placed = 0;
    for (const reduction::DissectionUnit& unit : dissection.units())
        placed += unit.elementIds.size();
    return placed;
}

} // namespace

CHECK_CASE("dissection units: a bound above the model gives one unit, and keeps the bound")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const Panel panel(budget);
    const reduction::DissectionUnits whole = panel.units({ANY_BOUND, 0, 0}, budget);
    runner.expect(whole.units().size() == 1, "one unit: " + std::to_string(whole.units().size()));
    runner.expect(whole.unitBytes() == ANY_BOUND, "the bound of the caller");
    runner.expect(placedElementsOf(whole) == panel.elementCount(), "every element placed");
}

CHECK_CASE("dissection units: a preferred count lowers the bound to one that gives it")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const Panel panel(budget);
    const std::uint64_t wholeBytes = panel.units({ANY_BOUND, 0, 0}, budget).units().front().recoveryBytes;
    const reduction::DissectionUnits preferred = panel.units({ANY_BOUND, PREFERRED_UNITS, SMALL_BOUND}, budget);
    const auto count = static_cast<std::int64_t>(preferred.units().size());
    runner.expect(count >= PREFERRED_UNITS, "at least the count preferred: " + std::to_string(count));
    runner.expect(preferred.unitBytes() < wholeBytes && preferred.unitBytes() >= SMALL_BOUND,
                  "a bound below the model and within the least bound: " + std::to_string(preferred.unitBytes()));
    bool isWithinBound = true;
    for (const reduction::DissectionUnit& unit : preferred.units())
        isWithinBound = isWithinBound && unit.recoveryBytes <= preferred.unitBytes();
    runner.expect(isWithinBound, "every unit within the bound taken");
    runner.expect(placedElementsOf(preferred) == panel.elementCount() && preferred.unplacedElementCount() == 0,
                  "every element placed");

    // the units are those of the bound taken, given by a caller
    const reduction::DissectionUnits given = panel.units({preferred.unitBytes(), 0, 0}, budget);
    bool isSame = given.units().size() == preferred.units().size();
    for (std::size_t k = 0; isSame && k < given.units().size(); ++k)
        isSame = given.units()[k].elementIds == preferred.units()[k].elementIds;
    runner.expect(isSame, "the units of the bound taken");

    // the bound taken is the largest of its sequence: the one before it (a fifth more) gives fewer units
    const std::uint64_t before = preferred.unitBytes() / 5 * 6 + 6;
    const auto countBefore = static_cast<std::int64_t>(panel.units({before, 0, 0}, budget).units().size());
    runner.expect(countBefore < PREFERRED_UNITS, "the bound before gives fewer units: " + std::to_string(countBefore));
}

CHECK_CASE("dissection units: the bound of the caller is kept where it gives the count, or where no bound does")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const Panel panel(budget);
    const reduction::DissectionUnits preferred = panel.units({ANY_BOUND, PREFERRED_UNITS, SMALL_BOUND}, budget);

    // a bound that already gives the count is not lowered
    const std::uint64_t enough = preferred.unitBytes();
    const reduction::DissectionUnits kept = panel.units({enough, PREFERRED_UNITS / 2, SMALL_BOUND}, budget);
    runner.expect(kept.unitBytes() == enough && kept.units().size() == preferred.units().size(),
                  "a bound that gives the count is kept");

    // a least bound above every bound that gives the count: the model is too small for it, one unit
    const std::uint64_t wholeBytes = panel.units({ANY_BOUND, 0, 0}, budget).units().front().recoveryBytes;
    const reduction::DissectionUnits small = panel.units({ANY_BOUND, PREFERRED_UNITS, wholeBytes}, budget);
    runner.expect(small.units().size() == 1 && small.unitBytes() == ANY_BOUND,
                  "a model too small for the count keeps the bound of the caller");

    // a caller's bound below the model leaves out the bounds above it
    const std::uint64_t half = wholeBytes / 2;
    const reduction::DissectionUnits below = panel.units({half, PREFERRED_UNITS, SMALL_BOUND}, budget);
    runner.expect(below.unitBytes() <= half && static_cast<std::int64_t>(below.units().size()) >= PREFERRED_UNITS,
                  "the bound taken is below the caller's");
}
