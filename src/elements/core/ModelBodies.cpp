#include "oos/elements/core/ModelBodies.hpp"

#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <optional>
#include <string_view>

namespace oos::elements
{

namespace
{

// The columns that name the grid points of the cards without a "nodes" column.
constexpr std::array<std::string_view, 6> POINT_COLUMNS{"nodeA", "nodeB", "node1", "node2", "node", "spotNode"};
// The cards that join scalar points only.
constexpr std::array<std::string_view, 4> SCALAR_POINT_CARDS{"SpringScalarProperty", "SpringScalarInline",
                                                             "DamperScalarProperty", "DamperScalarInline"};
// The cards without stiffness: they join nothing.
constexpr std::array<std::string_view, 6> MASS_CARDS{"PointMassMatrix", "PointMassInertia",   "MassDofProperty",
                                                     "MassDofInline",   "MassScalarProperty", "MassScalarInline"};
// The cards of the rigid elements begin so: rigidElementsTable gives their grid points.
constexpr std::string_view RIGID_CARD_PREFIX = "Rigid";
// The cards whose ties depend on where they pierce the shells.
constexpr std::array<std::string_view, 2> PIERCING_CARDS{"Fastener", "Weld"};
// The scalar springs between components of grid points, with their component columns.
constexpr std::array<std::string_view, 2> COMPONENT_SPRING_CARDS{"SpringDofProperty", "SpringDofInline"};
// The springs with a place of their own, rigid motions included, but grounded when their second end is blank.
constexpr std::array<std::string_view, 2> BUSH_CARDS{"Bushing", "Bushing1D"};
// Two coordinates are the same within this share of their size (written with the same digits).
constexpr double SAME_PLACE = 1.0e-12;

template <std::size_t N>
bool isOneOf(std::string_view card, const std::array<std::string_view, N>& cards)
{
    return std::find(cards.begin(), cards.end(), card) != cards.end();
}

// Disjoint sets of grid points.
class JoinedGrids
{
public:
    explicit JoinedGrids(std::size_t count) : m_parent(count), m_isJoined(count, 0)
    {
        std::iota(m_parent.begin(), m_parent.end(), 0);
    }
    std::int32_t rootOf(std::int32_t grid)
    {
        while (m_parent[static_cast<std::size_t>(grid)] != grid)
        {
            std::int32_t& parent = m_parent[static_cast<std::size_t>(grid)];
            parent = m_parent[static_cast<std::size_t>(parent)];
            grid = parent;
        }
        return grid;
    }
    void join(std::int32_t a, std::int32_t b)
    {
        m_isJoined[static_cast<std::size_t>(a)] = 1;
        m_isJoined[static_cast<std::size_t>(b)] = 1;
        a = rootOf(a);
        b = rootOf(b);
        m_parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
    }
    [[nodiscard]] bool isJoined(std::int32_t grid) const { return m_isJoined[static_cast<std::size_t>(grid)] != 0; }

private:
    std::vector<std::int32_t> m_parent;
    std::vector<std::uint8_t> m_isJoined;
};

} // namespace

const ModelBodies& ModelBodies::of(const SnapshotIndex& index)
{
    return index.computedOnce<ModelBodies>([&] { return ModelBodies(index); });
}

ModelBodies::ModelBodies(const SnapshotIndex& index)
{
    const input::ModelSnapshot& snapshot = index.snapshot();
    const auto gridCount = static_cast<std::size_t>(snapshot.nodes().rowCount());
    JoinedGrids grids(gridCount);
    std::vector<std::int32_t> opened; // the grid points something else than a support holds
    bool isEachClosed = true;
    bool joinsEachBody = false;
    const auto gridOf = [&](std::int32_t id) { return index.points().findGrid(id); };
    const std::span<const std::int32_t> frames = snapshot.nodes().displacementFrameIds();
    const base::FixedListView<double> positions = snapshot.nodes().positionsInBasic();
    const auto areAtOnePlace = [&](std::int32_t a, std::int32_t b)
    {
        for (std::size_t c = 0; c < 3; ++c)
            if (std::fabs(positions[a][c] - positions[b][c]) > SAME_PLACE * std::fabs(positions[a][c]))
                return false;
        return true;
    };
    // Joins the grid points of one element or relation, given one after the other.
    constexpr std::int32_t NO_GRID = -1;
    std::int32_t first = NO_GRID;
    const auto joinNext = [&](std::int32_t id)
    {
        const std::optional<std::int32_t> grid = gridOf(id);
        if (!grid)
            return;
        if (first == NO_GRID)
            first = *grid;
        grids.join(first, *grid);
    };

    for (const input::ElementBatch& batch : snapshot.elementBatches())
    {
        const std::string_view card = batch.card();
        if (batch.rowCount() == 0 || isOneOf(card, MASS_CARDS) || isOneOf(card, SCALAR_POINT_CARDS) ||
            card.starts_with(RIGID_CARD_PREFIX))
            continue;
        if (isOneOf(card, PIERCING_CARDS))
        {
            joinsEachBody = true;
            continue;
        }
        if (batch.hasNodes())
        {
            const input::ConnectivityView nodes = batch.nodes();
            for (std::int64_t row = 0; row < nodes.size(); ++row)
            {
                first = NO_GRID;
                for (const std::int32_t id : nodes[row])
                    joinNext(id);
            }
            continue;
        }
        const base::ContractReader& reader = batch.reader();
        std::vector<std::span<const std::int32_t>> ends; // at most POINT_COLUMNS
        for (const std::string_view column : POINT_COLUMNS)
            if (reader.hasColumn(std::string(column)))
                ends.push_back(reader.values<std::int32_t>(std::string(column), base::NullPolicy::Allow));
        if (ends.empty())
        {
            isEachClosed = false;
            continue;
        }
        const bool isSpring = isOneOf(card, COMPONENT_SPRING_CARDS);
        const bool isBush = isOneOf(card, BUSH_CARDS);
        std::span<const std::int32_t> components1;
        std::span<const std::int32_t> components2;
        const bool hasComponents = isSpring && reader.hasColumn("components1") && reader.hasColumn("components2");
        if (hasComponents)
        {
            components1 = reader.values<std::int32_t>("components1", base::NullPolicy::Allow);
            components2 = reader.values<std::int32_t>("components2", base::NullPolicy::Allow);
        }
        for (std::int64_t row = 0; row < batch.rowCount(); ++row)
        {
            const auto r = static_cast<std::size_t>(row);
            first = NO_GRID;
            std::int32_t gridEnds = 0;
            for (const std::span<const std::int32_t>& end : ends)
            {
                joinNext(end[r]);
                gridEnds += gridOf(end[r]) ? 1 : 0;
            }
            if (first == NO_GRID || (!isSpring && !isBush))
                continue;
            bool isFree = gridEnds == 2;
            if (isFree && isSpring)
            {
                // The same component at one place: the spring sees no rigid motion.
                const std::int32_t a = *gridOf(ends[0][r]);
                const std::int32_t b = *gridOf(ends[1][r]);
                isFree = hasComponents && components1[r] == components2[r] && areAtOnePlace(a, b) &&
                         frames[static_cast<std::size_t>(a)] == frames[static_cast<std::size_t>(b)];
            }
            if (!isFree)
                opened.push_back(first);
        }
    }
    if (snapshot.hasTable(input::TableRole::RigidElements))
    {
        // One row per grid point of an element, the rows of an element together.
        const std::span<const std::int32_t> ids = snapshot.rigidElements().ids();
        const std::span<const std::int32_t> nodeIds = snapshot.rigidElements().nodeIds();
        for (std::size_t row = 0; row < ids.size(); ++row)
        {
            if (row == 0 || ids[row] != ids[row - 1])
                first = NO_GRID;
            joinNext(nodeIds[row]);
        }
    }
    if (snapshot.hasTable(input::TableRole::Mpc))
    {
        // Every grid point of the equations of any set: their bodies are joined, and open.
        first = NO_GRID;
        for (const std::int32_t id : snapshot.constraints().mpcNodeIds())
            joinNext(id);
        if (first != NO_GRID)
            opened.push_back(first);
    }
    joinsEachBody = joinsEachBody || snapshot.hasTable(input::TableRole::ContactPairs);
    if ((snapshot.hasTable(input::TableRole::Supports) && snapshot.supports().rowCount() > 0) ||
        (snapshot.hasTable(input::TableRole::TrimCases) &&
         snapshot.aeroTable(input::TableRole::TrimCases).rowCount() > 0))
        isEachClosed = false;

    m_bodyOfGrid.assign(gridCount, NO_BODY);
    std::vector<std::int32_t> bodyOfRoot(gridCount, NO_BODY);
    for (std::size_t grid = 0; grid < gridCount; ++grid)
    {
        const auto g = static_cast<std::int32_t>(grid);
        if (!grids.isJoined(g))
            continue;
        std::int32_t& body = bodyOfRoot[joinsEachBody ? 0 : static_cast<std::size_t>(grids.rootOf(g))];
        if (body == NO_BODY)
        {
            body = count();
            m_isClosed.push_back(isEachClosed ? 1 : 0);
        }
        m_bodyOfGrid[grid] = body;
    }
    for (const std::int32_t grid : opened)
        m_isClosed[static_cast<std::size_t>(m_bodyOfGrid[static_cast<std::size_t>(grid)])] = 0;
}

} // namespace oos::elements
