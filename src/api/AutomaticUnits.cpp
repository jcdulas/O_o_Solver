#include "oos/api/AutomaticUnits.hpp"

#include "KeptPlanner.hpp"
#include "RunMemory.hpp"
#include "oos/base/arrow/TablePackage.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/platform/MemoryInfo.hpp"
#include "oos/input/contract/GroupContracts.hpp"
#include "oos/reduction/units/DissectionUnits.hpp"
#include "oos/reduction/units/Regrouping.hpp"
#include "oos/solutions/common/CondensationPlanner.hpp"
#include "oos/solutions/common/GlueLayerScope.hpp"
#include "oos/solutions/common/MaterialTemperatures.hpp"

#include <algorithm>
#include <array>
#include <string>
#include <utility>

namespace oos::api
{

namespace
{

// The share of the memory of the run that a wave of one automatic unit per thread may take (automaticUnitBytes).
constexpr std::uint64_t AUTOMATIC_UNIT_MEMORY_DIVISOR = 4;
// The smallest default bound: below it the units are so many that the interface problem holds most of the model.
constexpr std::uint64_t MIN_AUTOMATIC_UNIT_BYTES = std::uint64_t{16} << 20;

// The tables of O_o_Model the automatic units read: the components and their elements (the elements to place).
constexpr std::array<input::TableRole, 2> UNIT_TABLES{input::TableRole::Components,
                                                      input::TableRole::ComponentElements};

std::uint64_t memoryOf(const AutomaticUnitSettings& settings)
{
    if (settings.memoryBytes > 0)
        return settings.memoryBytes;
    const std::uint64_t available = availableRunBytes();
    return available > 0 ? available : base::MemoryBudget::UNLIMITED;
}

// The analysis the planner of the units reads the model for: a trim when the model has an aerodynamic model (a static
// analysis refuses its cards), a static analysis otherwise.
solutions::AnalysisKind unitAnalysisOf(const input::ModelSnapshot& snapshot)
{
    return snapshot.hasTable(input::TableRole::AeroPanels) ? solutions::AnalysisKind::StaticAeroelastic
                                                           : solutions::AnalysisKind::Statics;
}

} // namespace

std::uint64_t automaticUnitBytes(std::uint64_t memoryBytes, std::size_t threads) noexcept
{
    const std::uint64_t count = std::max<std::uint64_t>(1, threads);
    return std::max(MIN_AUTOMATIC_UNIT_BYTES, memoryBytes / AUTOMATIC_UNIT_MEMORY_DIVISOR / count);
}

namespace
{

// The planner of a model with temperature-dependent materials, with the snapshot it reads: the units come from the
// structure of the stiffness, whatever the temperature. An analysis, which runs on another snapshot, does not take it.
struct PlannerOfOwnSnapshot
{
    PlannerOfOwnSnapshot(input::ModelSnapshot own, std::uint64_t memoryBytes, std::shared_ptr<base::ThreadPool> pool,
                         solutions::AnalysisKind analysis)
        : snapshot(std::move(own)), kept(snapshot, memoryBytes, std::move(pool), analysis)
    {
    }
    input::ModelSnapshot snapshot;
    KeptPlanner kept;
};

std::shared_ptr<const KeptPlanner> makePlanner(const input::ModelSnapshot& snapshot, std::uint64_t memoryBytes,
                                               std::shared_ptr<base::ThreadPool> pool)
{
    const solutions::AnalysisKind analysis = unitAnalysisOf(snapshot);
    if (std::optional<input::ModelSnapshot> marked = solutions::withMaterialsOfCards(snapshot))
    {
        const auto holder =
            std::make_shared<const PlannerOfOwnSnapshot>(std::move(*marked), memoryBytes, std::move(pool), analysis);
        return {holder, &holder->kept};
    }
    return std::make_shared<const KeptPlanner>(snapshot, memoryBytes, std::move(pool), analysis);
}

} // namespace

AutomaticUnits::AutomaticUnits(const input::ModelSnapshot& snapshot, const AutomaticUnitSettings& settings)
{
    for (const input::TableRole role : UNIT_TABLES)
        if (!snapshot.hasTable(role))
            throw base::SolverError(base::concatenate(
                {"expected the component tables of the model for its automatic units, found no '",
                 input::tableName(role), "'; read the model with its component tables"}));
    solutions::refuseGlueLayerOn(snapshot, "automatic units of condensation");
    std::shared_ptr<base::ThreadPool> pool = acquireThreadPool(settings.threads);
    const std::uint64_t memoryBytes = memoryOf(settings);
    const std::size_t threadCount = pool ? pool->threadCount() : 1;
    reduction::DissectionRequest request;
    request.maxUnitBytes =
        settings.maxUnitBytes > 0 ? settings.maxUnitBytes : automaticUnitBytes(memoryBytes, threadCount);
    // The solver's own bound follows the threads too (automaticUnitBytes).
    if (settings.maxUnitBytes == 0 && threadCount > 1)
    {
        request.preferredUnitCount = AUTOMATIC_UNITS_PER_THREAD * static_cast<std::int64_t>(threadCount);
        request.minUnitBytes = MIN_AUTOMATIC_UNIT_BYTES;
    }
    m_summary.maxUnitBytes = request.maxUnitBytes;

    // The planner is kept for the first analysis of the model of its kind (KeptPlanner): its analysis model is the
    // costly part of the making of the units.
    const std::shared_ptr<const KeptPlanner> kept = makePlanner(snapshot, memoryBytes, std::move(pool));
    m_planner = kept;
    const solutions::CondensationPlanner& planner = kept->planner;
    const reduction::UnitSet components = reduction::UnitSet::fromComponents(snapshot.units());
    const reduction::DissectionUnits dissection = planner.dissect(components, request);
    // What the dissection reserved is given back with it; the planner keeps its own arrays.
    if (dissection.units().empty())
        throw base::SolverError(base::concatenate(
            {"expected units of at most ", std::to_string(m_summary.maxUnitBytes),
             " bytes each (maxUnitBytes), found that no part of the model fits it; give a larger bound, or 0 for the "
             "solver's"}));

    std::vector<std::vector<base::EntityId>> lists; // one per unit: bounded by the elements of the model
    lists.reserve(dissection.units().size());
    for (const reduction::DissectionUnit& unit : dissection.units())
    {
        lists.push_back(unit.elementIds);
        m_summary.largestUnitBytes = std::max(m_summary.largestUnitBytes, unit.recoveryBytes);
    }
    m_summary.maxUnitBytes = dissection.unitBytes();
    m_summary.unitCount = static_cast<std::int64_t>(lists.size());
    m_summary.dofCount = dissection.dofCount();
    m_summary.interfaceDofs = dissection.interface().dofCount;

    m_regrouping = std::make_unique<const reduction::Regrouping>(
        components, std::span<const std::vector<std::int64_t>>{}, lists);
    for (const reduction::GroupDefinition& group : m_regrouping->groups())
        m_groups.push_back({group.groupId, {group.elementIds.begin(), group.elementIds.end()}});
    std::sort(m_groups.begin(), m_groups.end(),
              [](const UnitGroup& a, const UnitGroup& b) { return a.id < b.id; });
}

AutomaticUnits::~AutomaticUnits() = default;

ModelUnits::ModelUnits(reduction::UnitSet units, const AutomaticUnitSummary& summary,
                       std::shared_ptr<const KeptPlanner> planner)
    : m_units(std::move(units)), m_summary(summary), m_planner(std::move(planner))
{
}

ModelUnits::~ModelUnits() = default;

std::shared_ptr<const KeptPlanner> ModelUnits::takePlanner() const
{
    const std::lock_guard lock(m_mutex);
    return std::exchange(m_planner, nullptr);
}

std::shared_ptr<const ModelUnits> AutomaticUnits::unitsFrom(UnitGroupTables tables) const
{
    const base::ContractReader elements =
        input::readGroupTable(input::GroupTable::Elements, std::move(tables.elements));
    const base::ContractReader nodes = input::readGroupTable(input::GroupTable::Nodes, std::move(tables.nodes));
    const base::ContractReader boundaries =
        input::readGroupTable(input::GroupTable::Boundaries, std::move(tables.boundaries));
    const base::ContractReader summary = input::readGroupTable(input::GroupTable::Summary, std::move(tables.summary));
    return std::make_shared<const ModelUnits>(
        m_regrouping->apply(reduction::GroupTables{elements, nodes, boundaries, summary}), m_summary, m_planner);
}

std::shared_ptr<const ModelUnits> AutomaticUnits::unitsFromPackages(std::vector<std::uint8_t> elements,
                                                                    std::vector<std::uint8_t> nodes,
                                                                    std::vector<std::uint8_t> boundaries,
                                                                    std::vector<std::uint8_t> summary) const
{
    return unitsFrom({base::importTablePackage(std::move(elements)), base::importTablePackage(std::move(nodes)),
                      base::importTablePackage(std::move(boundaries)), base::importTablePackage(std::move(summary))});
}

} // namespace oos::api
