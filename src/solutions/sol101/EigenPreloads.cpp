#include "oos/solutions/sol101/EigenPreloads.hpp"

#include "oos/base/arrow/ContractReader.hpp"
#include "oos/base/errors/ErrorMessage.hpp"

#include <stdexcept>
#include <string>
#include <utility>

namespace oos::solutions
{

namespace
{

// The columns of subcasesTable.
constexpr const char* LOAD_COLUMN = "staticSubcaseSelection";
constexpr const char* CONSTANT_COLUMN = "preloadSubcaseSelection";

std::optional<base::EntityId> selectedSubcase(const base::ContractReader& reader, std::int64_t row, const char* column)
{
    if (!reader.hasColumn(column) || !reader.validity(column).isValid(row))
        return std::nullopt;
    return reader.values<std::int32_t>(column, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
}

} // namespace

PreloadSelection preloadSelectionOf(const input::ModelSnapshot& snapshot, base::EntityId tableId)
{
    PreloadSelection selection;
    if (!snapshot.hasTable(input::TableRole::Subcases))
        return selection;
    const input::SubcaseTable& table = snapshot.subcases();
    const std::int64_t row = table.findRow(tableId);
    if (row < 0)
        return selection;
    selection.load = selectedSubcase(table.reader(), row, LOAD_COLUMN);
    selection.constant = selectedSubcase(table.reader(), row, CONSTANT_COLUMN);
    return selection;
}

std::vector<base::EntityId> prestressSubcasesOf(const input::ModelSnapshot& snapshot,
                                                std::span<const base::EntityId> subcases)
{
    std::vector<base::EntityId> labels; // bounded by the subcases
    base::DiagnosticSink ignored;
    const std::vector<base::EntityId> asked(subcases.begin(), subcases.end());
    for (const StaticSubcase& subcase : staticSubcasesOf(snapshot, asked, ignored))
    {
        const PreloadSelection selection = preloadSelectionOf(snapshot, subcase.tableId);
        const std::optional<base::EntityId> label = selection.constant ? selection.constant : selection.load;
        if (label && std::find(labels.begin(), labels.end(), *label) == labels.end())
            labels.push_back(*label);
    }
    return labels;
}

std::optional<std::size_t> findPreloadSubcase(std::span<const StaticSubcase> deck, base::EntityId label,
                                              base::EntityId eigenSubcase, base::DiagnosticSink& sink)
{
    for (std::size_t d = 0; d < deck.size(); ++d)
        if (deck[d].label == label && !deck[d].isCombination)
            return d;
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Error;
    diagnostic.code = "unknown-static-subcase";
    diagnostic.card = "SubcaseStart";
    diagnostic.id = eigenSubcase;
    diagnostic.message = base::concatenate(
        {"StaticSubcaseSelection = ", std::to_string(label), " names no static subcase of the deck; correct it"});
    sink.report(std::move(diagnostic));
    return std::nullopt;
}

SolvedPreload::SolvedPreload(const input::ModelSnapshot& snapshot, const AnalysisModel& model,
                             const StaticSubcase& subcase, const StaticResults& solved, base::MemoryBudget& budget,
                             base::DiagnosticSink& sink)
    : m_strains(initialStrainsOf(snapshot, model.index().points(), subcase, budget, sink)),
      m_loads(snapshot, model.elementSet(), model.dofMap(), model.params(), subcase, budget, sink)
{
    const auto kept = std::find_if(solved.keptDisplacements.begin(), solved.keptDisplacements.end(),
                                   [&](const KeptDisplacements& entry) { return entry.subcase == subcase.label; });
    if (kept == solved.keptDisplacements.end())
        throw std::logic_error("SolvedPreload: the static solution did not keep the displacements of the preload");
    m_displacements = kept->values.span();
    m_constraintForces = kept->constraintForces.span();
}

std::vector<std::int64_t> condensedUnitsOf(const reduction::CondensationPlan& plan)
{
    std::vector<std::int64_t> units; // bounded by the units of the plan
    for (const reduction::UnitPlan& unit : plan.units())
        if (unit.decision == reduction::UnitDecision::Condensed)
            units.push_back(unit.unitId);
    return units;
}

void keepDisplacementsOf(base::EntityId subcase, StaticOptions& statics)
{
    std::vector<base::EntityId>& kept = statics.keptDisplacements;
    if (std::find(kept.begin(), kept.end(), subcase) == kept.end())
        kept.push_back(subcase);
}

} // namespace oos::solutions
