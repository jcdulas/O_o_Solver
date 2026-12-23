#include "CondensationPlanning.hpp"

#include "KeptPlanner.hpp"
#include "oos/assembly/assemble/ParamLookup.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/MemoryBudgetError.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/reduction/units/UnitSet.hpp"
#include "oos/solutions/common/CondensationPlanner.hpp"
#include "oos/solutions/common/FullPathMemory.hpp"
#include "oos/solutions/common/GlueLayerScope.hpp"
#include "oos/solutions/common/PathChoice.hpp"
#include "oos/solutions/common/PathCosts.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <stdexcept>

namespace oos::api
{

namespace
{

// PARAM InertiaRelief = −2: the supports of the inertia relief chosen by the solver, which the condensed path refuses.
constexpr std::int32_t AUTOMATIC_INERTIA_RELIEF = -2;

// The tables of O_o_Model a condensation plan reads: the components with their elements, the points of each
// component and the connections between them.
constexpr std::array<input::TableRole, 4> CONDENSATION_TABLES{
    input::TableRole::Components, input::TableRole::ComponentElements, input::TableRole::ConnectionNodes,
    input::TableRole::ConnectionClusters};

solutions::PathAnalysis pathAnalysisOf(solutions::AnalysisKind analysis)
{
    switch (analysis)
    {
    case solutions::AnalysisKind::Modes:
        return solutions::PathAnalysis::Modes;
    case solutions::AnalysisKind::Buckling:
        return solutions::PathAnalysis::Buckling;
    case solutions::AnalysisKind::StaticAeroelastic:
        return solutions::PathAnalysis::Trim;
    default:
        return solutions::PathAnalysis::Statics;
    }
}

// The eigenvalue solver of the settings, as the solutions name it.
solutions::EigenSolver eigenSolverOf(const AnalysisSettings& settings)
{
    switch (settings.eigenSolver.solver)
    {
    case EigenSolver::Substructuring:
        return solutions::EigenSolver::Substructuring;
    case EigenSolver::OutOfCore:
        return solutions::EigenSolver::OutOfCore;
    case EigenSolver::Lanczos:
        break;
    }
    return solutions::EigenSolver::Lanczos;
}

// Whether the costs of both paths decide the path of the analysis (solutions::choosePath): a static analysis that
// is not a design point of an optimisation.
bool isChosenByCost(solutions::AnalysisKind analysis, bool isOptimisation)
{
    return analysis == solutions::AnalysisKind::Statics && !isOptimisation;
}

// The smallest budget of the full path of a static run, as estimateRun gives it (solutions::estimateFullPathMemory
// on the plan's estimate of the factorisation of the whole model), for the choice of the path; nothing when the
// budget does not hold what the estimate reads of the loads (the size of the model then decides).
std::optional<std::uint64_t> fullPathBytesOf(const input::ModelSnapshot& snapshot,
                                             const solutions::CondensationPlanner& planner,
                                             const reduction::CondensationPlan& plan, const AnalysisSettings& settings,
                                             std::uint64_t modelBytes, base::MemoryBudget& budget,
                                             const base::ThreadPool* pool)
{
    const solutions::FullPathRequest request = fullPathRequestOf(
        solutions::AnalysisKind::Statics, settings, pool != nullptr ? pool->threadCount() : 1, modelBytes);
    try
    {
        return solutions::estimateFullPathMemory(snapshot, planner, plan.fullPathEstimate(), request, budget)
            .memoryBytes;
    }
    catch (const std::invalid_argument& error)
    {
        // A subcase the Case Control does not have: a problem of the settings.
        throw base::SolverError(error.what());
    }
    catch (const base::MemoryBudgetError&)
    {
        return std::nullopt;
    }
}

// The path the solver takes when it is left the choice (solutions::choosePath), from the plan of every unit: the
// sizes and the estimated costs of both paths (solutions::estimatePathCosts; a static analysis reads the costs, with
// the units its output requests recover and `fullMemoryBytes`, the smallest budget of its full path; the other
// analyses read the size of the model and of its factor).
solutions::PathChoice chosenPathOf(const input::ModelSnapshot& snapshot, solutions::AnalysisKind analysis,
                                   const AnalysisSettings& settings, const reduction::CondensationPlan& plan,
                                   const base::MemoryBudget& budget, bool isOptimisation,
                                   std::optional<std::uint64_t> fullMemoryBytes)
{
    // The problems of the subcases and of their requests are those the run reports: not kept here.
    base::DiagnosticSink scratch;
    std::vector<output::OutputPlan> outputs; // one per subcase: bounded by the subcases
    if (analysis == solutions::AnalysisKind::Statics)
        for (const solutions::StaticSubcase& subcase :
             solutions::staticSubcasesOf(snapshot, settings.subcases, scratch))
            outputs.push_back(
                output::OutputPlan::forSubcase(snapshot, subcase.tableId, scratch, settings.cornerResults));
    const solutions::PathCostEstimate costs = solutions::estimatePathCosts(plan, outputs);
    solutions::PathChoiceInputs inputs;
    inputs.analysis = isOptimisation ? solutions::PathAnalysis::Optimisation : pathAnalysisOf(analysis);
    inputs.dofCount = costs.dofCount;
    inputs.fullFactorBytes = costs.fullFactorBytes;
    inputs.budgetBytes = std::max<std::uint64_t>(1, budget.available());
    const input::ParamTable* params = snapshot.hasTable(input::TableRole::Params) ? &snapshot.params() : nullptr;
    inputs.hasAutomaticInertiaRelief =
        assembly::findIntegerParam(params, "InertiaRelief", std::nullopt, scratch) == AUTOMATIC_INERTIA_RELIEF;
    if (isChosenByCost(analysis, isOptimisation) && fullMemoryBytes)
    {
        inputs.fullCost = costs.full;
        inputs.fullCost->memoryBytes = fullMemoryBytes;
        inputs.condensedCost = costs.condensed;
    }
    return solutions::choosePath(inputs);
}

} // namespace

solutions::FullPathRequest fullPathRequestOf(solutions::AnalysisKind analysis, const AnalysisSettings& settings,
                                             std::size_t threadCount, std::uint64_t modelBytes)
{
    solutions::FullPathRequest request;
    request.analysis = analysis;
    request.subcases = settings.subcases;
    request.cornerResults = settings.cornerResults;
    request.envelopes = settings.envelopes;
    request.keepsCaseTables = settings.keepsCaseTables;
    request.eigenSolver = eigenSolverOf(settings);
    request.threadCount = threadCount;
    request.modelBytes = modelBytes;
    return request;
}

// The condensation of the settings for `analysis`, planned on the snapshot (an analysis model of its own, released
// once the plan is made: the plan borrows nothing); no plan for the full path. Normal modes and buckling reduce their
// units by Craig-Bampton; `retained` are points the analysis keeps on the boundaries of their units beside the
// settings' (the structural points of the splines of a trim). With CondensedUnits::Automatic the solver chooses the
// path on the plan of every unit. Its diagnostics go to `diagnostics`; the index of the snapshot its model made to
// `index`, for the analysis to take (StaticOptions::snapshotIndex).
PlannedCondensation condensationPlanOf(const input::ModelSnapshot& snapshot, solutions::AnalysisKind analysis,
                                       const AnalysisSettings& analysisSettings,
                                       std::span<const base::EntityId> retained, base::MemoryBudget& budget,
                                       base::ThreadPool* pool, std::vector<base::Diagnostic>& diagnostics,
                                       std::shared_ptr<const elements::SnapshotIndex>& index,
                                       std::shared_ptr<const KeptPlanner> kept, bool isOptimisation)
{
    const CondensationSettings& settings = analysisSettings.condensation;
    PlannedCondensation planned;
    // The interface layer of a glued contact runs on the full path: the path left to the solver is that one, and a
    // condensation asked for is refused.
    if (settings.units == CondensedUnits::Automatic && solutions::hasGlueLayer(snapshot))
        return planned;
    if (settings.units != CondensedUnits::None)
        solutions::refuseGlueLayerOn(snapshot, "the condensed path");
    reduction::PlanRequest request;
    switch (settings.units)
    {
    case CondensedUnits::None:
        return planned;
    case CondensedUnits::Automatic:
        // The plan the choice is made on, and the plan of the condensed path when it is taken: that of Recommended.
        request.mode = reduction::CondenseMode::All;
        request.keepsFullWhereRecommended = true;
        planned.isPathChosen = true;
        break;
    case CondensedUnits::All:
        request.mode = reduction::CondenseMode::All;
        break;
    case CondensedUnits::Recommended:
        request.mode = reduction::CondenseMode::All;
        request.keepsFullWhereRecommended = true;
        break;
    case CondensedUnits::Listed:
        request.mode = reduction::CondenseMode::Listed;
        request.condensedUnits = settings.condensedUnits;
        break;
    }
    for (const input::TableRole role : CONDENSATION_TABLES)
        if (!snapshot.hasTable(role))
            throw base::SolverError(base::concatenate(
                {"expected the component tables of the model for a condensed analysis, found no '",
                 input::tableName(role),
                 "'; read the model with its component tables (modelFromReader(oor, deck, { condensation: true }))"}));
    if (settings.modeCount < 0)
        throw base::SolverError(base::concatenate(
            {"expected a count of fixed-interface modes of at least 0, found ", std::to_string(settings.modeCount)}));
    if (analysis == solutions::AnalysisKind::Modes || analysis == solutions::AnalysisKind::Buckling)
    {
        request.reduction = reduction::ReductionKind::CraigBampton;
        request.modeCount = settings.modeCount;
    }
    // The full path is estimated for the choice of the path alone (chosenPathOf).
    request.estimatesFullPath = planned.isPathChosen;
    request.fullUnits = settings.fullUnits;
    request.retainedNodes.assign(settings.retainedNodes.begin(), settings.retainedNodes.end());
    request.retainedNodes.insert(request.retainedNodes.end(), retained.begin(), retained.end());
    std::sort(request.retainedNodes.begin(), request.retainedNodes.end());
    request.retainedNodes.erase(std::unique(request.retainedNodes.begin(), request.retainedNodes.end()),
                                request.retainedNodes.end());
    base::DiagnosticSink sink;
    // What the budget holds that is not the model of the planner: all of it but when the planner was made in this
    // budget before the analysis (a kept planner whose budget the analysis runs in).
    const bool isPlannerInBudget = kept && kept->budget.get() == &budget;
    const std::uint64_t otherBytes = isPlannerInBudget ? 0 : budget.used();
    std::uint64_t modelBytes = 0;
    std::optional<std::uint64_t> fullMemoryBytes;
    {
        // PERFORMANCE: the first static analysis of a model plans with the planner its automatic units were made with
        // (takeKeptPlanner), where it built the analysis model of the snapshot a second time: the same plan.
        // Measured on a plate of 160 000 ShellQuad4 (964 806 DOFs, 12 threads): the planner takes 1.0 s.
        // The model of an element formulation lives in the index of the planner, which the analysis takes with what
        // it keeps of its elements, reserved in the budget of the planner: that planner serves an analysis that runs
        // in its budget alone (runAnalysis), and another analysis builds its own.
        const bool hasFormulation = kept && kept->planner.analysisModel().formulation() != nullptr;
        if (hasFormulation && kept->budget.get() != &budget)
            kept.reset();
        std::optional<solutions::CondensationPlanner> own;
        if (!kept)
            own.emplace(snapshot, budget, pool, sink, analysis);
        const solutions::CondensationPlanner& planner = kept ? kept->planner : *own;
        // What the model of the analysis holds, as the planner's own does in its budget.
        modelBytes = kept ? kept->budget->used() : budget.used() - otherBytes;
        // (the index of a kept planner without a formulation model is not taken: its lookups live in a budget that
        // ends with the planner)
        if (!kept || hasFormulation)
            index = planner.analysisModel().sharedIndex();
        // The units: the caller's (the automatic units of this snapshot), or the components of the model.
        const std::optional<reduction::UnitSet> components =
            settings.unitSet ? std::nullopt
                             : std::optional<reduction::UnitSet>(reduction::UnitSet::fromComponents(snapshot.units()));
        const reduction::UnitSet& units = settings.unitSet ? settings.unitSet->units() : *components;
        try
        {
            planned.plan = std::make_shared<const reduction::CondensationPlan>(planner.plan(units, request));
        }
        catch (const std::invalid_argument& error)
        {
            // A request naming a unit or a point the model does not have: a problem of the settings.
            throw base::SolverError(error.what());
        }
        diagnostics = kept ? kept->sink.diagnostics() : sink.diagnostics();
        // The memory of the full path, for the choice between the paths: estimated while the planner lives.
        if (planned.isPathChosen && !planned.plan->isFullPath() && isChosenByCost(analysis, isOptimisation))
            fullMemoryBytes =
                fullPathBytesOf(snapshot, planner, *planned.plan, analysisSettings, modelBytes, budget, pool);
    }
    // The planner is released before the path is chosen, as the planner made here is: the choice reads the memory
    // left for the analysis, which then no longer holds it.
    kept.reset();
    // A model of one unit and no connection is the full path whatever the plan, which its note says: nothing to choose.
    if (planned.isPathChosen && planned.plan->isFullPath())
        planned.pathChoice = base::concatenate({"the full path: ", planned.plan->note()});
    else if (planned.isPathChosen)
    {
        // The estimate of the full path counts the model, and the budget may still hold a part of it (the index of
        // the snapshot, which the analysis takes): that part is not counted twice against the memory left.
        if (fullMemoryBytes)
        {
            const std::uint64_t heldBytes = std::min(modelBytes, budget.used() - std::min(budget.used(), otherBytes));
            *fullMemoryBytes -= std::min(*fullMemoryBytes, heldBytes);
        }
        const solutions::PathChoice choice = chosenPathOf(snapshot, analysis, analysisSettings, *planned.plan, budget,
                                                          isOptimisation, fullMemoryBytes);
        planned.isFullPathChosen = choice.path == solutions::AnalysisPath::Full;
        planned.pathChoice = choice.reason;
    }
    return planned;
}

std::shared_ptr<const KeptPlanner> takeKeptPlanner(const CondensationSettings& settings,
                                                   solutions::AnalysisKind analysis,
                                                   const input::ModelSnapshot& snapshot)
{
    const bool asksCondensation = settings.units != CondensedUnits::None;
    if (!asksCondensation || !settings.unitSet ||
        (analysis != solutions::AnalysisKind::Statics && analysis != solutions::AnalysisKind::StaticAeroelastic))
        return nullptr;
    std::shared_ptr<const KeptPlanner> kept = settings.unitSet->takePlanner();
    // The planner reads the snapshot it was made from, which may be gone when the units serve another one; its model
    // is that of the analysis it was made for.
    if (kept && (!kept->isOf(snapshot) || kept->analysis != analysis))
        kept.reset();
    return kept;
}

// The diagnostics of the plan's own analysis model that the run does not report again, added to the run's.
void addPlanDiagnostics(std::vector<base::Diagnostic>& diagnostics, std::vector<base::Diagnostic>& planDiagnostics)
{
    for (base::Diagnostic& diagnostic : planDiagnostics)
    {
        const bool isReported =
            std::any_of(diagnostics.begin(), diagnostics.end(), [&](const base::Diagnostic& other)
                        { return other.code == diagnostic.code && other.message == diagnostic.message; });
        if (!isReported)
            diagnostics.push_back(std::move(diagnostic));
    }
}

// What the plan decided, for the caller; with the full path chosen by the solver, every unit is kept full.
CondensationSummary summaryOf(const PlannedCondensation& planned)
{
    const reduction::CondensationPlan& plan = *planned.plan;
    CondensationSummary summary;
    for (const reduction::UnitPlan& unit : plan.units())
        (unit.decision == reduction::UnitDecision::Condensed && !planned.isFullPathChosen ? summary.condensedUnits
                                                                                          : summary.fullUnits)
            .push_back(unit.unitId);
    std::sort(summary.condensedUnits.begin(), summary.condensedUnits.end());
    std::sort(summary.fullUnits.begin(), summary.fullUnits.end());
    summary.interfaceDofs = plan.isFullPath() || planned.isFullPathChosen ? 0 : plan.interfaceEstimate().dofCount;
    summary.note = plan.note();
    summary.isPathChosen = planned.isPathChosen;
    summary.isCondensedPath = !plan.isFullPath() && !planned.isFullPathChosen;
    summary.pathChoice = planned.pathChoice;
    return summary;
}

} // namespace oos::api
