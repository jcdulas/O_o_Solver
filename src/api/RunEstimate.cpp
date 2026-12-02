#include "oos/api/RunEstimate.hpp"

#include "AdaptiveShellStatics.hpp"
#include "CondensationPlanning.hpp"
#include "KeptPlanner.hpp"
#include "RunSettings.hpp"
#include "oos/api/Threading.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/MemoryBudgetError.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/Stopwatch.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/reduction/scheduling/MemoryMode.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/common/CondensationPlanner.hpp"
#include "oos/solutions/common/FullPathMemory.hpp"
#include "oos/solutions/sol101/CondensedStatics.hpp"
#include "oos/solutions/sol144/TrimSolution.hpp"

#include <algorithm>
#include <optional>
#include <utility>

namespace oos::api
{

namespace
{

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

// The estimate of the full path as the API gives it.
PathEstimate pathEstimateOf(solutions::FullPathMemory memory)
{
    PathEstimate estimate;
    estimate.isEstimated = memory.isEstimated;
    estimate.memoryBytes = memory.memoryBytes;
    for (solutions::MemoryTerm& term : memory.terms)
        estimate.terms.push_back({std::move(term.name), term.bytes});
    estimate.note = std::move(memory.note);
    return estimate;
}

// The full path of the run on the model of `planner`, and the sizes of the model into `estimate`.
PathEstimate fullPathOf(const input::ModelSnapshot& snapshot, const solutions::CondensationPlanner& planner,
                        solutions::AnalysisKind kind, const AnalysisSettings& settings, base::MemoryBudget& budget,
                        std::size_t threadCount, RunEstimate& estimate)
{
    // What the budget holds of the model, before the estimate adds its own symbolic analysis to it.
    const std::uint64_t modelBytes = budget.used();
    const reduction::InterfaceEstimate factor = planner.fullPathEstimate();
    estimate.dofs = planner.analysisModel().dofMap().gSetSize();
    estimate.solvedDofs = factor.dofCount;
    solutions::FullPathRequest request;
    request.analysis = kind;
    request.subcases = settings.subcases;
    request.cornerResults = settings.cornerResults;
    request.envelopes = settings.envelopes;
    request.keepsCaseTables = settings.keepsCaseTables;
    request.eigenSolver = eigenSolverOf(settings);
    request.threadCount = threadCount;
    request.modelBytes = modelBytes;
    try
    {
        return pathEstimateOf(solutions::estimateFullPathMemory(snapshot, planner, factor, request, budget));
    }
    catch (const std::invalid_argument& error)
    {
        // A subcase the Case Control does not have: a problem of the settings.
        throw base::SolverError(error.what());
    }
}

// Whether the settings or the model give units to plan a condensation on.
bool hasUnits(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings)
{
    return settings.condensation.unitSet != nullptr ||
           (snapshot.hasTable(input::TableRole::Components) &&
            snapshot.hasTable(input::TableRole::ComponentElements) &&
            snapshot.hasTable(input::TableRole::ConnectionNodes) &&
            snapshot.hasTable(input::TableRole::ConnectionClusters));
}

// The smallest budget of the strategies of the memory plan that keep the least (the units and the interface problem
// without their factors, recovered by regions: what the memory mode LowMemory comes down to), or 0 when the analysis
// allows none of them.
std::uint64_t leastBudgetOf(const solutions::CondensedMemoryRecord& memory)
{
    std::uint64_t least = 0;
    for (const std::uint64_t bytes : {memory.estimatedWithoutFactorBytes, memory.estimatedRegionsBytes,
                                      memory.estimatedInterfaceRegionsBytes})
        if (bytes > 0 && (least == 0 || bytes < least))
            least = bytes;
    return least;
}

// The condensed path of a static run as its memory plan estimates it (CondensedStage::MemoryPlan: the light setup of
// a condensed run and its plan, nothing condensed).
PathEstimate condensedStaticsOf(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                                const PlannedCondensation& planned,
                                std::shared_ptr<const elements::SnapshotIndex> index, base::MemoryBudget& budget,
                                base::ThreadPool* pool)
{
    PathEstimate estimate;
    if (planned.plan->isFullPath())
    {
        estimate.note = base::concatenate({"no unit to condense: ", planned.plan->note()});
        return estimate;
    }
    solutions::StaticOptions options = staticOptionsOf(settings, planned.plan, budget, pool);
    options.snapshotIndex = std::move(index);
    options.condensedStage = solutions::CondensedStage::MemoryPlan;
    std::optional<std::vector<std::int32_t>> selectedShells;
    const solutions::StaticResults results = runStaticSolution(snapshot, options, budget, selectedShells);
    if (!results.condensed)
    {
        estimate.note = "the run takes the full path on this plan";
        return estimate;
    }
    const solutions::CondensedMemoryRecord& memory = results.condensed->memory;
    estimate.isEstimated = true;
    for (const base::MemoryConsumer& consumer : memory.largestConsumers)
        estimate.terms.push_back({consumer.label, consumer.bytes});
    // The plan is that of the budget of the run: its strategy, and what that strategy holds (the terms). The mode
    // Speed keeps to it; the others come down to the strategy that keeps the least when the budget asks for it.
    const std::uint64_t plannedBytes = memory.estimatedMinimumBytes;
    const std::uint64_t least = leastBudgetOf(memory);
    const bool hasLesserStrategy = least > 0 && least < plannedBytes;
    const bool isSpeed = settings.condensation.memoryMode == reduction::MemoryMode::Speed;
    estimate.memoryBytes = hasLesserStrategy && !isSpeed ? least : plannedBytes;
    estimate.note = memory.modeReason;
    if (hasLesserStrategy && isSpeed)
        estimate.note.append(base::concatenate(
            {"; the memory modes ", reduction::nameOf(reduction::MemoryMode::Auto), " and ",
             reduction::nameOf(reduction::MemoryMode::LowMemory), " need at least ", base::formatBytes(least)}));
    else if (hasLesserStrategy)
        estimate.note.append(base::concatenate(
            {"; the terms are those of this strategy (", base::formatBytes(plannedBytes),
             "), and with less memory the run recovers its units in sequence and keeps fewer factors, down to ",
             base::formatBytes(least)}));
    return estimate;
}

// Why the condensed path of the run has no estimate.
std::string noCondensedEstimate(Analysis analysis, bool hasPlanUnits)
{
    if (analysis != Analysis::Statics)
        return "the condensed path is estimated for statics only: the memory of the reduced problem of this analysis "
               "depends on the modes its units keep";
    if (!hasPlanUnits)
        return "the model was read without its component tables and the settings give no automatic units: read the "
               "model with its component tables (modelFromReader(oor, deck, { condensation: true })) to estimate "
               "the condensed path";
    return {};
}

// The settings the condensed path is estimated with: those of the run, and the units the plan recommends when the
// run asks no condensation.
AnalysisSettings planSettingsOf(const AnalysisSettings& settings)
{
    AnalysisSettings planSettings = settings;
    if (planSettings.condensation.units == CondensedUnits::None)
        planSettings.condensation.units = CondensedUnits::Recommended;
    return planSettings;
}

// The verdicts of both paths against the budget, and what to do.
void conclude(RunEstimate& estimate)
{
    for (PathEstimate* path : {&estimate.full, &estimate.condensed})
        path->fits = path->isEstimated && path->memoryBytes <= estimate.budgetBytes;
    const PathEstimate& taken = estimate.isCondensedPath ? estimate.condensed : estimate.full;
    const PathEstimate& other = estimate.isCondensedPath ? estimate.full : estimate.condensed;
    if (taken.isEstimated)
        estimate.fits = taken.fits;
    const char* takenName = estimate.isCondensedPath ? "the condensed path" : "the full path";
    const char* otherName = estimate.isCondensedPath ? "the full path" : "the condensed path";
    const char* otherSetting = estimate.isCondensedPath ? "run without condensation"
                                                         : "run with a condensation (\"recommended\" or \"automatic\")";
    const std::string budget = base::formatBytes(estimate.budgetBytes);
    if (!taken.isEstimated)
    {
        estimate.advice = base::concatenate({takenName, " of this run has no estimate: ", taken.note});
        return;
    }
    const std::string needed = base::formatBytes(taken.memoryBytes);
    if (taken.fits)
    {
        estimate.advice = base::concatenate(
            {"the run fits: ", takenName, " needs about ", needed, " of the ", budget, " it may use"});
        return;
    }
    if (other.fits)
    {
        estimate.advice = base::concatenate(
            {"the run does not fit: ", takenName, " needs about ", needed, ", above the ", budget, " it may use; ",
             otherName, " needs about ", base::formatBytes(other.memoryBytes), ": ", otherSetting});
        return;
    }
    const std::uint64_t least =
        other.isEstimated ? std::min(taken.memoryBytes, other.memoryBytes) : taken.memoryBytes;
    estimate.advice = base::concatenate(
        {"the run does not fit: ", takenName, " needs about ", needed, ", above the ", budget, " it may use",
         other.isEstimated ? base::concatenate({", and ", otherName, " about ", base::formatBytes(other.memoryBytes)})
                           : std::string(),
         "; give the run at least ", base::formatBytes(least),
         estimate.condensed.isEstimated ? ", or take the memory mode that needs less (the note of the condensed path)"
                                        : ""});
}

// The estimate of a static run: both paths, on one model of the analysis (the planner the full path is estimated
// with plans the condensation too).
void estimateStatics(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                     std::shared_ptr<base::ThreadPool> pool, RunEstimate& estimate)
{
    auto kept = std::make_shared<KeptPlanner>(snapshot, estimate.budgetBytes, pool);
    const std::shared_ptr<base::MemoryBudget> budget = kept->budget;
    estimate.diagnostics = kept->sink.diagnostics();
    estimate.full = fullPathOf(snapshot, kept->planner, solutions::AnalysisKind::Statics, settings, *budget,
                               pool ? pool->threadCount() : 1, estimate);
    const bool asksCondensation = settings.condensation.units != CondensedUnits::None;
    if (!hasUnits(snapshot, settings))
    {
        // A run that asks a condensation without units is refused, as a run refuses it.
        if (asksCondensation)
        {
            std::vector<base::Diagnostic> ignored;
            std::shared_ptr<const elements::SnapshotIndex> index;
            (void)condensationPlanOf(snapshot, solutions::AnalysisKind::Statics, settings, {}, *budget, pool.get(),
                                     ignored, index, std::move(kept));
        }
        estimate.condensed.note = noCondensedEstimate(Analysis::Statics, false);
        return;
    }
    std::vector<base::Diagnostic> planDiagnostics;
    std::shared_ptr<const elements::SnapshotIndex> index;
    // The planner is handed over: it is released once the plan is made, and the memory plan then starts from what a
    // run holds (the index of the snapshot, taken by the static solution).
    const PlannedCondensation planned =
        condensationPlanOf(snapshot, solutions::AnalysisKind::Statics, planSettingsOf(settings), {}, *budget,
                           pool.get(), planDiagnostics, index, std::move(kept));
    estimate.condensed = condensedStaticsOf(snapshot, settings, planned, std::move(index), *budget, pool.get());
    if (settings.condensation.units == CondensedUnits::Automatic)
    {
        estimate.isCondensedPath = !planned.isFullPathChosen && !planned.plan->isFullPath();
        estimate.pathChoice = planned.pathChoice;
    }
    else
        estimate.isCondensedPath = asksCondensation && !planned.plan->isFullPath();
}

// The estimate of normal modes, of buckling or of a trim: the full path; the path the run takes from the plan of its
// settings, as a run makes it.
void estimateOther(const input::ModelSnapshot& snapshot, Analysis analysis, const AnalysisSettings& settings,
                   base::ThreadPool* pool, RunEstimate& estimate)
{
    const solutions::AnalysisKind kind = kindOf(analysis);
    base::MemoryBudget budget(estimate.budgetBytes);
    budget.yieldKeptBlocks();
    {
        base::DiagnosticSink sink;
        const solutions::CondensationPlanner planner(snapshot, budget, pool, sink, kind);
        estimate.diagnostics = sink.diagnostics();
        estimate.full =
            fullPathOf(snapshot, planner, kind, settings, budget, pool != nullptr ? pool->threadCount() : 1, estimate);
    }
    estimate.condensed.note = noCondensedEstimate(analysis, hasUnits(snapshot, settings));
    if (settings.condensation.units == CondensedUnits::None)
        return;
    std::vector<base::EntityId> retained;
    if (analysis == Analysis::Aeroelastic)
        retained = solutions::trimRetainedPoints(snapshot, budget);
    std::vector<base::Diagnostic> planDiagnostics;
    std::shared_ptr<const elements::SnapshotIndex> index;
    const PlannedCondensation planned =
        condensationPlanOf(snapshot, kind, settings, retained, budget, pool, planDiagnostics, index);
    estimate.isCondensedPath = planned.forAnalysis() != nullptr && !planned.plan->isFullPath();
    estimate.pathChoice = planned.pathChoice;
}

} // namespace

RunEstimate estimateRun(const input::ModelSnapshot& snapshot, Analysis analysis, const AnalysisSettings& settings)
{
    base::Stopwatch watch;
    refuseSettings(analysis, settings);
    RunEstimate estimate;
    estimate.budgetBytes = budgetBytes(settings);
    const std::shared_ptr<base::ThreadPool> pool = acquireThreadPool(settings.threads);
    try
    {
        if (analysis == Analysis::Statics)
            estimateStatics(snapshot, settings, pool, estimate);
        else
            estimateOther(snapshot, analysis, settings, pool.get(), estimate);
        conclude(estimate);
    }
    catch (const base::MemoryBudgetError& error)
    {
        // The model of the analysis, or its symbolic analysis, does not fit: no run does either.
        const std::string reason = base::concatenate(
            {"the estimate stopped on the memory budget before it had a figure (", error.what(), ")"});
        for (PathEstimate* path : {&estimate.full, &estimate.condensed})
            if (!path->isEstimated)
                path->note = reason;
        estimate.fits = false;
        estimate.advice = base::concatenate(
            {"the run does not fit: the model of the analysis alone needs more than the ",
             base::formatBytes(estimate.budgetBytes), " it may use"});
    }
    estimate.seconds = watch.lap();
    return estimate;
}

} // namespace oos::api
