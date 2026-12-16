#include "oos/api/RunEstimate.hpp"

#include "AdaptiveShellStatics.hpp"
#include "CondensationPlanning.hpp"
#include "KeptPlanner.hpp"
#include "RunSettings.hpp"
#include "oos/aero/trim/TrimCase.hpp"
#include "oos/api/Threading.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/MemoryBudgetError.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/Stopwatch.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/linalg/dense/KernelSelection.hpp"
#include "oos/reduction/scheduling/MemoryMode.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/common/CondensationPlanner.hpp"
#include "oos/solutions/common/FullPathMemory.hpp"
#include "oos/solutions/common/MaterialTemperatures.hpp"
#include "oos/solutions/sol101/CondensedStatics.hpp"
#include "oos/solutions/sol103/ModesSolution.hpp"
#include "oos/solutions/sol105/BucklingSolution.hpp"
#include "oos/solutions/sol144/TrimSolution.hpp"

#include <algorithm>
#include <optional>
#include <utility>

namespace oos::api
{

namespace
{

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
    const solutions::FullPathRequest request = fullPathRequestOf(kind, settings, threadCount, modelBytes);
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
        return "the condensed path of this analysis is estimated for the settings that take it: ask a condensation "
               "(\"recommended\", \"automatic\" or the units to condense) to estimate it";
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

// The memory plan of a condensed path as its record gives it: its smallest budget, and its largest parts.
void addMemoryPlan(PathEstimate& estimate, const solutions::CondensedMemoryRecord& memory)
{
    estimate.memoryBytes = std::max(estimate.memoryBytes, memory.estimatedMinimumBytes);
    for (const base::MemoryConsumer& consumer : memory.largestConsumers)
        estimate.terms.push_back({consumer.label, consumer.bytes});
}

// The condensed path of a trim as its memory plan estimates it: the plan of a static run on its subcases, which the
// trim enforces before it condenses anything (TrimOptions::plansCondensedMemory).
PathEstimate condensedTrimOf(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                             const PlannedCondensation& planned,
                             std::shared_ptr<const elements::SnapshotIndex> index, base::MemoryBudget& budget,
                             base::ThreadPool* pool)
{
    solutions::TrimOptions options;
    options.subcases = settings.subcases;
    options.cornerResults = settings.cornerResults;
    options.links = aero::trimLinks(snapshot);
    options.links.insert(options.links.end(), settings.links.begin(), settings.links.end());
    options.pool = pool;
    options.kernel = linalg::KernelSelection::selectForThisProcess().kind();
    options.condensation = planned.forAnalysis();
    options.snapshotIndex = std::move(index);
    options.plansCondensedMemory = true;
    const solutions::TrimResults results = solutions::TrimSolution(snapshot, options).run(budget);
    PathEstimate estimate;
    if (!results.condensed)
    {
        estimate.note = "the run takes the full path on this plan";
        return estimate;
    }
    estimate.isEstimated = true;
    addMemoryPlan(estimate, results.condensed->memory);
    estimate.note = base::concatenate(
        {results.condensed->memory.modeReason,
         "; the aerodynamic matrices and the solves of the trim on the interface problem are not counted"});
    return estimate;
}

// What the note of a lower bound says of the rest of the run.
constexpr const char* MODES_NOT_COUNTED =
    "the fixed-interface modes the units keep (up to their cut-off frequency) are not counted, their number being "
    "known once they are solved; give a count of modes per unit (the mode count of the condensation) for an "
    "estimate of the whole run";
// The name of the result tables among the terms of an estimate.
constexpr const char* RESULT_TABLES = "result tables";

// The bytes of the result tables the full path of the run was estimated with (the condensed path gives the same
// tables); 0 without them.
std::uint64_t resultTableBytesOf(const PathEstimate& full)
{
    for (const MemoryTerm& term : full.terms)
        if (term.name == RESULT_TABLES)
            return term.bytes;
    return 0;
}

// The condensed path of a Craig-Bampton run from the plan of its eigenvalue phases
// (CondensedMemoryRecord::estimatedEigenBytes) and its result tables: an estimate when the modes of the units were
// counted, what the run needs at least otherwise.
void addEigenPlan(PathEstimate& estimate, const solutions::CondensedMemoryRecord& memory, std::uint64_t tableBytes)
{
    if (!memory.isEigenModeCountKnown)
    {
        // The modes of a cut-off are not counted: what the run needs at least is the plan it enforces, that of its
        // condensation; the phases after it are given for no mode kept (an estimate from above of each: not a bound).
        estimate.isLowerBound = true;
        addMemoryPlan(estimate, memory);
        estimate.note = base::concatenate(
            {"the least the run needs, for the condensation of its units (the memory plan it enforces); the whole "
             "run is estimated at ",
             base::formatBytes(memory.estimatedEigenBytes + tableBytes), " before the modes of its units: ",
             MODES_NOT_COUNTED});
        return;
    }
    estimate.memoryBytes = memory.estimatedEigenBytes + tableBytes;
    for (const base::MemoryConsumer& consumer : memory.eigenConsumers)
        estimate.terms.push_back({consumer.label, consumer.bytes});
    if (tableBytes > 0)
        estimate.terms.push_back({RESULT_TABLES, tableBytes});
    estimate.isEstimated = true;
    estimate.note = "the smallest budget, with no interior factor of a unit kept but the one in use: a run given "
                    "more keeps them and is faster; the terms are what the units keep and the phases after their "
                    "condensation, of which the largest counts";
}

// Takes the memory plan of the condensed static solve of a preload in place of that of the eigenvalue solves when it
// asks more; `which` names the preload in the note.
void takePreloadPlan(PathEstimate& estimate, const solutions::StaticResults& preload,
                     const solutions::CondensedMemoryRecord& eigen, const char* which)
{
    if (!preload.condensed || preload.condensed->memory.estimatedMinimumBytes <= estimate.memoryBytes)
        return;
    estimate.terms.clear();
    estimate.memoryBytes = 0;
    addMemoryPlan(estimate, preload.condensed->memory);
    estimate.note = base::concatenate({"the condensed static solve of ", which, " (its memory plan)",
                                       eigen.isEigenModeCountKnown ? "" : "; ",
                                       eigen.isEigenModeCountKnown ? "" : MODES_NOT_COUNTED});
}

// What the condensed path of normal modes needs at least: the memory plan of the condensation of its units with their
// mass, which the run enforces before it condenses anything (ModesOptions::plansCondensedMemory).
PathEstimate condensedModesOf(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                              const PlannedCondensation& planned,
                              std::shared_ptr<const elements::SnapshotIndex> index, base::MemoryBudget& budget,
                              base::ThreadPool* pool, std::uint64_t tableBytes)
{
    solutions::ModesOptions options;
    options.subcases = settings.subcases;
    options.cornerResults = settings.cornerResults;
    options.pool = pool;
    options.kernel = linalg::KernelSelection::selectForThisProcess().kind();
    options.condensation = planned.forAnalysis();
    options.snapshotIndex = std::move(index);
    options.plansCondensedMemory = true;
    const solutions::ModesResults results = solutions::ModesSolution(snapshot, options).run(budget);
    PathEstimate estimate;
    if (!results.condensed)
    {
        estimate.note = "the run takes the full path on this plan";
        return estimate;
    }
    addEigenPlan(estimate, results.condensed->memory, tableBytes);
    takePreloadPlan(estimate, results.preload, results.condensed->memory,
                    "its prestress, which asks more than its modes");
    return estimate;
}

// What the condensed path of buckling needs at least: the larger of the memory plan of the condensed static solve
// of its preload and of that of the condensation of its units for the buckling solves
// (BucklingOptions::plansCondensedMemory).
PathEstimate condensedBucklingOf(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                                 const PlannedCondensation& planned,
                                 std::shared_ptr<const elements::SnapshotIndex> index, base::MemoryBudget& budget,
                                 base::ThreadPool* pool, std::uint64_t tableBytes)
{
    solutions::BucklingOptions options;
    options.subcases = settings.subcases;
    options.cornerResults = settings.cornerResults;
    options.pool = pool;
    options.kernel = linalg::KernelSelection::selectForThisProcess().kind();
    options.condensation = planned.forAnalysis();
    options.snapshotIndex = std::move(index);
    options.plansCondensedMemory = true;
    const solutions::BucklingResults results = solutions::BucklingSolution(snapshot, options).run(budget);
    PathEstimate estimate;
    if (!results.condensed)
    {
        estimate.note = "the run takes the full path on this plan";
        return estimate;
    }
    // The buckling solves, or the condensed static solve of the preload when its memory plan asks more.
    const solutions::CondensedMemoryRecord& buckling = results.condensed->memory;
    addEigenPlan(estimate, buckling, tableBytes);
    takePreloadPlan(estimate, results.preload, buckling, "its preload, which asks more than its buckling solves");
    return estimate;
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
    if (taken.isLowerBound)
    {
        // What the path needs at least: a budget below it is refused, a budget above it is not known to hold.
        const std::string least = base::formatBytes(taken.memoryBytes);
        if (taken.memoryBytes > estimate.budgetBytes)
        {
            estimate.fits = false;
            estimate.advice = base::concatenate(
                {"the run does not fit: ", takenName, " needs at least ", least, ", above the ", budget,
                 " it may use",
                 other.fits ? base::concatenate({"; ", otherName, " needs about ",
                                                 base::formatBytes(other.memoryBytes), ": ", otherSetting})
                            : std::string()});
            return;
        }
        estimate.advice = base::concatenate({takenName, " of this run has no estimate of its whole: it needs at least ",
                                             least, ", within the ", budget, " it may use; ", taken.note});
        return;
    }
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
    auto kept = std::make_shared<KeptPlanner>(snapshot, estimate.budgetBytes, pool, solutions::AnalysisKind::Statics);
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
    if (!estimate.isCondensedPath)
    {
        estimate.condensed.note = planned.plan->isFullPath()
                                      ? base::concatenate({"no unit to condense: ", planned.plan->note()})
                                      : std::string("the solver chose the full path for these settings");
        return;
    }
    // The condensed path the run takes, planned as the run plans it (nothing condensed).
    switch (analysis)
    {
    case Analysis::Modes:
        estimate.condensed = condensedModesOf(snapshot, settings, planned, std::move(index), budget, pool,
                                              resultTableBytesOf(estimate.full));
        break;
    case Analysis::Buckling:
        estimate.condensed = condensedBucklingOf(snapshot, settings, planned, std::move(index), budget, pool,
                                                 resultTableBytesOf(estimate.full));
        break;
    default:
        estimate.condensed = condensedTrimOf(snapshot, settings, planned, std::move(index), budget, pool);
        break;
    }
}

} // namespace

RunEstimate estimateRun(const input::ModelSnapshot& model, Analysis analysis, const AnalysisSettings& settings)
{
    base::Stopwatch watch;
    // The temperature of the materials changes no figure of the memory.
    const std::optional<input::ModelSnapshot> marked = solutions::withMaterialsOfCards(model);
    const input::ModelSnapshot& snapshot = marked ? *marked : model;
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
