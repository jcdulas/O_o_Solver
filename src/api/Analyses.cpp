#include "oos/api/Analyses.hpp"

#include "AdaptiveShellStatics.hpp"
#include "CondensationPlanning.hpp"
#include "FastenerAuxiliaryPoints.hpp"
#include "KeptPlanner.hpp"
#include "ModelNotes.hpp"
#include "RunMemory.hpp"
#include "RunSettings.hpp"
#include "oos/api/Threading.hpp"
#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/assemble/ParamLookup.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/platform/MemoryInfo.hpp"
#include "oos/base/threading/Stopwatch.hpp"
#include "oos/elements/core/ElementFormulation.hpp"
#include "oos/elements/core/ElementRegistry.hpp"
#include "oos/elements/core/FormulationModel.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/elements/shells/Laminate.hpp"
#include "oos/elements/shells/ShellSection.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/input/tables/PiercingFootprint.hpp"
#include "oos/linalg/dense/KernelSelection.hpp"
#include "oos/linalg/kernels/KernelKind.hpp"
#include "oos/output/arrays/ShellGridPointStresses.hpp"
#include "oos/output/monitors/MonitorDefinitions.hpp"
#include "oos/reduction/external/ExternalUnit.hpp"
#include "oos/reduction/units/UnitSet.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/common/CondensationPlanner.hpp"
#include "oos/solutions/common/MaterialTemperatures.hpp"
#include "oos/solutions/common/PathChoice.hpp"
#include "oos/solutions/common/PathCosts.hpp"
#include "oos/solutions/common/RunCatalog.hpp"
#include "oos/solutions/common/RunChecks.hpp"
#include "oos/solutions/sol101/StaticSolution.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"
#include "oos/solutions/sol103/ModesSolution.hpp"
#include "oos/solutions/sol105/BucklingSolution.hpp"
#include "oos/solutions/superelements/SuperelementSolution.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>

namespace oos::api
{

solutions::AnalysisKind kindOf(Analysis analysis)
{
    switch (analysis)
    {
    case Analysis::Statics:
        return solutions::AnalysisKind::Statics;
    case Analysis::Modes:
        return solutions::AnalysisKind::Modes;
    case Analysis::Buckling:
        return solutions::AnalysisKind::Buckling;
    case Analysis::Aeroelastic:
        return solutions::AnalysisKind::StaticAeroelastic;
    }
    return solutions::AnalysisKind::Statics;
}

std::uint64_t budgetBytes(const AnalysisSettings& settings)
{
    if (settings.memoryBytes > 0)
        return settings.memoryBytes;
    const std::uint64_t available = availableRunBytes();
    return available > 0 ? available : base::MemoryBudget::UNLIMITED;
}

namespace
{

constexpr const char* PROGRAM_VERSION = "0.11.0";

// The external unit of the settings, its matrices in the budget of the run.
std::shared_ptr<const reduction::ExternalUnit> externalUnitOf(const ExternalUnitSettings& settings,
                                                              base::MemoryBudget& budget)
{
    const std::size_t n = settings.labels.size();
    if (settings.stiffness.size() != n * n || (!settings.mass.empty() && settings.mass.size() != n * n))
        throw base::SolverError(base::concatenate({"expected the matrices of the external unit of zone ",
                                                   std::to_string(settings.zone.id), " of ", std::to_string(n), " x ",
                                                   std::to_string(n), " values (one row and column per label), found ",
                                                   std::to_string(settings.stiffness.size()), " stiffness and ",
                                                   std::to_string(settings.mass.size()), " mass values"}));
    reduction::ExternalUnitParts parts;
    parts.zoneId = settings.zone.id;
    parts.zoneName = settings.zone.name;
    parts.labels = base::BudgetedBuffer<reduction::UnitDofLabel>(budget, n, "external unit labels");
    std::copy(settings.labels.begin(), settings.labels.end(), parts.labels.data());
    parts.stiffness = linalg::DenseMatrix(budget, n, n, "external unit stiffness");
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i)
            parts.stiffness(i, j) = settings.stiffness[j * n + i];
    if (!settings.mass.empty())
    {
        parts.mass = linalg::DenseMatrix(budget, n, n, "external unit mass");
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i)
                (*parts.mass)(i, j) = settings.mass[j * n + i];
    }
    parts.identity = "matrices given to the API";
    try
    {
        return std::make_shared<const reduction::ExternalUnit>(std::move(parts));
    }
    catch (const std::invalid_argument& error)
    {
        throw base::SolverError(error.what());
    }
}

// The eigenvalue solver of the settings for normal modes or buckling (`analysis` names it in the messages): refused
// with a condensation, whose reduced problem has its own solver.
solutions::EigenSolverOptions eigenSolverOf(const AnalysisSettings& settings, std::string_view analysis)
{
    solutions::EigenSolverOptions options;
    const EigenSolverSettings& chosen = settings.eigenSolver;
    switch (chosen.solver)
    {
    case EigenSolver::Lanczos:
        options.solver = solutions::EigenSolver::Lanczos;
        break;
    case EigenSolver::Substructuring:
        options.solver = solutions::EigenSolver::Substructuring;
        break;
    case EigenSolver::OutOfCore:
        options.solver = solutions::EigenSolver::OutOfCore;
        break;
    }
    if (chosen.solver == EigenSolver::Lanczos)
        return options;
    if (settings.condensation.units != CondensedUnits::None)
        throw base::SolverError(base::concatenate(
            {"expected the full path for the eigenvalue solver chosen for ", analysis,
             ", found a condensation too: the condensed path solves its reduced problem itself; leave one of "
             "settings.condensation and settings.eigenSolver out"}));
    if (!(chosen.cutoffFactor >= 0.0))
        throw base::SolverError(
            base::concatenate({"expected a cut-off factor of the substructuring of 0 (the default) or more, found ",
                               std::to_string(chosen.cutoffFactor)}));
    options.substructuringCutoffFactor = chosen.cutoffFactor;
    options.scratchFolder = chosen.scratchFolder;
    if (options.scratchFolder.empty() && chosen.solver == EigenSolver::OutOfCore)
        if (const char* folder = std::getenv("OOS_SCRATCH"); folder != nullptr)
            options.scratchFolder = folder;
    return options;
}

// The name of the eigenvalue solver that ran, for the report.
std::string eigenSolverName(solutions::AnalysisPath path)
{
    switch (path)
    {
    case solutions::AnalysisPath::Substructuring:
        return "substructuring";
    case solutions::AnalysisPath::OutOfCore:
        return "outOfCore";
    case solutions::AnalysisPath::Full:
        return "lanczos";
    default:
        return "condensed";
    }
}

// An eigenvalue solver asked of an analysis that solves no eigenvalue problem.
void refuseEigenSolver(const AnalysisSettings& settings, std::string_view analysis)
{
    if (settings.eigenSolver.solver != EigenSolver::Lanczos)
        throw base::SolverError(base::concatenate({"expected no eigenvalue solver for ", analysis,
                                                   ": it is chosen for normal modes and buckling only; leave "
                                                   "settings.eigenSolver out"}));
}

// The report of a static run: its sizes and stages (StaticTimings), the kernel family it was given.
RunReport staticReport(const solutions::StaticResults& results, linalg::KernelKind kernel)
{
    RunReport report;
    report.kernel = std::string(linalg::kernelName(kernel));
    report.dofs = results.gSetSize;
    report.solvedDofs = results.largestFsetSize;
    report.factorisations = static_cast<std::size_t>(results.constraintSetCount);
    const solutions::StaticTimings& t = results.timings;
    report.stages = {{"setup", t.setup},         {"assembly", t.assembly},
                     {"loadBasis", t.loadBasis}, {"factorisation", t.factorisation},
                     {"solve", t.solve},         {"recovery", t.recovery}};
    return report;
}

// The factorisations of the eigenvalue solves (one per Lanczos shift).
template <typename Solve>
std::size_t factorisationsOf(const std::vector<Solve>& solves)
{
    std::size_t count = 0;
    for (const Solve& solve : solves)
        count += solve.factorisationCount;
    return count;
}

// Adds the diagnostics of an eigenvalue solution to those of its static preload. Both check the same model: what they
// say in the same words is said once.
void addNewDiagnostics(std::vector<base::Diagnostic>& diagnostics, const std::vector<base::Diagnostic>& added)
{
    const std::size_t known = diagnostics.size();
    for (const base::Diagnostic& diagnostic : added)
    {
        const auto first = diagnostics.begin();
        const bool isKnown = std::any_of(first, first + static_cast<std::ptrdiff_t>(known),
                                         [&](const base::Diagnostic& other)
                                         {
                                             return other.code == diagnostic.code && other.card == diagnostic.card &&
                                                    other.id == diagnostic.id && other.message == diagnostic.message;
                                         });
        if (!isKnown)
            diagnostics.push_back(diagnostic);
    }
}

RunReport modesReport(const solutions::ModesResults& results, linalg::KernelKind kernel)
{
    RunReport report;
    report.kernel = std::string(linalg::kernelName(kernel));
    report.dofs = results.gSetSize;
    report.solvedDofs = results.largestAnalysisSetSize;
    report.factorisations =
        static_cast<std::size_t>(results.preload.constraintSetCount) + factorisationsOf(results.solves);
    report.eigenSolver = eigenSolverName(results.path);
    const solutions::ModesTimings& t = results.timings;
    report.stages = {
        {"setup", t.setup}, {"assembly", t.assembly}, {"eigenvalues", t.eigenvalues}, {"recovery", t.recovery}};
    // The modes of a prestressed structure have the stage of its static solution, after the setup.
    if (results.preload.constraintSetCount > 0)
        report.stages.insert(report.stages.begin() + 1, {"preload", t.preload});
    return report;
}

// A buckling run: the static preload's factorisations and those of the eigenvalue solves.
RunReport bucklingReport(const solutions::BucklingResults& results, linalg::KernelKind kernel)
{
    RunReport report;
    report.kernel = std::string(linalg::kernelName(kernel));
    report.dofs = results.preload.gSetSize;
    report.solvedDofs = std::max(results.preload.largestFsetSize, results.largestAnalysisSetSize);
    report.factorisations =
        static_cast<std::size_t>(results.preload.constraintSetCount) + factorisationsOf(results.solves);
    report.eigenSolver = eigenSolverName(results.path);
    const solutions::BucklingTimings& t = results.timings;
    report.stages = {
        {"preload", t.preload}, {"assembly", t.assembly}, {"eigenvalues", t.eigenvalues}, {"recovery", t.recovery}};
    return report;
}

// A trim run: the trim does not count its factorisations.
RunReport trimReport(const solutions::TrimResults& results, linalg::KernelKind kernel)
{
    RunReport report;
    report.kernel = std::string(linalg::kernelName(kernel));
    report.dofs = results.gSetSize;
    report.solvedDofs = results.largestLsetSize;
    const solutions::TrimTimings& t = results.timings;
    report.stages = {{"setup", t.setup},
                     {"assembly", t.assembly},
                     {"factorisation", t.factorisation},
                     {"flexibility", t.flexibility},
                     {"aerodynamics", t.aerodynamics},
                     {"trim", t.trim}};
    // The divergence stage of a run with a divergence analysis (a trim alone keeps the six stages above).
    if (!results.divergence.empty())
        report.stages.push_back({"divergence", t.divergence});
    return report;
}

} // namespace

solutions::StaticOptions staticOptionsOf(const AnalysisSettings& settings,
                                         std::shared_ptr<const reduction::CondensationPlan> plan,
                                         base::MemoryBudget& budget, base::ThreadPool* pool)
{
    solutions::StaticOptions options;
    options.subcases = settings.subcases;
    options.cornerResults = settings.cornerResults;
    options.pool = pool;
    options.kernel = linalg::KernelSelection::selectForThisProcess().kind();
    options.condensation = std::move(plan);
    options.memoryMode = settings.condensation.memoryMode;
    options.cache = settings.condensation.cache.get();
    options.cacheModelTag = settings.condensation.cacheModelTag;
    for (const ExternalUnitSettings& unit : settings.externalUnits)
        options.externalUnits.push_back({unit.zone, externalUnitOf(unit, budget)});
    options.envelopes = settings.envelopes;
    options.keepsCaseTables = settings.keepsCaseTables;
    return options;
}

namespace
{

// What the run made of the units its plan condenses (CondensationSummary::boundaryDofs).
void addUnitFigures(CondensationSummary& summary, const std::optional<solutions::CondensedRunRecord>& record)
{
    if (!record)
        return;
    for (const solutions::CondensedUnitRecord& unit : record->units)
        summary.boundaryDofs.push_back(unit.boundaryDofCount);
}

// `keptPlanner`: the planner of the automatic units of the settings (takeKeptPlanner), or null.
AnalysisOutput runStatics(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                          base::MemoryBudget& budget, base::ThreadPool* pool,
                          std::shared_ptr<const KeptPlanner> keptPlanner)
{
    std::vector<base::Diagnostic> planDiagnostics;
    std::shared_ptr<const elements::SnapshotIndex> index;
    const PlannedCondensation planned =
        condensationPlanOf(snapshot, solutions::AnalysisKind::Statics, settings, {}, budget, pool, planDiagnostics,
                           index, std::move(keptPlanner));
    solutions::StaticOptions options = staticOptionsOf(settings, planned.forAnalysis(), budget, pool);
    options.snapshotIndex = std::move(index);
    AnalysisOutput output;
    solutions::StaticResults results = runStaticSolution(snapshot, options, budget, output.selectedQuarticShells);
    output.diagnostics = std::move(results.diagnostics);
    output.gridPointWeight = results.gridPointWeight;
    // The plan's own analysis model reports what the run reports again: only its other diagnostics are added.
    addPlanDiagnostics(output.diagnostics, planDiagnostics);
    output.tables = std::move(results.arrays);
    output.envelopes = std::move(results.envelopes);
    output.report = staticReport(results, options.kernel);
    if (planned.plan)
    {
        output.condensation = summaryOf(planned);
        addUnitFigures(*output.condensation, results.condensed);
        if (results.condensed)
            output.condensation->isUnitByUnit =
                std::any_of(results.condensed->constraintSets.begin(), results.condensed->constraintSets.end(),
                            [](const solutions::CondensedSetRecord& set) { return set.isUnitByUnit; });
    }
    return output;
}

// The settings of statics alone asked of another analysis.
void refuseStaticsSettings(const AnalysisSettings& settings, std::string_view analysis)
{
    if (!settings.externalUnits.empty())
        throw base::SolverError(base::concatenate({"expected no external unit for ", analysis,
                                                   ": external units are offered for statics only; leave "
                                                   "settings.externalUnits out"}));
    if (!settings.envelopes.empty() || !settings.keepsCaseTables)
        throw base::SolverError(base::concatenate({"expected no envelope for ", analysis,
                                                   ": envelopes are offered for statics only; leave "
                                                   "settings.envelopes and settings.keepsCaseTables out"}));
}

} // namespace

void refuseSettings(Analysis analysis, const AnalysisSettings& settings)
{
    switch (analysis)
    {
    case Analysis::Statics:
        refuseEigenSolver(settings, "statics");
        break;
    case Analysis::Modes:
        refuseStaticsSettings(settings, "normal modes");
        (void)eigenSolverOf(settings, "normal modes");
        break;
    case Analysis::Buckling:
        refuseStaticsSettings(settings, "buckling");
        (void)eigenSolverOf(settings, "buckling");
        break;
    case Analysis::Aeroelastic:
        refuseStaticsSettings(settings, "the aeroelastic trim");
        refuseEigenSolver(settings, "the aeroelastic trim");
        break;
    }
}

namespace
{

AnalysisOutput runModes(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                        base::MemoryBudget& budget, base::ThreadPool* pool)
{
    solutions::ModesOptions options;
    // First: a solver refused with a condensation is refused before the plan of the condensation is made.
    options.eigenSolver = eigenSolverOf(settings, "normal modes");
    options.subcases = settings.subcases;
    options.cornerResults = settings.cornerResults;
    options.pool = pool;
    options.kernel = linalg::KernelSelection::selectForThisProcess().kind();
    std::vector<base::Diagnostic> planDiagnostics;
    const PlannedCondensation planned = condensationPlanOf(snapshot, solutions::AnalysisKind::Modes, settings, {},
                                                           budget, pool, planDiagnostics, options.snapshotIndex);
    options.condensation = planned.forAnalysis();
    options.cache = settings.condensation.cache.get();
    options.cacheModelTag = settings.condensation.cacheModelTag;
    solutions::ModesResults results = solutions::ModesSolution(snapshot, options).run(budget);
    AnalysisOutput output;
    // One eigenvalue table per solve, under its first subcase: the subcases of a solve share its modes in turn.
    for (const solutions::ModesSubcaseResult& subcase : results.subcases)
    {
        if (subcase.isFirstOfSolve)
            output.eigenvalues.push_back(subcase.eigenvalues);
        if (subcase.modalEffectiveMass)
            output.modalEffectiveMasses.push_back(*subcase.modalEffectiveMass);
    }
    output.gridPointWeight = results.gridPointWeight;
    // The warnings of the static solution of a prestress first, then those of the modes: the order of the run.
    output.diagnostics = std::move(results.preload.diagnostics);
    addNewDiagnostics(output.diagnostics, results.diagnostics);
    addPlanDiagnostics(output.diagnostics, planDiagnostics);
    output.tables = std::move(results.arrays);
    output.report = modesReport(results, options.kernel);
    if (planned.plan)
    {
        output.condensation = summaryOf(planned);
        addUnitFigures(*output.condensation, results.condensed);
    }
    return output;
}

AnalysisOutput runBuckling(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                           base::MemoryBudget& budget, base::ThreadPool* pool)
{
    solutions::BucklingOptions options;
    // First: a solver refused with a condensation is refused before the plan of the condensation is made.
    options.eigenSolver = eigenSolverOf(settings, "buckling");
    options.subcases = settings.subcases;
    options.cornerResults = settings.cornerResults;
    options.pool = pool;
    options.kernel = linalg::KernelSelection::selectForThisProcess().kind();
    std::vector<base::Diagnostic> planDiagnostics;
    const PlannedCondensation planned = condensationPlanOf(snapshot, solutions::AnalysisKind::Buckling, settings, {},
                                                           budget, pool, planDiagnostics, options.snapshotIndex);
    options.condensation = planned.forAnalysis();
    options.cache = settings.condensation.cache.get();
    options.cacheModelTag = settings.condensation.cacheModelTag;
    solutions::BucklingResults results = solutions::BucklingSolution(snapshot, options).run(budget);
    AnalysisOutput output;
    for (const solutions::BucklingSolve& solve : results.solves)
        output.eigenvalues.push_back(solve.eigenvalues);
    // The preload's warnings first, then those of the buckling part: the order in which the run made them.
    output.diagnostics = std::move(results.preload.diagnostics);
    addNewDiagnostics(output.diagnostics, results.diagnostics);
    addPlanDiagnostics(output.diagnostics, planDiagnostics);
    // The static tables of the preload and the buckling shapes are in the same arrays (BucklingSolution adds the shapes
    // to the preload's tables).
    output.tables = std::move(results.preload.arrays);
    output.report = bucklingReport(results, options.kernel);
    if (planned.plan)
    {
        output.condensation = summaryOf(planned);
        addUnitFigures(*output.condensation, results.condensed);
    }
    return output;
}

// `keptPlanner`: the planner of the automatic units of the settings (takeKeptPlanner), or null.
AnalysisOutput runTrim(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings,
                       base::MemoryBudget& budget, base::ThreadPool* pool,
                       std::shared_ptr<const KeptPlanner> keptPlanner)
{
    solutions::TrimOptions options;
    options.subcases = settings.subcases;
    options.cornerResults = settings.cornerResults;
    options.links = aero::trimLinks(snapshot);
    options.links.insert(options.links.end(), settings.links.begin(), settings.links.end());
    // The monitor points the model declares (MonitorIntegratedLoad, MonitorNodeForceSum, MonitorDisplacement,
    // MonitorChordNormalCoeffs), resolved by O_o_Model.
    base::DiagnosticSink monitorSink;
    output::MonitorDefinitions monitors = output::monitorDefinitionsOf(snapshot, monitorSink);
    options.monitorPoints = std::move(monitors.integratedLoads);
    options.monitorPoints3 = std::move(monitors.nodeForceSums);
    options.monitorDisplacements = std::move(monitors.displacements);
    options.chordCoefficients = std::move(monitors.chordCoefficients);
    options.pool = pool;
    options.kernel = linalg::KernelSelection::selectForThisProcess().kind();
    std::vector<base::Diagnostic> planDiagnostics;
    PlannedCondensation planned;
    if (settings.condensation.units != CondensedUnits::None)
    {
        // The structural points of the splines stay on the boundaries of their units: the aerodynamic loads act on
        // them and their motions give the slopes of the boxes.
        const std::vector<base::EntityId> retained = solutions::trimRetainedPoints(snapshot, budget);
        planned = condensationPlanOf(snapshot, solutions::AnalysisKind::StaticAeroelastic, settings, retained, budget,
                                     pool, planDiagnostics, options.snapshotIndex, std::move(keptPlanner));
        options.condensation = planned.forAnalysis();
    }
    options.cache = settings.condensation.cache.get();
    options.cacheModelTag = settings.condensation.cacheModelTag;
    AnalysisOutput output;
    output.aeroelastic =
        std::make_shared<solutions::TrimResults>(solutions::TrimSolution(snapshot, options).run(budget));
    output.diagnostics = output.aeroelastic->diagnostics;
    for (const base::Diagnostic& diagnostic : monitorSink.diagnostics())
        output.diagnostics.push_back(diagnostic);
    addPlanDiagnostics(output.diagnostics, planDiagnostics);
    output.tables = std::move(output.aeroelastic->arrays);
    output.report = trimReport(*output.aeroelastic, options.kernel);
    if (planned.plan)
    {
        output.condensation = summaryOf(planned);
        addUnitFigures(*output.condensation, output.aeroelastic->condensed);
    }
    return output;
}

} // namespace

std::string programName()
{
    return std::string("O_o_Solver ") + PROGRAM_VERSION;
}

SuperelementAnalysisOutput runSuperelements(const input::ModelSnapshot& residual,
                                            std::vector<SuperelementPartSettings> parts, Analysis analysis,
                                            const AnalysisSettings& settings)
{
    if (analysis != Analysis::Statics && analysis != Analysis::Modes)
        throw base::SolverError(
            "expected statics or normal modes for an analysis with superelements; run another "
            "analysis on the model without its superelements");
    if (settings.condensation.units != CondensedUnits::None || !settings.externalUnits.empty())
        throw base::SolverError(
            "expected no condensation nor external unit with superelements; leave "
            "them out of the settings");
    refuseEigenSolver(settings, "an analysis with superelements");
    const auto pool = acquireThreadPool(settings.threads);
    auto budget = std::make_shared<base::MemoryBudget>(budgetBytes(settings));
    budget->yieldKeptBlocks();
    solutions::SuperelementOptions options;
    options.analysis = kindOf(analysis);
    options.pool = pool.get();
    options.kernel = linalg::KernelSelection::selectForThisProcess().kind();
    for (SuperelementPartSettings& part : parts)
    {
        if (!part.snapshot)
            throw base::SolverError(base::concatenate(
                {"expected the model of superelement ", std::to_string(part.superelementId), ", found none"}));
        solutions::SuperelementPart given;
        given.superelementId = part.superelementId;
        given.snapshot = std::move(part.snapshot);
        for (const auto& [nodeId, residualNodeId] : part.boundary)
            given.boundary.push_back({nodeId, residualNodeId});
        std::sort(given.boundary.begin(), given.boundary.end(),
                  [](const solutions::SuperelementBoundaryPoint& a, const solutions::SuperelementBoundaryPoint& b)
                  { return a.nodeId < b.nodeId; });
        options.parts.push_back(std::move(given));
    }
    // Every subcase of the Case Control applies to every superelement.
    base::DiagnosticSink caseSink;
    for (const solutions::StaticSubcase& subcase : solutions::staticSubcasesOf(residual, settings.subcases, caseSink))
        options.subcases.push_back({subcase.label, {}});
    solutions::SuperelementResults results = solutions::SuperelementSolution(residual, options).run(*budget);
    SuperelementAnalysisOutput output;
    output.budget = std::move(budget);
    for (solutions::SuperelementOutput& entry : results.outputs)
        output.superelements.push_back({entry.superelementId, std::move(entry.arrays), std::move(entry.eigenvalues)});
    output.diagnostics = std::move(results.diagnostics);
    return output;
}

std::shared_ptr<reduction::CondensationCache> makeCondensationCache(std::uint64_t memoryBytes)
{
    CondensationCacheSettings settings;
    settings.memoryBytes = memoryBytes;
    return makeCondensationCache(settings);
}

std::shared_ptr<reduction::CondensationCache> makeCondensationCache(const CondensationCacheSettings& settings)
{
    if (settings.maxAgeSeconds < 0)
        throw base::SolverError(base::concatenate(
            {"expected the age after which an unused cache entry is removed of 0 (the default) or more seconds, found ",
             std::to_string(settings.maxAgeSeconds)}));
    reduction::CacheOptions options;
    options.solverVersion = programName();
    if (settings.memoryBytes > 0)
        options.memoryMaxBytes = settings.memoryBytes;
    if (!settings.folder.empty())
    {
        options.folder = settings.folder;
        if (settings.maxBytes > 0)
            options.maxBytes = settings.maxBytes;
        if (settings.recoveryMaxBytes > 0)
            options.recoveryMaxBytes = settings.recoveryMaxBytes;
        if (settings.maxAgeSeconds > 0)
            options.maxAge = std::chrono::seconds(settings.maxAgeSeconds);
    }
    try
    {
        return std::make_shared<reduction::CondensationCache>(std::move(options));
    }
    catch (const std::invalid_argument& error)
    {
        // Limits that contradict each other: a problem of the settings.
        throw base::SolverError(error.what());
    }
}

CondensationUnitTable condensationUnitTable(const input::ModelSnapshot& snapshot, const ModelUnits* units)
{
    if (units == nullptr &&
        !(snapshot.hasTable(input::TableRole::Components) && snapshot.hasTable(input::TableRole::ComponentElements)))
        throw base::SolverError(
            "expected the component tables of the model to list its units of condensation, found none; read the "
            "model with its component tables (modelFromReader(oor, deck, { condensation: true }))");
    const std::optional<reduction::UnitSet> components =
        units != nullptr ? std::nullopt
                         : std::optional<reduction::UnitSet>(reduction::UnitSet::fromComponents(snapshot.units()));
    const reduction::UnitSet& set = units != nullptr ? units->units() : *components;
    CondensationUnitTable table;
    for (const reduction::CondensationUnit& unit : set.units())
    {
        table.unitIds.push_back(unit.id);
        table.elementCounts.push_back(static_cast<std::int64_t>(unit.elementIds.size()));
        table.boundaryCounts.push_back(static_cast<std::int64_t>(unit.boundaryNodeIds.size()));
        table.elementUnits.insert(table.elementUnits.end(), unit.elementIds.size(), unit.id);
        table.elementIds.insert(table.elementIds.end(), unit.elementIds.begin(), unit.elementIds.end());
        table.boundaryUnits.insert(table.boundaryUnits.end(), unit.boundaryNodeIds.size(), unit.id);
        table.boundaryNodeIds.insert(table.boundaryNodeIds.end(), unit.boundaryNodeIds.begin(),
                                     unit.boundaryNodeIds.end());
    }
    return table;
}

std::vector<ElementFormulations> elementFormulations()
{
    const elements::ElementRegistry registry = elements::ElementRegistry::standard();
    std::vector<ElementFormulations> list;
    for (const elements::ElementFamily* family : registry.families())
    {
        if (family->card() == input::GLUE_LAYER_CARD) // no deck holds it: the solver makes it from the glued contacts
            continue;
        ElementFormulations entry;
        entry.card = std::string(family->card());
        for (const std::string_view name : registry.formulationsOf(family->card()))
            entry.formulations.emplace_back(name);
        list.push_back(std::move(entry));
    }
    return list;
}

namespace
{

// The problems that an element formulation with a model of its own finds before any assembly (the mixed hybrid
// formulation: its geometry declarations, the elements its reading of the mesh refuses), which stop an analysis as a
// refused card does: appended to `refusals`. The model of the formulation is built as an analysis builds it (the
// reading of the surface and the check of every element); the other formulations have none.
void addFormulationRefusals(const input::ModelSnapshot& snapshot, const elements::ElementRegistry& registry,
                            Analysis analysis, std::vector<base::Diagnostic>& refusals)
{
    if (!registry.isMixedHybrid())
        return;
    base::DiagnosticSink sink;
    try
    {
        base::MemoryBudget budget(budgetBytes(AnalysisSettings{}));
        budget.yieldKeptBlocks();
        const elements::SnapshotIndex index(snapshot, budget);
        const elements::FormulationModel* formulation = elements::formulationModelOf(index, registry);
        if (formulation == nullptr)
            return;
        formulation->reportProblems(sink);
        const elements::EntityLayout::Kind kind =
            analysis == Analysis::Modes ? elements::EntityLayout::Kind::Modal : elements::EntityLayout::Kind::Static;
        const assembly::ElementSet elements(index, registry, &formulation->layout(kind));
        elements.check(sink, nullptr);
    }
    catch (const std::exception& error)
    {
        base::Diagnostic diagnostic;
        diagnostic.code = "formulation-model";
        diagnostic.message = error.what();
        refusals.push_back(std::move(diagnostic));
    }
    for (const base::Diagnostic& diagnostic : sink.diagnostics())
        if (diagnostic.severity == base::Severity::Error)
            refusals.push_back(diagnostic);
}

} // namespace

SurfaceEdgeTable surfaceEdges(const input::ModelSnapshot& snapshot)
{
    SurfaceEdgeTable table;
    const elements::ElementRegistry registry = elements::ElementRegistry::forModel(snapshot);
    if (!registry.isMixedHybrid())
        return table;
    base::MemoryBudget budget(budgetBytes(AnalysisSettings{}));
    budget.yieldKeptBlocks();
    const elements::SnapshotIndex index(snapshot, budget);
    const elements::FormulationModel* formulation = elements::formulationModelOf(index, registry);
    if (formulation == nullptr)
        return table;
    for (const elements::SurfaceEdgeReading& edge : formulation->surfaceEdges())
    {
        table.grid1.push_back(edge.grid1);
        table.grid2.push_back(edge.grid2);
        table.surface.emplace_back(edge.surface);
        table.state.emplace_back(edge.state);
        table.origin.emplace_back(edge.origin);
        table.angle.push_back(edge.angle);
        table.kink.push_back(edge.kink);
        table.rounding.push_back(edge.rounding);
    }
    return table;
}

// The memory of the lookups a support check makes to plan the temperature-dependent materials (the point index and a
// temperature per grid point): a check runs before any analysis, with no budget of its own.
constexpr std::uint64_t MATERIAL_TEMPERATURE_CHECK_BYTES = std::uint64_t{1} << 32;

// True for the analyses runAnalysis evaluates the temperature-dependent materials of (MaterialTemperatures.hpp).
static bool evaluatesMaterialTemperatures(solutions::AnalysisKind kind)
{
    return kind != solutions::AnalysisKind::TrimPreloadedBuckling;
}

static SupportCheck checkAnalysisSupport(const input::ModelSnapshot& snapshot, Analysis analysis,
                                         solutions::AnalysisKind kind)
{
    const elements::ElementRegistry registry = elements::ElementRegistry::forModel(snapshot);
    const bool evaluates = evaluatesMaterialTemperatures(kind);
    base::SupportReport report = solutions::checkSupport(snapshot, registry, kind, false, evaluates);
    // What the run cannot do with the temperature-dependent materials, said before it starts.
    if (evaluates)
    {
        base::MemoryBudget budget(MATERIAL_TEMPERATURE_CHECK_BYTES);
        base::DiagnosticSink sink;
        static_cast<void>(solutions::planMaterialTemperatures(snapshot, kind, budget, sink));
        for (const base::Diagnostic& diagnostic : sink.diagnostics())
        {
            if (diagnostic.severity == base::Severity::Error)
                report.refusals.push_back(diagnostic);
        }
    }
    // Diagnostics keep the neutral names used by the model and the tables.
    // With every card supported, the formulation's own problems: an analysis would stop on them too.
    if (report.refusals.empty())
        addFormulationRefusals(snapshot, registry, analysis, report.refusals);
    return {report.supported, report.refusals, report.ignored};
}

SupportCheck checkSupport(const input::ModelSnapshot& snapshot, Analysis analysis)
{
    return checkAnalysisSupport(snapshot, analysis, kindOf(analysis));
}

SupportCheck checkTrimPreloadedBuckling(const input::ModelSnapshot& snapshot)
{
    return checkAnalysisSupport(snapshot, Analysis::Buckling, solutions::AnalysisKind::TrimPreloadedBuckling);
}

namespace
{

// The laminates of the report: the transverse shear of each laminate property the shells use. A model without a
// laminate property builds nothing. The lookups of the model are built again for it, in a budget of their own (the
// run's is held by its results); a model that cannot afford them gets no table rather than a failed run, since the
// analysis is done.
std::vector<LaminateShear> laminateShearOf(const input::ModelSnapshot& snapshot, const AnalysisSettings& settings)
{
    std::vector<LaminateShear> rows;
    if (snapshot.findPropertyTable("CompProp") == nullptr && snapshot.findPropertyTable("CompPropGlobal") == nullptr)
        return rows;
    try
    {
        base::MemoryBudget budget(budgetBytes(settings));
        budget.yieldKeptBlocks();
        const elements::SnapshotIndex index(snapshot, budget);
        for (elements::LaminateShearSummary& summary : elements::summariseLaminateShear(index))
            rows.push_back({std::move(summary.card), summary.propId, summary.stiffness, summary.factor});
    }
    catch (const std::exception&)
    {
        rows.clear();
    }
    return rows;
}

// A shear factor of a laminate further than this from 5/6, relatively, is told to the user: below it the two
// conventions of the transverse shear give the same results to the digits a comparison reads.
constexpr double LAMINATE_FACTOR_NOTICE = 0.01;

// What a comparison with another program or a formula should know of the laminates before it reads a difference as
// an error: one information when the transverse shear stiffness of some laminate is not 5/6 of the sheared sum of
// its plies, which many programs and closed forms take for every stack. It counts these properties, names the
// furthest and the model parameter that takes 5/6. Nothing under that parameter (the factors are then 5/6).
void addLaminateShearNote(const std::vector<LaminateShear>& laminates, std::vector<base::Diagnostic>& diagnostics)
{
    std::size_t count = 0;
    const LaminateShear* furthest = nullptr;
    std::size_t furthestAxis = 0;
    double furthestGap = 0.0;
    for (const LaminateShear& laminate : laminates)
    {
        bool isTold = false;
        for (std::size_t axis = 0; axis < 2; ++axis)
        {
            if (!(laminate.factor[axis] > 0.0))
                continue; // rigid along the axis: no factor
            const double gap = std::abs(laminate.factor[axis] / elements::LAMINATE_SHEAR_FACTOR - 1.0);
            isTold = isTold || gap > LAMINATE_FACTOR_NOTICE;
            if (gap > furthestGap)
            {
                furthestGap = gap;
                furthest = &laminate;
                furthestAxis = axis;
            }
        }
        count += isTold ? 1 : 0;
    }
    if (count == 0)
        return;
    base::Diagnostic note;
    note.severity = base::Severity::Information;
    note.code = "laminate-shear-factor";
    note.card = furthest->card;
    note.id = furthest->propId;
    note.field = std::string(elements::LAMINATE_SHEAR_PARAMETER);
    note.message = base::concatenate(
        {std::to_string(count),
         " of the ",
         std::to_string(laminates.size()),
         " laminate properties of the shells have a transverse shear stiffness that is not 5/6 of the sum of their "
         "plies' shear moduli times their thicknesses (the furthest: ",
         furthest->card,
         " ",
         std::to_string(furthest->propId),
         ", factor ",
         std::to_string(furthest->factor[furthestAxis]),
         " along ",
         furthestAxis == 0 ? "x" : "y",
         "): the stiffness follows the shear stresses of the stack (Parameter ",
         elements::LAMINATE_SHEAR_PARAMETER,
         " = ",
         elements::LAMINATE_SHEAR_EQUILIBRIUM,
         ", the default); a program or a formula that takes the factor 5/6 for every stack has another transverse "
         "shear stiffness, in the ratio of the factors; to compare with one, give Parameter ",
         elements::LAMINATE_SHEAR_PARAMETER,
         " = ",
         elements::LAMINATE_SHEAR_FIVE_SIXTHS,
         " (the laminate rows of the report of the run give the stiffness and the factor of each property)"});
    diagnostics.push_back(std::move(note));
}

// One information when the shells of the model are computed in the classic formulation: the model can be put in the
// mixed hybrid one, which reaches the converged values on coarse meshes. The text is the same for every model, so
// that an interface that shows each message once shows it once.
void addFormulationNote(const input::ModelSnapshot& snapshot, std::vector<base::Diagnostic>& diagnostics)
{
    const bool hasShells = std::any_of(input::PIERCED_SHELL_CARDS.begin(), input::PIERCED_SHELL_CARDS.end(),
                                       [&](std::string_view card)
                                       {
                                           const input::ElementBatch* batch = snapshot.findElementBatch(card);
                                           return batch != nullptr && batch->rowCount() > 0;
                                       });
    if (!hasShells || elements::ElementRegistry::forModel(snapshot).isMixedHybrid())
        return;
    base::Diagnostic note;
    note.severity = base::Severity::Information;
    note.code = "mixed-formulation-available";
    note.field = std::string(elements::MODEL_FORMULATION_PARAMETER);
    note.message = base::concatenate(
        {"the shells of the model are computed in ", elements::CLASSIC_FORMULATION,
         ": displacement elements, which approach the converged values as the mesh is refined; ",
         elements::MIXED_HYBRID_FORMULATION,
         " reaches these values on coarse meshes, at a higher cost per element; to compare the two, or to compare "
         "with another program at a given accuracy, choose it with Parameter ",
         elements::MODEL_FORMULATION_PARAMETER, " = ", elements::MIXED_HYBRID_FORMULATION,
         " (or the element formulation option of the interface) and the geometry declarations of the model"});
    diagnostics.push_back(std::move(note));
}

// A grid point is named when the stresses of the shells of one of its sectors disagree by more than this share of
// the largest of them (the `relative` column of the discontinuity table: output::ShellGridPointStresses)...
constexpr double STRESS_DISCONTINUITY_NOTICE = 0.2;
// ...where that largest stress is at least this share of the largest of the table: a disagreement between stresses
// near zero says nothing.
constexpr double STRESS_DISCONTINUITY_STRESS_SHARE = 0.1;
// The grid points the note names, those of the largest relative discontinuity.
constexpr std::size_t STRESS_DISCONTINUITY_NAMED = 5;

// What the user should know of the stresses at the grid points before reading them: one information when the table of
// their discontinuities (NodeStressDiscontinuityOutput) has grid points where the shells disagree much. It counts
// them, names the worst and says what such a point is: a mesh too coarse for the stress gradient there, or a
// singularity, where no refinement makes the stresses agree. Nothing without the table or without such a point.
void addStressDiscontinuityNote(const std::vector<output::ElementResultTable>& tables,
                                std::vector<base::Diagnostic>& diagnostics)
{
    struct Worst
    {
        std::int32_t gridId = 0;
        double relative = 0.0;
        std::int32_t subcase = 0;
    };
    std::vector<Worst> worst; // one per grid point named by a table, then one per grid point
    for (const output::ElementResultTable& table : tables)
    {
        if (table.elementType != output::SHELL_GRID_POINT_TYPE || table.kind != output::STRESS_DISCONTINUITY_KIND)
            continue;
        const auto columnOf = [&](std::string_view name)
        {
            return static_cast<std::size_t>(std::find(table.components.begin(), table.components.end(), name) -
                                            table.components.begin());
        };
        const std::size_t width = table.componentCount();
        const std::size_t discontinuity = columnOf("vonMises");
        const std::size_t relative = columnOf("relative");
        if (discontinuity == width || relative == width)
            continue;
        // The largest stress of a sector is its discontinuity over its relative value.
        const auto stressOf = [&](std::size_t row)
        {
            const double ratio = table.values[row * width + relative];
            return ratio > 0.0 ? table.values[row * width + discontinuity] / ratio : 0.0;
        };
        double largestStress = 0.0;
        for (std::size_t row = 0; row < table.rowCount(); ++row)
            largestStress = std::max(largestStress, stressOf(row));
        for (std::size_t row = 0; row < table.rowCount(); ++row)
        {
            const double ratio = table.values[row * width + relative];
            if (ratio >= STRESS_DISCONTINUITY_NOTICE &&
                stressOf(row) >= STRESS_DISCONTINUITY_STRESS_SHARE * largestStress)
                worst.push_back({table.ids[row], ratio, table.subcase});
        }
    }
    if (worst.empty())
        return;
    // One entry per grid point, its largest; the grid points by decreasing value.
    std::sort(worst.begin(), worst.end(), [](const Worst& a, const Worst& b)
              { return a.gridId != b.gridId ? a.gridId < b.gridId : a.relative > b.relative; });
    worst.erase(
        std::unique(worst.begin(), worst.end(), [](const Worst& a, const Worst& b) { return a.gridId == b.gridId; }),
        worst.end());
    std::sort(worst.begin(), worst.end(), [](const Worst& a, const Worst& b)
              { return a.relative != b.relative ? a.relative > b.relative : a.gridId < b.gridId; });
    std::string named;
    for (std::size_t i = 0; i < worst.size() && i < STRESS_DISCONTINUITY_NAMED; ++i)
    {
        char percent[32];
        std::snprintf(percent, sizeof percent, "%.0f", 100.0 * worst[i].relative);
        named.append(i == 0 ? "" : ", ")
            .append(std::to_string(worst[i].gridId))
            .append(" (")
            .append(percent)
            .append(" % in subcase ")
            .append(std::to_string(worst[i].subcase))
            .append(")");
    }
    char threshold[32];
    std::snprintf(threshold, sizeof threshold, "%.0f", 100.0 * STRESS_DISCONTINUITY_NOTICE);
    base::Diagnostic note;
    note.severity = base::Severity::Information;
    note.code = "stress-discontinuity";
    note.message = base::concatenate(
        {"at ", std::to_string(worst.size()), " grid point", worst.size() == 1 ? "" : "s",
         " the stresses of the shells around the point differ by more than ", threshold,
         " % of the largest of them (the largest differences at ", named,
         "): the mesh is too coarse for the stress gradient there, or the point is a singularity (a re-entrant "
         "corner, a point load or support, a fastener, the end of a stiffener), where the stresses do not settle as "
         "the mesh is refined. Refine the mesh around these points, or read a nominal stress away from a "
         "singularity; the table of NodeStressDiscontinuityOutput has every value"});
    diagnostics.push_back(std::move(note));
}

// With the discontinuity of each element (ElemStressDiscontinuityOutput), one information with the relative value of
// the model (the table of output::MODEL_DISCONTINUITY_TYPE), that of the subcase where it is the largest.
void addMeshErrorNote(const std::vector<output::ElementResultTable>& tables, std::vector<base::Diagnostic>& diagnostics)
{
    // `relative` is the last column of the one row.
    const auto relativeOf = [](const output::ElementResultTable& table)
    { return table.values[table.componentCount() - 1]; };
    const output::ElementResultTable* largest = nullptr;
    for (const output::ElementResultTable& table : tables)
        if (table.elementType == output::MODEL_DISCONTINUITY_TYPE && table.kind == output::STRESS_DISCONTINUITY_KIND &&
            table.rowCount() == 1 && (largest == nullptr || relativeOf(table) > relativeOf(*largest)))
            largest = &table;
    if (largest == nullptr)
        return;
    char percent[32];
    std::snprintf(percent, sizeof percent, "%.1f", 100.0 * relativeOf(*largest));
    base::Diagnostic note;
    note.severity = base::Severity::Information;
    note.code = "mesh-error";
    note.message = base::concatenate(
        {"the stresses of the elements differ from their smoothed field (the mean at each grid point) by ", percent,
         " % of the stresses, in root mean square over the volume of the elements asked for, in subcase ",
         std::to_string(largest->subcase),
         " (the largest of the subcases). It is an estimate of the error the mesh makes on the stresses as a whole, "
         "not at one point; the elements with the largest vonMises value in the tables of "
         "ElemStressDiscontinuityOutput are those to refine first"});
    diagnostics.push_back(std::move(note));
}

} // namespace

namespace
{

// The snapshot of `snapshot` with its temperature-dependent materials at the temperature of its subcases, or nothing
// when it has none. Throws SolverError naming what this version cannot do with them.
std::optional<input::ModelSnapshot> materialsAtTemperatureOf(const input::ModelSnapshot& snapshot,
                                                             solutions::AnalysisKind kind, base::MemoryBudget& budget,
                                                             std::vector<base::Diagnostic>& diagnostics)
{
    if (!solutions::hasMaterialTemperatures(snapshot) || snapshot.hasMaterialsAtTemperature())
        return std::nullopt;
    base::DiagnosticSink sink;
    const solutions::MaterialTemperaturePlan plan = solutions::planMaterialTemperatures(snapshot, kind, budget, sink);
    solutions::stopOnErrors(sink, "the evaluation of the temperature-dependent materials");
    if (plan.set)
    {
        base::Diagnostic note;
        note.severity = base::Severity::Information;
        note.code = "materials-at-temperature";
        note.card = std::string(solutions::MATERIAL_TEMPERATURE_CARD);
        note.message =
            plan.isUniform
                ? base::concatenate({"the temperature-dependent materials are evaluated at the temperature ",
                                     std::to_string(plan.temperature), " of the temperature set ",
                                     std::to_string(*plan.set), " of the subcases"})
                : base::concatenate({"the temperature-dependent materials are evaluated at the mean temperature of "
                                     "each element, from ",
                                     std::to_string(plan.temperature), " to ", std::to_string(plan.highestTemperature),
                                     " in the temperature set ", std::to_string(*plan.set), " of the subcases"});
        diagnostics.push_back(std::move(note));
    }
    else if (plan.hasTemperatureMaterials)
    {
        base::Diagnostic note;
        note.severity = base::Severity::Information;
        note.code = "materials-at-temperature";
        note.card = std::string(solutions::MATERIAL_TEMPERATURE_CARD);
        note.message =
            "no subcase selects a temperature for the materials (TEMPERATURE(MATERIAL), or "
            "TEMPERATURE(LOAD) in a static analysis): the temperature-dependent materials keep the "
            "constants of their cards";
        diagnostics.push_back(std::move(note));
    }
    return solutions::materialsAtTemperature(snapshot, plan, {});
}

} // namespace

AnalysisOutput runAnalysis(const input::ModelSnapshot& model, Analysis analysis, const AnalysisSettings& settings)
{
    base::Stopwatch watch;
    // The temperature-dependent materials at the temperature of the subcases: the analysis runs on that snapshot.
    std::vector<base::Diagnostic> materialNotes;
    base::MemoryBudget planBudget(budgetBytes(settings));
    const std::optional<input::ModelSnapshot> atTemperature =
        materialsAtTemperatureOf(model, kindOf(analysis), planBudget, materialNotes);
    const input::ModelSnapshot& snapshot = atTemperature ? *atTemperature : model;
    const auto pool = acquireThreadPool(settings.threads);
    // PERFORMANCE: the first static analysis (a trim, for a model with an aerodynamic model) of a model in an element
    // formulation takes the planner its automatic units were made with and runs in its budget, where the model of the
    // formulation reserved what it keeps of its elements: that model is then built once for the cut, the plan and the
    // analysis. The analysis keeps the limit of that budget, which is its own (KeptPlanner::runsInBudgetOf).
    std::shared_ptr<const KeptPlanner> keptPlanner;
    if (analysis == Analysis::Statics)
        keptPlanner = takeKeptPlanner(settings.condensation, solutions::AnalysisKind::Statics, snapshot);
    else if (analysis == Analysis::Aeroelastic)
        keptPlanner = takeKeptPlanner(settings.condensation, solutions::AnalysisKind::StaticAeroelastic, snapshot);
    const bool runsInPlannerBudget = keptPlanner != nullptr &&
                                     keptPlanner->planner.analysisModel().formulation() != nullptr &&
                                     keptPlanner->runsInBudgetOf(settings.memoryBytes);
    auto budget =
        runsInPlannerBudget ? keptPlanner->budget : std::make_shared<base::MemoryBudget>(budgetBytes(settings));
    budget->yieldKeptBlocks();
    refuseSettings(analysis, settings);
    AnalysisOutput output;
    switch (analysis)
    {
    case Analysis::Statics:
        output = runStatics(snapshot, settings, *budget, pool.get(), std::move(keptPlanner));
        break;
    case Analysis::Modes:
        output = runModes(snapshot, settings, *budget, pool.get());
        break;
    case Analysis::Buckling:
        output = runBuckling(snapshot, settings, *budget, pool.get());
        break;
    case Analysis::Aeroelastic:
        output = runTrim(snapshot, settings, *budget, pool.get(), std::move(keptPlanner));
        break;
    }
    addFastenerAuxiliaryPoints(snapshot, output.tables, *budget, output.diagnostics);
    output.diagnostics.insert(output.diagnostics.begin(), materialNotes.begin(), materialNotes.end());
    output.report.threads = pool ? pool->threadCount() : 1;
    output.report.peakBudgetBytes = budget->peak();
    output.report.laminateShear = laminateShearOf(snapshot, settings);
    addLaminateShearNote(output.report.laminateShear, output.diagnostics);
    addFormulationNote(snapshot, output.diagnostics);
    addModelNotes(snapshot, output.diagnostics);
    addStressDiscontinuityNote(output.tables.elementTables, output.diagnostics);
    addMeshErrorNote(output.tables.elementTables, output.diagnostics);
    output.report.seconds = watch.lap();
    output.budget = std::move(budget);
    return output;
}

} // namespace oos::api
