#include "oos/solutions/sol105/BucklingSolution.hpp"

#include "oos/assembly/assemble/DifferentialStiffnessAssembler.hpp"
#include "oos/assembly/assemble/MassAssembler.hpp"
#include "oos/assembly/assemble/NonStructuralMassShares.hpp"
#include "oos/assembly/constraints/FormulationConstraints.hpp"
#include "oos/assembly/constraints/SpcSet.hpp"
#include "oos/assembly/loads/LoadVectorBuilder.hpp"
#include "oos/assembly/loads/TemperatureField.hpp"
#include "oos/assembly/singularities/GridPointSingularities.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/linalg/dense/DenseKernels.hpp"
#include "oos/linalg/eigen/BucklingPencil.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"
#include "oos/output/arrays/OutputPlan.hpp"
#include "oos/output/volume/OutputVolumeEstimate.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/common/ConstrainedSystem.hpp"
#include "oos/solutions/common/EigenSolveSummary.hpp"
#include "oos/solutions/common/EigenvectorScaling.hpp"
#include "oos/solutions/common/ElementEigenSystem.hpp"
#include "oos/solutions/common/FsetOrdering.hpp"
#include "oos/solutions/common/FsetSolver.hpp"
#include "oos/solutions/common/FullPathEigen.hpp"
#include "oos/solutions/common/ModeRecovery.hpp"
#include "oos/solutions/common/RunChecks.hpp"
#include "oos/solutions/sol101/CondensedStatics.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>
#include <optional>
#include <span>
#include <utility>

namespace oos::solutions
{

namespace
{

constexpr double TWO_PI = 6.283185307179586;
// As the static solution: half of the budget left at the recovery for the result tables when no limit is given.
constexpr double OUTPUT_BUDGET_FRACTION = 0.5;
// The column of subcasesTable that gives the static subcase selection (STATSUB) of a subcase.
constexpr const char* STATIC_SUBCASE_COLUMN = "staticSubcaseSelection";

class Stopwatch
{
public:
    double lap()
    {
        const auto now = std::chrono::steady_clock::now();
        const double seconds = std::chrono::duration<double>(now - m_last).count();
        m_last = now;
        return seconds;
    }

private:
    std::chrono::steady_clock::time_point m_last = std::chrono::steady_clock::now();
};

base::Diagnostic subcaseProblem(base::EntityId subcase, base::Severity severity, std::string code, std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.severity = severity;
    diagnostic.code = std::move(code);
    diagnostic.card = "SubcaseStart";
    diagnostic.id = subcase;
    diagnostic.message = std::move(message);
    return diagnostic;
}

base::ProgressCounter* beginStage(ProgressMonitor* monitor, const char* stage, std::uint64_t total)
{
    return monitor == nullptr ? nullptr : &monitor->beginStage(stage, total);
}

// One subcase of the deck with its METHOD and STATSUB (when the Case Control tables give them).
struct DeckSubcase
{
    StaticSubcase subcase;
    std::optional<std::int32_t> method;
    std::optional<std::int32_t> staticSubcase;
};

bool hasPreload(const StaticSubcase& subcase)
{
    return subcase.load.has_value() || subcase.hasInitialStrains();
}

std::optional<std::int32_t> staticSubcaseOf(const input::ModelSnapshot& snapshot, base::EntityId tableId)
{
    if (!snapshot.hasTable(input::TableRole::Subcases))
        return std::nullopt;
    const input::SubcaseTable& table = snapshot.subcases();
    const base::ContractReader& reader = table.reader();
    if (!reader.hasColumn(STATIC_SUBCASE_COLUMN))
        return std::nullopt;
    const std::int64_t row = table.findRow(tableId);
    if (row < 0 || !reader.validity(STATIC_SUBCASE_COLUMN).isValid(row))
        return std::nullopt;
    return reader.values<std::int32_t>(STATIC_SUBCASE_COLUMN, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
}

// The methods and the preload of a buckling subcase.
struct BucklingCase
{
    std::size_t deckIndex = 0;
    std::size_t preloadIndex = 0;
    EigenMethod method;
    output::OutputPlan plan;
};

// The eigenvalue table of the normalised buckling shapes: K-orthonormal vectors scaled by s, φᵀ·K·φ = s² and
// φᵀ·(−K_d)·φ = s²/λ (the "generalised mass" of a buckling shape).
void fillEigenvalueRows(BucklingSolve& solve, const std::vector<double>& eigenvalues)
{
    for (std::size_t mode = 0; mode < eigenvalues.size(); ++mode)
    {
        output::EigenvalueRow row;
        row.mode = static_cast<std::int32_t>(mode + 1);
        row.extractionOrder = row.mode;
        row.eigenvalue = eigenvalues[mode];
        row.radians = std::sqrt(std::abs(row.eigenvalue));
        row.cycles = row.radians / TWO_PI;
        row.generalizedStiffness = solve.scales[mode] * solve.scales[mode];
        row.generalizedMass = row.generalizedStiffness / row.eigenvalue;
        solve.eigenvalues.rows.push_back(row);
    }
}

base::Diagnostic incompleteProblem(base::EntityId subcase, const EigenMethod& method,
                                   const linalg::EigenSolution& solution)
{
    return subcaseProblem(
        subcase, base::Severity::Warning, "eigen-incomplete",
        base::concatenate(
            {"the Lanczos solver reached its limit of shifts before the request of ", method.card, " ",
             std::to_string(method.setId), " was met: ", std::to_string(solution.eigenvalues.size()), " roots found, ",
             std::to_string(solution.verifiedCount),
             " confirmed by the Sturm counts; narrow the range or lower LanczosEigenMethod.desiredModeCount"}));
}

// A buckling analysis that found no load factor: said, since an empty table alone reads as a run that failed. A warning
// for a search without bounds, an information for a range, where none is an answer like another.
base::Diagnostic noRootProblem(base::EntityId subcase, base::EntityId preload, const EigenMethod& method)
{
    const bool isRange = method.lower.has_value() || method.upper.has_value();
    return subcaseProblem(
        subcase, isRange ? base::Severity::Information : base::Severity::Warning, "no-buckling-mode",
        base::concatenate({"no load factor was found in the request of ", method.card, " ",
                           std::to_string(method.setId), ": under the preload of subcase ", std::to_string(preload),
                           " the structure does not buckle there. Check the preload (its loads, its temperatures) and "
                           "the bounds of the method; springs, bushings and fasteners have no differential stiffness"}));
}

// What the condensed buckling solves read and write.
struct CondensedBucklingContext
{
    const input::ModelSnapshot& snapshot;
    const AnalysisModel& model;
    const std::vector<DeckSubcase>& deck;
    const std::vector<BucklingCase>& cases;
    const linalg::DenseKernels& kernels;
    const BucklingOptions& options;
    base::MemoryBudget& budget;
    base::DiagnosticSink& sink;
    BucklingResults& results;
    Stopwatch& watch;
};

// The buckling subcases on the condensed path (Craig-Bampton for SOL 103 and SOL 105): the units
// condensed with their mass for the constraints of the buckling subcases, their fixed-interface modes (the plan's
// count, or the cut-off CB_CUTOFF_FACTOR times the BUCKLING_REFERENCE_MODE_COUNT-th vibration frequency of the
// statically condensed model, buckling asking for no frequency), each unit's differential stiffness from its preload
// displacements projected on its Craig-Bampton basis (never cached), the reduced buckling problem on the interface, the
// shapes recovered on the interface and in the recovered units. The local buckling inside a condensed unit is not seen:
// the units are listed first, in a warning.
void solveCondensed(const CondensedBucklingContext& context)
{
    const assembly::DofMap& dofMap = context.model.dofMap();
    const BucklingOptions& options = context.options;
    base::MemoryBudget& budget = context.budget;
    base::DiagnosticSink& sink = context.sink;
    BucklingResults& results = context.results;
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    {
        std::string units;
        for (const std::int64_t unit : results.uncheckedUnits)
            units.append(units.empty() ? "" : ", ").append(std::to_string(unit));
        base::Diagnostic diagnostic;
        diagnostic.severity = base::Severity::Warning;
        diagnostic.code = "local-buckling-not-checked";
        diagnostic.card = "UNIT";
        diagnostic.message = base::concatenate(
            {"the buckling analysis is condensed (Craig-Bampton): the local buckling of the interior of the condensed "
             "units ",
             units,
             " is not checked (their differential stiffness is reduced on their boundary and fixed-interface modes); "
             "keep a unit full (plan(full=[...])) where its local buckling matters"});
        sink.report(diagnostic);
    }

    // The units with their mass, condensed for the constraints of the buckling subcases (no load pattern).
    const input::ConstraintTable* constraints =
        context.snapshot.hasTable(input::TableRole::Spc) ? &context.snapshot.constraints() : nullptr;
    std::vector<StaticSubcase> subcases; // bounded by the buckling subcases
    std::vector<assembly::SpcSet> spcSets;
    std::vector<std::size_t> solved;
    std::vector<output::OutputPlan> plans;
    spcSets.reserve(context.cases.size());
    for (std::size_t c = 0; c < context.cases.size(); ++c)
    {
        StaticSubcase subcase = context.deck[context.cases[c].deckIndex].subcase;
        subcase.load.reset();
        subcase.dropInitialStrains();
        subcases.push_back(subcase);
        // With the supports the element formulation derives on its edges and faces (none for most).
        spcSets.push_back(assembly::withFormulationSupports(
            assembly::SpcSet(constraints, context.snapshot.findLoads(), dofMap, subcase.spc, std::nullopt, budget,
                             sink),
            dofMap, context.model.formulation(), context.model.layoutKind(), budget, sink));
        solved.push_back(c);
        plans.push_back(context.cases[c].plan);
    }
    stopOnErrors(sink, "the constraints");
    const assembly::LoadVectorBuilder loads(context.model.elementSet(), dofMap, budget);
    CondensedStatics::Inputs inputs;
    inputs.snapshot = &context.snapshot;
    inputs.model = &context.model;
    inputs.plan = options.condensation.get();
    inputs.loads = &loads;
    inputs.subcases = subcases;
    inputs.spcSets = spcSets;
    inputs.solved = solved;
    inputs.plans = plans;
    inputs.recoveredUnits = options.recoveredUnits;
    inputs.recoversDrivenUnits = options.recoversDrivenUnits;
    inputs.alsoRecoveredUnits = options.alsoRecoveredUnits;
    inputs.cache = options.cache;
    inputs.cacheModelTag = options.cacheModelTag;
    inputs.designStamps = options.designStamps;
    inputs.kernels = &context.kernels;
    inputs.pool = options.pool;
    inputs.cancellation = options.cancellation;
    inputs.stage = CondensedStage::Condensation;
    inputs.isCraigBampton = true;
    inputs.plansOnly = options.plansCondensedMemory;
    inputs.isBuckling = true;
    // The modes asked: the largest count of the cases, none counted when one asks every mode of a range.
    bool hasOpenCount = false;
    for (const BucklingCase& item : context.cases)
    {
        const std::size_t count = eigenRequestOf(item.method, AnalysisKind::Buckling).modeCount;
        hasOpenCount = hasOpenCount || count == 0;
        inputs.eigenModeCount = std::max(inputs.eigenModeCount, count);
    }
    if (hasOpenCount)
        inputs.eigenModeCount = 0;
    CondensedStatics condensed(inputs, budget, sink);
    if (options.plansCondensedMemory)
    {
        results.path = AnalysisPath::Condensed;
        results.condensed = condensed.record();
        return;
    }
    std::vector<output::OutputPlan> condensedPlans; // bounded by the buckling subcases
    for (const output::OutputPlan& plan : plans)
        condensedPlans.push_back(condensed.outputPlanOf(plan));
    results.path = AnalysisPath::Condensed;
    results.timings.assembly += context.watch.lap();

    for (std::size_t c = 0; c < context.cases.size(); ++c)
    {
        if (options.cancellation != nullptr)
            options.cancellation->throwIfCancelled();
        const BucklingCase& item = context.cases[c];
        const StaticSubcase& subcase = context.deck[item.deckIndex].subcase;
        const StaticSubcase& preloadSubcase = context.deck[item.preloadIndex].subcase;
        const auto kept =
            std::find_if(results.preload.keptDisplacements.begin(), results.preload.keptDisplacements.end(),
                         [&](const KeptDisplacements& entry) { return entry.subcase == preloadSubcase.label; });
        if (kept == results.preload.keptDisplacements.end())
            throw std::logic_error("BucklingSolution: the static solution did not keep the preload displacements");

        base::ProgressCounter* progress = beginStage(options.monitor, "assembly", 1);
        CondensedStatics::GroupInputs groupInputs;
        groupInputs.constraintSet = static_cast<std::int32_t>(c);
        groupInputs.spc = &spcSets[c];
        groupInputs.selection =
            ConstraintSelection{subcase.label, subcase.spc, subcase.mpc, std::nullopt, subcase.contact};
        groupInputs.singularity = assembly::SingularityOptions::fromParams(context.model.params(), subcase.label, sink);
        linalg::LanczosOptions lanczos;
        if (item.method.blockSize > 0)
            lanczos.blockSize = item.method.blockSize;
        lanczos.control.cancellation = options.cancellation;
        // The frequency scale of the assembly for the cut-off: its lowest vibration roots, statically condensed.
        linalg::EigenRequest reference;
        reference.modeCount = CondensedStatics::BUCKLING_REFERENCE_MODE_COUNT;
        CraigBamptonRecord record;
        linalg::LanczosOptions referenceLanczos;
        referenceLanczos.control.cancellation = options.cancellation;
        const reduction::ModeRequest modeRequest = condensed.chooseModeRequest(
            groupInputs, reference, referenceLanczos, record, budget, sink, options.cutoffFactor);
        condensed.reduceModes(modeRequest, record, true, budget, sink);
        // The preload's initial strains (its temperatures and element deformations), subtracted from the
        // element forces K_d is made of.
        const std::unique_ptr<assembly::TemperatureField> temperatures =
            initialStrainsOf(context.snapshot, context.model.index().points(), preloadSubcase, budget, sink);
        if (progress != nullptr)
            progress->advance();
        results.timings.assembly += context.watch.lap();

        CondensedStatics::EigenGroupInputs eigen;
        eigen.group = groupInputs;
        eigen.request = eigenRequestOf(item.method, AnalysisKind::Buckling);
        eigen.lanczos = lanczos;
        eigen.lanczos.control.progress = beginStage(options.monitor, "eigenvalues", eigen.request.modeCount);
        eigen.isBuckling = true;
        eigen.preload = kept->values.span();
        eigen.temperatures = temperatures ? &temperatures->temperatures() : nullptr;
        const CondensedStatics::EigenGroup solvedGroup = condensed.solveEigenGroup(eigen, budget, sink);
        if (!solvedGroup.singularityTable.empty())
            results.singularityTables.push_back(solvedGroup.singularityTable);
        results.timings.eigenvalues += context.watch.lap();

        const linalg::EigenSolution& solution = solvedGroup.solution;
        BucklingSolve solve;
        solve.subcase = subcase.label;
        solve.preloadSubcase = preloadSubcase.label;
        solve.method = item.method;
        solve.eigenvalues.subcase = subcase.label;
        solve.eigenvalues.analysis = "buckling";
        solve.analysisSetSize = solvedGroup.equationCount;
        solve.modalCoordinateCount = solvedGroup.modalCoordinateCount;
        results.largestAnalysisSetSize = std::max(results.largestAnalysisSetSize, solve.analysisSetSize);
        if (!solution.isComplete)
            sink.report(incompleteProblem(subcase.label, item.method, solution));
        else if (solution.eigenvalues.empty())
            sink.report(noRootProblem(subcase.label, preloadSubcase.label, item.method));
        CondensedStatics::ModeVectors vectors = condensed.recoverModes(solvedGroup, budget);
        solve.scales = scaleEigenvectorsOnSet(vectors.vectors, vectors.isAnalysisSet.span(), item.method, dofMap, sink);
        solve.shifts = solution.shifts;
        solve.factorisationCount = solution.factorisationCount;
        solve.verifiedCount = solution.verifiedCount;
        solve.isComplete = solution.isComplete;
        fillEigenvalueRows(solve, solution.eigenvalues);
        solve.eigenvalues.solveSummary = eigenSolveSummaryOf(solution);
        const std::size_t modes = solution.eigenvalues.size();
        output::OutputVolumeEstimate estimate(context.model.elementSet(), dofMap);
        for (std::size_t mode = 0; mode < modes; ++mode)
            estimate.addCase(condensedPlans[c], false, [](const std::string&) { return true; });
        estimate.requireWithin(options.outputLimitBytes.value_or(
            static_cast<std::uint64_t>(OUTPUT_BUDGET_FRACTION * static_cast<double>(budget.available()))));
        progress = beginStage(options.monitor, "recovery", modes);
        const ModeRecovery recovery(context.model, "buckling", options.recoveryRangeElements,
                                    options.isRecoveredCaseByCase);
        // The strain energies of every shape at once (ModeRecovery::strainEnergyTables), then each shape's tables.
        std::vector<std::vector<output::ElementResultTable>> energies = recovery.strainEnergyTables(
            subcase.label, condensedPlans[c], vectors.vectors.view(), budget, options.pool, options.cancellation);
        std::vector<std::vector<output::ElementResultTable>> elementTables = recovery.elementTables(
            subcase.label, condensedPlans[c], vectors.vectors.view(), budget, options.pool, options.cancellation);
        for (std::size_t mode = 0; mode < modes; ++mode)
        {
            if (options.cancellation != nullptr)
                options.cancellation->throwIfCancelled();
            recovery.recover(
                subcase.label, condensedPlans[c], std::span<const double>(&vectors.vectors(0, mode), gSize),
                static_cast<std::int32_t>(mode + 1), solution.eigenvalues[mode], nullptr, solution.eigenvalues[mode],
                budget, options.pool, options.cancellation, results.preload.arrays,
                energies.empty() ? nullptr : &energies[mode], elementTables.empty() ? nullptr : &elementTables[mode]);
            if (progress != nullptr)
                progress->advance();
        }
        solve.eigenvectors = std::move(vectors.vectors);
        results.timings.recovery += context.watch.lap();
        results.solves.push_back(std::move(solve));
    }
    results.condensed = condensed.record();
}

} // namespace

BucklingResults BucklingSolution::run(base::MemoryBudget& budget) const
{
    const input::ModelSnapshot& snapshot = *m_snapshot;
    const base::CancellationToken* cancellation = m_options.cancellation;
    base::ThreadPool* pool = m_options.pool;
    BucklingResults results;
    Stopwatch watch;
    base::DiagnosticSink sink;

    // The checks, the model, the differential stiffness of every element, the subcases.
    AnalysisModelOptions modelOptions;
    modelOptions.index = m_options.snapshotIndex;
    const AnalysisKind analysis =
        m_options.trimPreloads.empty() ? AnalysisKind::Buckling : AnalysisKind::TrimPreloadedBuckling;
    const AnalysisModel model(snapshot, analysis, budget, pool, cancellation, sink, modelOptions);
    const assembly::DofMap& dofMap = model.dofMap();
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    const assembly::DifferentialStiffnessAssembler differential(model.elementSet(), dofMap);
    differential.check(sink);
    std::vector<DeckSubcase> deck; // bounded by the subcases of the deck
    for (const StaticSubcase& subcase : staticSubcasesOf(snapshot, {}, sink))
    {
        DeckSubcase entry{subcase, std::nullopt, staticSubcaseOf(snapshot, subcase.tableId)};
        if (snapshot.hasTable(input::TableRole::Subcases) && !subcase.isCombination)
            entry.method = snapshot.subcases().selectedSet(subcase.tableId, "method");
        deck.push_back(std::move(entry));
    }
    const bool hasMethods =
        std::any_of(deck.begin(), deck.end(), [](const DeckSubcase& entry) { return entry.method.has_value(); });
    // The buckling subcases: those with METHOD; with a method given by the caller and no METHOD in the deck, every
    // SUBCASE with a preload of its own.
    std::vector<std::size_t> buckling; // indices into deck
    for (std::size_t d = 0; d < deck.size(); ++d)
    {
        const DeckSubcase& entry = deck[d];
        const bool isBuckling = entry.method.has_value() || (!hasMethods && m_options.method &&
                                                             !entry.subcase.isCombination && hasPreload(entry.subcase));
        if (!isBuckling)
            continue;
        if (!m_options.subcases.empty() && std::find(m_options.subcases.begin(), m_options.subcases.end(),
                                                     entry.subcase.label) == m_options.subcases.end())
            continue;
        buckling.push_back(d);
    }
    for (const base::EntityId asked : m_options.subcases)
        if (std::none_of(buckling.begin(), buckling.end(),
                         [&](std::size_t d) { return deck[d].subcase.label == asked; }))
            throw std::invalid_argument(base::concatenate(
                {"subcases: expected buckling subcases of the Case Control (a subcase with "
                 "EigenMethodSelection), found ",
                 std::to_string(asked),
                 "; ask for one of the subcases that select an LanczosEigenMethod or BucklingEigenMethod"}));
    if (buckling.empty())
        sink.report(subcaseProblem(deck.empty() ? 1 : deck.front().subcase.label, base::Severity::Error,
                                   "missing-method",
                                   "expected a buckling subcase (EigenMethodSelection = the set ID of an "
                                   "LanczosEigenMethod or BucklingEigenMethod card), found none; add "
                                   "EigenMethodSelection to the Case Control"));

    // The first static subcase of the deck (the first subcase that is not an eigenvalue subcase nor a combination): the
    // preload of every buckling subcase that names none. Only in a deck that marks its buckling subcases with METHOD:
    // with the caller's method and no METHOD in the deck, the buckling subcases are the subcases with a preload of
    // their own (above), each its own preload.
    std::optional<std::size_t> firstStatic;
    for (std::size_t d = 0; hasMethods && d < deck.size() && !firstStatic; ++d)
        if (!deck[d].method && !deck[d].subcase.isCombination)
            firstStatic = d;

    // The methods and the preload of each buckling subcase.
    std::vector<BucklingCase> cases; // bounded by the subcases
    for (const std::size_t d : buckling)
    {
        const DeckSubcase& entry = deck[d];
        BucklingCase item;
        item.deckIndex = d;
        if (m_options.method)
            item.method = *m_options.method;
        else if (const std::optional<EigenMethod> method =
                     readEigenMethod(snapshot, *entry.method, AnalysisKind::Buckling, entry.subcase.label, sink))
            item.method = *method;
        else
            continue;
        std::optional<std::size_t> preload;
        if (entry.staticSubcase)
        {
            for (std::size_t p = 0; p < deck.size(); ++p)
                if (deck[p].subcase.label == *entry.staticSubcase && !deck[p].subcase.isCombination)
                    preload = p;
            if (!preload)
                sink.report(
                    subcaseProblem(entry.subcase.label, base::Severity::Error, "unknown-static-subcase",
                                   base::concatenate({"StaticSubcaseSelection = ", std::to_string(*entry.staticSubcase),
                                                      " names no static subcase of the deck; correct it"})));
        }
        // Without a StaticSubcaseSelection: the first static subcase of the deck, whatever the selections the buckling
        // subcase has itself (a load of the global section reaches every subcase, and would make each buckling subcase
        // its own preload, under its own constraints). A deck without a static subcase (one subcase with the load and
        // the method) is its own preload.
        else if (firstStatic)
            preload = firstStatic;
        else if (hasPreload(entry.subcase) || m_options.trimPreloads.contains(entry.subcase.label))
            preload = d;
        if (!preload)
        {
            if (!entry.staticSubcase)
                sink.report(subcaseProblem(entry.subcase.label, base::Severity::Error, "missing-preload",
                                           "a buckling subcase needs a static preload: a static subcase of the deck "
                                           "(the first one, or the one StaticSubcaseSelection names), or a "
                                           "StaticLoadSelection (or TemperatureSelection(LOAD)) in the subcase itself "
                                           "when the deck has no static subcase; add one"));
            continue;
        }
        if (m_options.requiredPreload && deck[*preload].subcase.label != *m_options.requiredPreload)
            throw std::invalid_argument("the buckling subcase selects a different static preload subcase");
        item.preloadIndex = *preload;
        item.plan = output::OutputPlan::forSubcase(snapshot, entry.subcase.tableId, sink, m_options.cornerResults);
        item.plan.addRequired(m_options.requiredOutputs);
        if (item.plan.of(output::OutputKind::AppliedLoads).isRequested ||
            item.plan.of(output::OutputKind::GridPointForces).isRequested)
            sink.report(subcaseProblem(entry.subcase.label, base::Severity::Information, "output-not-produced",
                                       "AppliedLoadOutput and NodeForceOutput give their tables "
                                       "for the static preload only (a buckling "
                                       "shape has no applied load; the grid point force balance of the shapes is not "
                                       "produced by this version)"));
        cases.push_back(std::move(item));
    }
    if (m_options.refusesSelectedMassSets)
        for (const DeckSubcase& entry : deck)
            refuseSelectedMassSets(std::span<const StaticSubcase>(&entry.subcase, 1),
                                   "the buckling analyses of a design problem, whose derivatives do not take it",
                                   sink);
    stopOnErrors(sink, "the buckling solution");

    // The static subcases: every subcase without METHOD, and the buckling subcases that are their own preload. The
    // design layer gives the options of its responses (BucklingOptions::preloadOptions).
    StaticOptions staticOptions = m_options.preloadOptions.value_or(StaticOptions{});
    staticOptions.subcases.clear();
    for (std::size_t d = 0; d < deck.size(); ++d)
    {
        const bool isOwnPreload = std::any_of(cases.begin(), cases.end(), [d](const BucklingCase& item)
                                              { return item.preloadIndex == d && item.deckIndex == d; });
        if ((!deck[d].method || isOwnPreload) && !m_options.trimPreloads.contains(deck[d].subcase.label))
            staticOptions.subcases.push_back(deck[d].subcase.label);
    }
    for (const BucklingCase& item : cases)
        if (std::find(staticOptions.keptDisplacements.begin(), staticOptions.keptDisplacements.end(),
                      deck[item.preloadIndex].subcase.label) == staticOptions.keptDisplacements.end())
            staticOptions.keptDisplacements.push_back(deck[item.preloadIndex].subcase.label);
    staticOptions.pool = pool;
    staticOptions.cornerResults = m_options.cornerResults;
    staticOptions.kernel = m_options.kernel;
    staticOptions.cancellation = cancellation;
    staticOptions.monitor = m_options.monitor;
    staticOptions.analysis = analysis;
    staticOptions.recoveryRangeElements = m_options.recoveryRangeElements;
    staticOptions.structures = m_options.structures;
    // The condensed path: the preload on it too, every unit recovered (each unit's differential stiffness
    // is computed from its own displacements), the units statically condensed (the static keys of the cache).
    const bool isCondensedPath = m_options.condensation && !m_options.condensation->isFullPath();
    staticOptions.condensation = nullptr; // the buckling solution's own path decides the preload's
    if (isCondensedPath)
    {
        staticOptions.condensation = m_options.condensation;
        std::vector<std::int64_t> everyUnit; // bounded by the units
        for (const reduction::UnitPlan& unit : m_options.condensation->units())
            if (unit.decision == reduction::UnitDecision::Condensed)
            {
                everyUnit.push_back(unit.unitId);
                results.uncheckedUnits.push_back(unit.unitId);
            }
        staticOptions.recoveredUnits = everyUnit;
        staticOptions.cache = m_options.cache;
        staticOptions.snapshotIndex = m_options.snapshotIndex;
        staticOptions.cacheModelTag = m_options.cacheModelTag;
        staticOptions.designStamps = m_options.designStamps;
        if (m_options.plansCondensedMemory)
            staticOptions.condensedStage = CondensedStage::MemoryPlan;
    }
    // PERFORMANCE: on the full path too the preload takes the index of this model, with what it computed once (the
    // model of a formulation with unknowns on edges and faces, and the element kernels it keeps): the preload built
    // them a second time. Measured on hexahedra of MixedHybridFormulation of degree 4 (WebAssembly): 125 of them on
    // eight threads from 61.6 s to 51.8 s and from 2.1 GB to 2.0 GB of memory, 27 of them on one thread from 9.9 s to
    // 8.9 s.
    if (staticOptions.snapshotIndex == nullptr)
        staticOptions.snapshotIndex = model.sharedIndex();
    results.timings.assembly += watch.lap();
    if (!staticOptions.subcases.empty())
        results.preload = StaticSolution(snapshot, staticOptions).run(budget);
    for (const auto& [label, displacements] : m_options.trimPreloads)
    {
        if (std::none_of(cases.begin(), cases.end(),
                         [&](const BucklingCase& item) { return deck[item.preloadIndex].subcase.label == label; }))
            continue;
        if (displacements.size() != gSize)
            throw std::invalid_argument("trim preload and buckling problem have different DOF layouts");
        base::BudgetedBuffer<double> kept(budget, gSize, "buckling trim preload");
        std::copy(displacements.begin(), displacements.end(), kept.data());
        results.preload.keptDisplacements.push_back({label, std::move(kept)});
    }
    results.timings.preload += watch.lap();

    const linalg::DenseKernels kernels(m_options.kernel, linalg::DenseKernelOptions{pool});
    if (isCondensedPath)
    {
        solveCondensed(
            CondensedBucklingContext{snapshot, model, deck, cases, kernels, m_options, budget, sink, results, watch});
        results.diagnostics = sink.diagnostics();
        return results;
    }
    for (const BucklingCase& item : cases)
    {
        if (cancellation != nullptr)
            cancellation->throwIfCancelled();
        const StaticSubcase& subcase = deck[item.deckIndex].subcase;
        const StaticSubcase& preloadSubcase = deck[item.preloadIndex].subcase;
        const auto kept =
            std::find_if(results.preload.keptDisplacements.begin(), results.preload.keptDisplacements.end(),
                         [&](const KeptDisplacements& entry) { return entry.subcase == preloadSubcase.label; });
        if (kept == results.preload.keptDisplacements.end())
            throw std::logic_error("BucklingSolution: the static solution did not keep the preload displacements");

        // K of the buckling subcase's constraints, K_d of the preload, both on the pattern of K, reduced to the n set.
        base::ProgressCounter* progress = beginStage(m_options.monitor, "assembly", 1);
        const ConstraintSelection selection{subcase.label, subcase.spc, subcase.mpc, std::nullopt, subcase.contact};
        // The preload's initial strains (its temperatures and element deformations), subtracted from the
        // element forces K_d is made of.
        const std::unique_ptr<assembly::TemperatureField> temperatures =
            initialStrainsOf(snapshot, model.index().points(), preloadSubcase, budget, sink);
        const bool isSubstructuring = m_options.eigenSolver.solver == EigenSolver::Substructuring;
        // multilevel substructuring and the factor out of core take their pencil from the elements: no
        // matrix of the analysis set assembled, K_d made element by element from the preload's displacements; the SPC
        // and MPC forces (Kgg·φ) are not produced there.
        const bool isFromElements = (isSubstructuring || m_options.eigenSolver.solver == EigenSolver::OutOfCore) &&
                                    m_options.eigenSolver.pencil == EigenPencil::Elements;
        output::OutputPlan plan = item.plan;
        std::unique_ptr<ElementEigenSystem> elementSystem;
        std::unique_ptr<ConstrainedSystem> assembledSystem;
        if (isFromElements)
        {
            ElementEigenSystem::Inputs inputs;
            inputs.model = &model;
            inputs.selection = selection;
            inputs.thresholds = orderingThresholdsOf(m_options.eigenSolver);
            inputs.transform = linalg::SpectralTransform::Buckling;
            inputs.nonStructuralMass = subcase.nonStructuralMass;
            inputs.preloadDisplacements = kept->values.span();
            inputs.preloadTemperatures = temperatures ? &temperatures->temperatures() : nullptr;
            inputs.pool = pool;
            inputs.cancellation = cancellation;
            elementSystem = std::make_unique<ElementEigenSystem>(inputs, budget, sink);
            for (const output::OutputKind kind : {output::OutputKind::SpcForces, output::OutputKind::MpcForces})
                if (plan.of(kind).isRequested)
                {
                    sink.report(subcaseProblem(
                        subcase.label, base::Severity::Information, "output-not-produced",
                        base::concatenate({output::requestNameOf(kind),
                                           " of the buckling shapes is not produced on the pencil from the elements "
                                           "(no Kgg is assembled); choose the assembled pencil (the assembled "
                                           "matrices) for them"})));
                    plan.setRequest(kind, output::OutputRequestPlan{});
                }
        }
        else
        {
            ConstrainedSystemOptions systemOptions;
            systemOptions.structures = m_options.structures;
            assembledSystem =
                std::make_unique<ConstrainedSystem>(model, selection, budget, pool, cancellation, sink, systemOptions);
        }
        const ConstrainedSystem& system = isFromElements ? elementSystem->system() : *assembledSystem;
        if (!system.singularityTable().empty())
            results.singularityTables.push_back(system.singularityTable());
        std::optional<linalg::BlockSparseMatrix> kdnn;
        if (!isFromElements)
        {
            // Assembled on the g set, then brought to the n set in place: nothing reads Kdgg afterwards (the forces
            // of a buckling shape are those of Kgg·φ alone), so no block of it is saved.
            kdnn.emplace(system.pattern(), budget, "differential stiffness");
            differential.assemble(kept->values.span(), temperatures ? &temperatures->temperatures() : nullptr, *kdnn,
                                  pool, cancellation);
            system.reduce(*kdnn);
        }
        // multilevel substructuring orders with supernodes of at most 256 columns (its separators' dense pencils): an
        // ordering of its own.
        const std::shared_ptr<const FsetOrdering> sharedOrdering =
            isFromElements ? std::shared_ptr<const FsetOrdering>(&elementSystem->ordering(), [](const FsetOrdering*) {})
            : isSubstructuring
                ? std::make_shared<const FsetOrdering>(system.graph(), dofMap, system.solveSets(), assembly::DofSet::F,
                                                       linalg::OrderingMethod::Automatic, budget, pool, cancellation,
                                                       orderingThresholdsOf(m_options.eigenSolver))
                : orderingOf(m_options.structures, system.graph(), dofMap, system.solveSets(), assembly::DofSet::F,
                             linalg::OrderingMethod::Automatic, budget, pool, cancellation);
        const FsetOrdering& ordering = *sharedOrdering;
        if (progress != nullptr)
            progress->advance();
        results.timings.assembly += watch.lap();
        if (isSubstructuring)
            results.path = AnalysisPath::Substructuring;
        else if (m_options.eigenSolver.solver == EigenSolver::OutOfCore)
            results.path = AnalysisPath::OutOfCore;

        BucklingSolve solve;
        solve.subcase = subcase.label;
        solve.preloadSubcase = preloadSubcase.label;
        solve.method = item.method;
        solve.eigenvalues.subcase = subcase.label;
        solve.eigenvalues.analysis = "buckling";
        solve.analysisSetSize = ordering.equationCount();
        results.largestAnalysisSetSize = std::max(results.largestAnalysisSetSize, solve.analysisSetSize);
        if (ordering.equationCount() == 0)
        {
            sink.report(subcaseProblem(subcase.label, base::Severity::Warning, "no-free-dof",
                                       "every DOF is constrained: the analysis set is empty and there is no "
                                       "buckling mode"));
            results.solves.push_back(std::move(solve));
            continue;
        }
        const linalg::DofSelection& dofs = ordering.selection();
        // The block Lanczos solver in memory reads K and K_d in their node blocks (BucklingPencil): no scalar copy
        // of either is made. The other solvers on the assembled pencil take the scalar matrices.
        const bool isInBlocks = !isFromElements && m_options.eigenSolver.solver == EigenSolver::Lanczos;
        std::optional<linalg::SymmetricCsc> stiffness;
        std::optional<linalg::SymmetricCsc> differentialStiffness;
        if (!isFromElements && !isInBlocks)
        {
            stiffness.emplace(linalg::SymmetricCsc::fromBlocks(system.knn(), dofs, budget, pool));
            differentialStiffness.emplace(linalg::SymmetricCsc::fromBlocks(*kdnn, dofs, budget, pool));
            // The analysis set's differential stiffness is made: the n-set one is not read again, and the solve needs
            // the room.
            kdnn.reset();
        }
        // multilevel substructuring takes its basis from the vibration modes of (K, M): the mass of the analysis set; a
        // model without mass keeps the nodes' own buckling modes, said in an information diagnostic.
        std::optional<linalg::SymmetricCsc> mass;
        const bool hasNoMass = isSubstructuring && isFromElements && !elementSystem->pencil()->hasMassSource();
        if (isSubstructuring && !isFromElements)
        {
            linalg::BlockSparseMatrix mnn(system.pattern(), budget, "mass");
            {
                // The mass of the basis of the substructuring, with the set the subcase selects, if any.
                const assembly::NonStructuralMassShares shares(model.elementSet(), subcase.nonStructuralMass, budget,
                                                               sink);
                stopOnErrors(sink, "the selected non-structural mass");
                assembly::MassAssembler(model.elementSet(), dofMap, shares,
                                        assembly::MassAssemblyOptions::fromParams(model.params(), subcase.label, sink))
                    .assemble(mnn, pool, cancellation);
            }
            system.reduce(mnn);
            mass.emplace(linalg::SymmetricCsc::fromBlocks(mnn, dofs, budget, pool));
            const std::span<const double> values = mass->values();
            if (std::all_of(values.begin(), values.end(), [](double value) { return value == 0.0; }))
                mass.reset();
        }
        if (isSubstructuring && (hasNoMass || (!isFromElements && !mass)))
            sink.report(
                subcaseProblem(subcase.label, base::Severity::Information, "substructuring-buckling-basis",
                               "Substructuring: the analysis set has no mass, so its basis is the units' own buckling "
                               "modes (local, of "
                               "percent-level accuracy) instead of their vibration modes; give the model its mass "
                               "(IsoMat IsoMat.density, PointMassInertia) for the vibration basis, or use the factor "
                               "out of core for the exact "
                               "load factors"));
        linalg::FactorOptions factorOptions;
        factorOptions.equationNamer = [&dofMap, &dofs](std::int32_t equation)
        { return equationName(dofMap, static_cast<base::DofIndex>(dofs.dofOfEquation(equation))); };
        factorOptions.cancellation = cancellation;
        const linalg::EigenRequest request = eigenRequestOf(item.method, AnalysisKind::Buckling);
        linalg::LanczosOptions lanczos;
        if (item.method.blockSize > 0)
            lanczos.blockSize = item.method.blockSize;
        lanczos.control.cancellation = cancellation;
        lanczos.control.progress = beginStage(m_options.monitor, "eigenvalues", request.modeCount);
        FullPathEigen eigen =
            isFromElements ? solveFullPathEigen(m_options.eigenSolver, ordering.symbolic(), *elementSystem->pencil(),
                                                elementSystem->productBytes(lanczos.blockSize),
                                                linalg::SpectralTransform::Buckling, request, lanczos, factorOptions,
                                                kernels, budget)
            : isInBlocks ? solveFullPathBuckling(ordering.symbolic(), system.knn(), *kdnn, dofs, request, lanczos,
                                                 factorOptions, kernels, budget)
                         : solveFullPathEigen(m_options.eigenSolver, ordering.symbolic(), *stiffness,
                                              *differentialStiffness, linalg::SpectralTransform::Buckling, request,
                                              lanczos, factorOptions, kernels, budget, mass ? &*mass : nullptr);
        // The differential stiffness is not read again (the recovery of the shapes takes Kgg alone).
        kdnn.reset();
        if (isSubstructuring || m_options.eigenSolver.solver == EigenSolver::OutOfCore)
            results.eigenPencil = isFromElements ? "elements" : "assembled";
        linalg::EigenSolution solution = std::move(eigen.solution);
        if (eigen.substructuring)
            results.substructuring = std::move(eigen.substructuring);
        if (eigen.outOfCore)
            results.outOfCore = std::move(eigen.outOfCore);
        results.timings.eigenvalues += watch.lap();

        // The normalisation, the eigenvalue table, the output volume, the tables of the shapes.
        solve.scales = scaleEigenvectors(solution.eigenvectors, item.method, dofMap, dofs, sink);
        solve.shifts = solution.shifts;
        solve.factorisationCount = solution.factorisationCount;
        solve.verifiedCount = solution.verifiedCount;
        solve.isComplete = solution.isComplete;
        if (!solution.isComplete)
            sink.report(incompleteProblem(subcase.label, item.method, solution));
        else if (solution.eigenvalues.empty())
            sink.report(noRootProblem(subcase.label, preloadSubcase.label, item.method));
        const std::size_t modes = solution.eigenvalues.size();
        fillEigenvalueRows(solve, solution.eigenvalues);
        solve.eigenvalues.solveSummary = eigenSolveSummaryOf(solution);
        output::OutputVolumeEstimate estimate(model.elementSet(), dofMap);
        for (std::size_t mode = 0; mode < modes; ++mode)
            estimate.addCase(plan, system.gm().rowCount() > 0, [](const std::string&) { return true; });
        estimate.requireWithin(m_options.outputLimitBytes.value_or(
            static_cast<std::uint64_t>(OUTPUT_BUDGET_FRACTION * static_cast<double>(budget.available()))));

        progress = beginStage(m_options.monitor, "recovery", modes);
        const ModeRecovery recovery(model, system, "buckling", m_options.recoveryRangeElements,
                                    m_options.isRecoveredCaseByCase);
        solve.eigenvectors = linalg::DenseMatrix(budget, gSize, modes, "buckling shapes");
        for (std::size_t mode = 0; mode < modes; ++mode)
        {
            if (cancellation != nullptr)
                cancellation->throwIfCancelled();
            const base::BudgetedBuffer<double> modeG = recovery.expand(solution.eigenvectors, mode, dofs, budget);
            std::copy(modeG.data(), modeG.data() + gSize, &solve.eigenvectors(0, mode));
        }
        // The strain energies of every shape at once (ModeRecovery::strainEnergyTables), then each shape's tables.
        std::vector<std::vector<output::ElementResultTable>> energies =
            recovery.strainEnergyTables(subcase.label, plan, solve.eigenvectors.view(), budget, pool, cancellation);
        std::vector<std::vector<output::ElementResultTable>> elementTables =
            recovery.elementTables(subcase.label, plan, solve.eigenvectors.view(), budget, pool, cancellation);
        for (std::size_t mode = 0; mode < modes; ++mode)
        {
            if (cancellation != nullptr)
                cancellation->throwIfCancelled();
            const std::span<const double> modeG(&solve.eigenvectors(0, mode), gSize);
            // The SPC and MPC forces of a buckling shape are those of Kgg·φ alone (ModeRecovery class comment).
            recovery.recover(subcase.label, plan, modeG, static_cast<std::int32_t>(mode + 1),
                             solution.eigenvalues[mode], nullptr, 0.0, budget, pool, cancellation,
                             results.preload.arrays, energies.empty() ? nullptr : &energies[mode],
                             elementTables.empty() ? nullptr : &elementTables[mode]);
            if (progress != nullptr)
                progress->advance();
        }
        results.timings.recovery += watch.lap();
        results.solves.push_back(std::move(solve));
    }
    results.diagnostics = sink.diagnostics();
    return results;
}

} // namespace oos::solutions
