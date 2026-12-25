#include "oos/solutions/sol103/ModesSolution.hpp"

#include "oos/assembly/assemble/DifferentialStiffnessAssembler.hpp"
#include "oos/assembly/assemble/MassAssembler.hpp"
#include "oos/assembly/assemble/NonStructuralMassShares.hpp"
#include "oos/assembly/assemble/ParamLookup.hpp"
#include "oos/assembly/constraints/FormulationConstraints.hpp"
#include "oos/assembly/constraints/SpcSet.hpp"
#include "oos/assembly/loads/LoadVectorBuilder.hpp"
#include "oos/assembly/relief/InertiaRelief.hpp"
#include "oos/assembly/relief/RigidBodyModes.hpp"
#include "oos/assembly/singularities/GridPointSingularities.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/OperationCancelledError.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/elements/bars_beams/BarTorsionalInertia.hpp"
#include "oos/linalg/dense/DenseKernels.hpp"
#include "oos/linalg/eigen/SparsePencil.hpp"
#include "oos/linalg/sparse/OriginalMatrix.hpp"
#include "oos/linalg/sparse/OwnedBlocks.hpp"
#include "oos/linalg/sparse/SavedBlocks.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"
#include "oos/output/arrays/OutputPlan.hpp"
#include "oos/output/diagnostics/SubcaseChecks.hpp"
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
#include "oos/solutions/common/StabilisationEnergy.hpp"
#include "oos/solutions/sol101/EigenPreloads.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <optional>
#include <utility>

namespace oos::solutions
{

namespace
{

// 2π: cycles per unit time from radians per unit time.
constexpr double TWO_PI = 6.283185307179586;
// The share of the memory budget left when the recovery starts that the result tables may take when the caller gives
// no limit (as the static solution).
constexpr double OUTPUT_BUDGET_FRACTION = 0.5;
// PARAM WeightReferenceNode: −1 (the default) no grid point weight generator; 0 about the origin; a grid point about
// it.
constexpr std::int32_t NO_WEIGHT_REFERENCE_NODE = -1;
constexpr std::size_t RIGID_MODES = 6;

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

// One subcase of the analysis with its method and outputs.
struct ModalSubcase
{
    StaticSubcase subcase;
    EigenMethod method;
    output::OutputPlan plan;
    std::size_t modeCount = 1; // the modes it takes in its solve, ModeRepetition (1 without one)
    // The static subcase whose differential stiffness is added to its stiffness, K + K_d (a prestressed structure).
    std::optional<StaticSubcase> preload;

    [[nodiscard]] std::optional<base::EntityId> preloadLabel() const
    {
        return preload ? std::optional<base::EntityId>(preload->label) : std::nullopt;
    }
};

// One solve per constraint set, method, selected non-structural mass set (another mass, other modes) and prestress.
bool isSameSolve(const ModalSubcase& left, const ModalSubcase& right)
{
    return left.subcase.spc == right.subcase.spc && left.subcase.mpc == right.subcase.mpc &&
           left.subcase.contact == right.subcase.contact && left.method.card == right.method.card &&
           left.method.setId == right.method.setId &&
           left.subcase.nonStructuralMass == right.subcase.nonStructuralMass &&
           left.preloadLabel() == right.preloadLabel();
}

// The modal effective mass of the modes: with D_a the six
// rigid-body motions of the analysis-set DOFs about the reference point and M_aa the analysis-set mass,
//     p_ij = φ_iᵀ·M_aa·D_j,   Γ_ij = p_ij / m_i,   M_eff,ij = p_ij² / m_i,   m_i = φ_iᵀ·M_aa·φ_i,
// the effective mass matrix Σ_i p_ijp_ik / m_i, the effective weights M_eff,ij / WeightToMass, and the fractions
// M_eff,ij / (Dᵀ·M_aa·D)_jj. With every mode of the analysis set the effective mass matrix is the rigid-body mass
// (Σ_i φ_i·φ_iᵀ·M / m_i is the identity on the range of M).
output::ModalEffectiveMassTable modalEffectiveMassOf(
    base::EntityId subcase, std::int32_t referencePoint, base::Vec3 referencePosition, const AnalysisModel& model,
    const linalg::DofSelection& selection, const linalg::SymmetricCsc& mass, const linalg::DenseMatrix& vectors,
    const std::vector<double>& eigenvalues, const std::vector<double>& scales, double weightToMass,
    base::MemoryBudget& budget, base::ThreadPool* pool)
{
    const std::size_t equations = vectors.rows();
    const assembly::RigidBodyModes rigid(model.dofMap(), referencePosition, budget);
    linalg::DenseMatrix motions(budget, equations, RIGID_MODES, "MEFFMASS rigid motions");
    for (std::size_t e = 0; e < equations; ++e)
    {
        const auto dof = static_cast<std::size_t>(selection.dofOfEquation(static_cast<std::int32_t>(e)));
        for (std::size_t j = 0; j < RIGID_MODES; ++j)
            motions(e, j) = rigid.modes()(dof, j);
    }
    linalg::DenseMatrix massMotions(budget, equations, RIGID_MODES, "MEFFMASS M D");
    mass.multiply(motions.view(), massMotions.view(), pool);

    output::ModalEffectiveMassTable table;
    table.subcase = subcase;
    table.referencePoint = referencePoint;
    for (std::size_t j = 0; j < RIGID_MODES; ++j)
        for (std::size_t k = 0; k < RIGID_MODES; ++k)
        {
            double sum = 0.0;
            for (std::size_t e = 0; e < equations; ++e)
                sum += motions(e, j) * massMotions(e, k);
            table.rigidBodyMass[j * RIGID_MODES + k] = sum;
        }
    std::array<double, RIGID_MODES> running{};
    for (std::size_t i = 0; i < vectors.columns(); ++i)
    {
        output::ModalEffectiveMassRow row;
        row.mode = static_cast<std::int32_t>(i + 1);
        row.cycles = std::sqrt(std::abs(eigenvalues[i])) / TWO_PI;
        const double generalizedMass = scales[i] * scales[i];
        std::array<double, RIGID_MODES> products{};
        for (std::size_t j = 0; j < RIGID_MODES; ++j)
        {
            double product = 0.0;
            for (std::size_t e = 0; e < equations; ++e)
                product += vectors(e, i) * massMotions(e, j);
            products[j] = product;
            row.participation[j] = product / generalizedMass;
            row.effectiveMass[j] = product * product / generalizedMass;
            row.effectiveWeight[j] = weightToMass != 0.0 ? row.effectiveMass[j] / weightToMass : row.effectiveMass[j];
            const double total = table.rigidBodyMass[j * RIGID_MODES + j];
            row.fraction[j] = total > 0.0 ? row.effectiveMass[j] / total : 0.0;
            running[j] += row.fraction[j];
            row.fractionSum[j] = running[j];
            table.totalParticipation[j] += row.participation[j];
            table.totalEffectiveMass[j] += row.effectiveMass[j];
            table.totalEffectiveWeight[j] += row.effectiveWeight[j];
        }
        for (std::size_t j = 0; j < RIGID_MODES; ++j)
            for (std::size_t k = 0; k < RIGID_MODES; ++k)
                table.effectiveMassMatrix[j * RIGID_MODES + k] += products[j] * products[k] / generalizedMass;
        table.rows.push_back(row);
    }
    return table;
}

// The eigenvalue table of a subcase: λ, radians, cycles, generalised mass s² and stiffness s²·λ of each mode.
output::EigenvalueTable eigenvalueTableOf(base::EntityId subcase, const std::vector<double>& eigenvalues,
                                          const std::vector<double>& scales)
{
    output::EigenvalueTable table;
    table.subcase = subcase;
    table.analysis = "modes";
    for (std::size_t mode = 0; mode < eigenvalues.size(); ++mode)
    {
        output::EigenvalueRow row;
        row.mode = static_cast<std::int32_t>(mode + 1);
        row.extractionOrder = row.mode;
        row.eigenvalue = eigenvalues[mode];
        row.radians = std::sqrt(std::abs(row.eigenvalue));
        row.cycles = row.radians / TWO_PI;
        row.generalizedMass = scales[mode] * scales[mode];
        row.generalizedStiffness = row.generalizedMass * row.eigenvalue;
        table.rows.push_back(row);
    }
    return table;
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

// The eigenvalue of a mode over the strain energy its displacements would have on the diagonal of the stiffness, below
// which a negative one is the rounding of a zero (a rigid-body mode).
constexpr double NEGATIVE_EIGENVALUE_RATIO = 1.0e-6;

// The negative eigenvalues that are no rounding of a zero. With φ normalised by the mass, λ = φᵀ·K·φ: that of a
// rigid-body mode is the rounding of the terms that cancel in this product, of the order of ε·Σ K_ii·φ_i²; that of a
// stiffness that is not positive semi-definite is a share of them.
std::size_t negativeEigenvaluesOf(const linalg::EigenSolution& solution, std::span<const double> stiffnessDiagonal)
{
    std::size_t count = 0;
    for (std::size_t mode = 0; mode < solution.eigenvalues.size(); ++mode)
    {
        if (!(solution.eigenvalues[mode] < 0.0))
            continue;
        double energy = 0.0;
        for (std::size_t e = 0; e < stiffnessDiagonal.size(); ++e)
            energy += stiffnessDiagonal[e] * solution.eigenvectors(e, mode) * solution.eigenvectors(e, mode);
        count += solution.eigenvalues[mode] < -NEGATIVE_EIGENVALUE_RATIO * energy ? 1 : 0;
    }
    return count;
}

// The static subcases of a deck that other subcases take their prestress from (StaticSubcaseSelection): they are solved
// as static subcases and have no modes, whatever method they inherit. Each label once.
std::vector<base::EntityId> preloadLabelsOf(const input::ModelSnapshot& snapshot, std::span<const StaticSubcase> deck)
{
    std::vector<base::EntityId> labels; // bounded by the subcases of the deck
    for (const StaticSubcase& subcase : deck)
    {
        const PreloadSelection selection = preloadSelectionOf(snapshot, subcase.tableId);
        for (const std::optional<base::EntityId>& named : {selection.load, selection.constant})
            if (named && *named != subcase.label && std::find(labels.begin(), labels.end(), *named) == labels.end())
                labels.push_back(*named);
    }
    return labels;
}

// The static subcase that prestresses the structure of `subcase`, or nothing. Normal modes have no load factor: the
// selection alone and that of the variant Preload say the same thing, and a subcase that gives two different ones is
// refused.
std::optional<StaticSubcase> prestressOf(const input::ModelSnapshot& snapshot, std::span<const StaticSubcase> deck,
                                         const StaticSubcase& subcase, base::DiagnosticSink& sink)
{
    const PreloadSelection selection = preloadSelectionOf(snapshot, subcase.tableId);
    if (!selection.load && !selection.constant)
        return std::nullopt;
    if (selection.load && selection.constant && *selection.load != *selection.constant)
    {
        sink.report(subcaseProblem(
            subcase.label, base::Severity::Error, "two-preloads",
            base::concatenate({"StaticSubcaseSelection names the static subcases ", std::to_string(*selection.load),
                               " and ", std::to_string(*selection.constant),
                               " (the variant Preload) in a real eigenvalue analysis, which "
                               "takes one prestress; keep one"})));
        return std::nullopt;
    }
    const base::EntityId label = selection.constant ? *selection.constant : *selection.load;
    if (const std::optional<std::size_t> found = findPreloadSubcase(deck, label, subcase.label, sink))
        return deck[*found];
    return std::nullopt;
}

base::Diagnostic negativeEigenvaluesProblem(base::EntityId subcase, std::size_t count, double lowest,
                                            std::optional<base::EntityId> preload)
{
    if (preload)
        return subcaseProblem(
            subcase, base::Severity::Warning, "negative-eigenvalue",
            base::concatenate({"the lowest eigenvalue is ", std::to_string(lowest), " (", std::to_string(count),
                               " below zero): the structure buckles under the prestress of subcase ",
                               std::to_string(*preload),
                               ", and these frequencies have no meaning; compare this prestress with its buckling "
                               "load"}));
    return subcaseProblem(
        subcase, base::Severity::Warning, "negative-eigenvalue",
        base::concatenate(
            {"the lowest eigenvalue is ", std::to_string(lowest), " (", std::to_string(count),
             " below zero): the stiffness is not positive semi-definite and their frequencies have no meaning; "
             "check the springs of negative stiffness, the direct matrices and the shape of the "
             "elements"}));
}

// Whether an element of the model has a mass: the first one found ends the search.
bool hasElementMass(const assembly::ElementSet& set)
{
    constexpr std::int64_t RANGE_ROWS = 256;
    elements::ElementMatrixBlock block;
    for (const assembly::AssemblyBatch& batch : set.batches())
    {
        if (!batch.family->facets().has(elements::Facet::Mass))
            continue;
        for (std::int64_t first = 0; first < batch.view.rowCount(); first += RANGE_ROWS)
        {
            block.clear();
            batch.family->computeMass(batch.view, {first, std::min(first + RANGE_ROWS, batch.view.rowCount())},
                                      elements::MassOptions{}, block);
            for (std::size_t i = 0; i < block.size(); ++i)
            {
                const std::span<const double> mass = block.matrix(i);
                if (std::any_of(mass.begin(), mass.end(), [](double value) { return value != 0.0; }))
                    return true;
            }
        }
    }
    return false;
}

// The solution of a group of subcases, `solve` its solver. Without any mass the pencil K − σ M is K whatever the shift:
// a structure that is free to move has no factor, and the failure of the solver would name its stiffness. The solution
// is then empty, and noModeProblem says why. The mass is looked for after the failure only: the first element that has
// one ends the search, but a model without any makes every element mass.
template <typename Solve>
auto solvedUnlessMassless(const assembly::ElementSet& set, const Solve& solve) -> decltype(solve())
{
    try
    {
        return solve();
    }
    catch (const base::OperationCancelledError&)
    {
        throw;
    }
    catch (const base::SolverError&)
    {
        if (hasElementMass(set))
            throw;
        decltype(solve()) empty{};
        empty.solution.isComplete = true;
        return empty;
    }
}

// A solve without a mode gives an empty table, which must not pass for a result: a warning, or an information for a
// range of a model that has a mass, where no eigenvalue is an answer like another.
base::Diagnostic noModeProblem(base::EntityId subcase, const EigenMethod& method, const assembly::ElementSet& set)
{
    if (!hasElementMass(set))
        return subcaseProblem(subcase, base::Severity::Warning, "no-normal-mode",
                              "no mode was found: no element of the model has a mass. Give a density to the materials "
                              "(a blank one is zero), a nonStructMass to the properties or point masses");
    const bool isRange = method.lower.has_value() || method.upper.has_value();
    return subcaseProblem(
        subcase, isRange ? base::Severity::Information : base::Severity::Warning, "no-normal-mode",
        base::concatenate(
            {"no mode was found for ", method.card, " ", std::to_string(method.setId),
             isRange ? ": its range holds no eigenvalue" : ": the components that have a mass are all held",
             isRange ? "; widen it, or ask for a number of modes without a range" : ""}));
}

// The Bar2 with a torsional stiffness at a grid point that other Bar2 alone reach: their twist has no inertia there.
// One information for the run.
void reportBarsWithoutTorsionalInertia(const AnalysisModel& model, base::DiagnosticSink& sink)
{
    constexpr std::string_view BAR_CARD = "Bar2";
    if (model.formulation() != nullptr ||
        elements::barTorsionalInertiaOf(model.snapshot()) == elements::TorsionalInertia::Polar)
        return;
    const input::ElementBatch* bars = model.snapshot().findElementBatch(BAR_CARD);
    if (bars == nullptr || bars->rowCount() == 0)
        return;
    const std::span<const std::int32_t> ids = bars->ids();
    std::vector<std::int32_t> barIds(ids.begin(), ids.end());
    std::sort(barIds.begin(), barIds.end());
    const linalg::NodeGroupList groups = model.connectivity().groups();
    const std::span<const std::int32_t> elementIds = model.connectivity().groupElementIds();
    std::vector<std::uint8_t> isReachedByOthers(model.nodeDofCounts().size(), 0);
    const auto isBar = [&](std::size_t group)
    { return std::binary_search(barIds.begin(), barIds.end(), elementIds[group]); };
    const auto forNodes = [&](std::size_t group, const auto& visit)
    {
        for (std::int64_t k = groups.offsets[group]; k < groups.offsets[group + 1]; ++k)
            visit(static_cast<std::size_t>(groups.nodes[static_cast<std::size_t>(k)]));
    };
    for (std::size_t group = 0; group < elementIds.size(); ++group)
        if (!isBar(group))
            forNodes(group, [&](std::size_t node) { isReachedByOthers[node] = 1; });
    std::size_t count = 0;
    std::int32_t first = 0;
    for (std::size_t group = 0; group < elementIds.size(); ++group)
    {
        if (!isBar(group))
            continue;
        bool isAlone = true;
        forNodes(group, [&](std::size_t node) { isAlone = isAlone && isReachedByOthers[node] == 0; });
        if (!isAlone)
            continue;
        first = count == 0 ? elementIds[group] : first;
        ++count;
    }
    if (count == 0)
        return;
    base::Diagnostic diagnostic;
    diagnostic.severity = base::Severity::Information;
    diagnostic.code = "bar-without-torsional-inertia";
    diagnostic.card = std::string(BAR_CARD);
    diagnostic.id = first;
    diagnostic.message =
        base::concatenate({std::to_string(count), " Bar2 (", std::to_string(first),
                           " first) are joined to other Bar2 alone: a Bar2 has no inertia about its own axis, the "
                           "convention of the input "
                           "format, so the modes of their twist are missing; give Parameter;",
                           elements::BAR_TORSIONAL_INERTIA_PARAMETER, ";", elements::BAR_TORSIONAL_INERTIA_POLAR,
                           " for that of their sections, or use Beam2"});
    sink.report(std::move(diagnostic));
}

// The modes one subcase of a group takes: [first, first + count).
struct ModeShare
{
    std::size_t first = 0;
    std::size_t count = 0;

    [[nodiscard]] bool holds(std::size_t mode) const noexcept { return mode >= first && mode < first + count; }
};

// The modes of a solve shared by the subcases of its group (ModesSolution.hpp, step 2), in turn: each subcase the
// next modeCount modes, the last one every mode left; a subcase past the last mode none.
std::vector<ModeShare> modeSharesOf(const std::vector<ModalSubcase>& subcases, const std::vector<std::size_t>& group,
                                    std::size_t modes)
{
    std::vector<ModeShare> shares(group.size()); // bounded by the subcases
    std::size_t next = 0;
    for (std::size_t k = 0; k < group.size(); ++k)
    {
        shares[k].first = std::min(next, modes);
        const std::size_t left = modes - shares[k].first;
        shares[k].count = k + 1 == group.size() ? left : std::min(subcases[group[k]].modeCount, left);
        next = shares[k].first + shares[k].count;
    }
    return shares;
}

// The mode shapes `share` gives a subcase, as a view of the columns of `modes`.
linalg::ConstDenseMatrixView modesOf(linalg::ConstDenseMatrixView modes, const ModeShare& share)
{
    return modes.block(0, share.first, modes.rows, share.count);
}

// What the condensed solve of one group of subcases reads and writes.
struct CondensedGroupContext
{
    const input::ModelSnapshot& snapshot;
    const AnalysisModel& model;
    CondensedStatics& condensed;
    const std::vector<output::OutputPlan>& plans; // the condensed output plans, per subcase
    const std::vector<assembly::SpcSet>& spcSets; // per subcase
    const std::vector<ModalSubcase>& subcases;
    const std::vector<std::size_t>& group;
    std::size_t groupIndex;
    const linalg::DenseKernels& kernels;
    const ModesOptions& options;
    base::MemoryBudget& budget;
    base::DiagnosticSink& sink;
    ModesResults& results;
    Stopwatch& watch;
};

// One group on the condensed path (Craig-Bampton for SOL 103): the units' fixed-interface modes (the
// plan's count, or the cut-off CB_CUTOFF_FACTOR times the highest frequency requested), the reduced eigenproblem on the
// interface (K* and K_qq, the Craig-Bampton masses, the interface elements), the modes recovered on the interface and
// in the recovered units, normalised on the known components of the full path's analysis set, and their tables.
void solveCondensedGroup(const CondensedGroupContext& context)
{
    const ModalSubcase& first = context.subcases[context.group.front()];
    const EigenMethod& method = first.method;
    const assembly::DofMap& dofMap = context.model.dofMap();
    const ModesOptions& options = context.options;
    base::MemoryBudget& budget = context.budget;
    base::DiagnosticSink& sink = context.sink;
    ModesResults& results = context.results;
    CondensedStatics& condensed = context.condensed;

    base::ProgressCounter* progress = beginStage(options.monitor, "assembly", 1);
    CondensedStatics::GroupInputs groupInputs;
    groupInputs.constraintSet = static_cast<std::int32_t>(context.groupIndex);
    groupInputs.spc = &context.spcSets[context.group.front()];
    groupInputs.selection = ConstraintSelection{first.subcase.label, first.subcase.spc, first.subcase.mpc, std::nullopt,
                                                first.subcase.contact};
    groupInputs.singularity =
        assembly::SingularityOptions::fromParams(context.model.params(), first.subcase.label, sink);
    const linalg::EigenRequest request = eigenRequestOf(method, AnalysisKind::Modes);
    linalg::LanczosOptions lanczos;
    if (method.blockSize > 0)
        lanczos.blockSize = method.blockSize;
    lanczos.control.cancellation = options.cancellation;
    CraigBamptonRecord record;
    const reduction::ModeRequest modeRequest =
        condensed.chooseModeRequest(groupInputs, request, lanczos, record, budget, sink, options.cutoffFactor);
    // With a prestress every unit's modes are read: its differential stiffness is projected on them.
    condensed.reduceModes(modeRequest, record, first.preload.has_value(), budget, sink);
    std::optional<SolvedPreload> preload;
    if (first.preload)
        preload.emplace(context.snapshot, context.model, *first.preload, results.preload, budget, sink);
    if (progress != nullptr)
        progress->advance();
    results.timings.assembly += context.watch.lap();

    CondensedStatics::EigenGroupInputs eigen;
    eigen.group = groupInputs;
    eigen.request = request;
    eigen.lanczos = lanczos;
    eigen.lanczos.control.progress = beginStage(options.monitor, "eigenvalues", request.modeCount);
    if (preload)
        eigen.constantPreload = preload->state();
    const CondensedStatics::EigenGroup solved = condensed.solveEigenGroup(eigen, budget, sink);
    if (!solved.singularityTable.empty())
        results.singularityTables.push_back(solved.singularityTable);
    results.timings.eigenvalues += context.watch.lap();

    const linalg::EigenSolution& solution = solved.solution;
    ModesSolve solve;
    for (const std::size_t s : context.group)
        solve.subcases.push_back(context.subcases[s].subcase.label);
    solve.method = method;
    solve.preloadSubcase = first.preloadLabel();
    solve.analysisSetSize = solved.equationCount;
    solve.modalCoordinateCount = solved.modalCoordinateCount;
    results.largestAnalysisSetSize = std::max(results.largestAnalysisSetSize, solve.analysisSetSize);
    if (!solution.isComplete)
        sink.report(incompleteProblem(first.subcase.label, method, solution));
    else if (solution.eigenvalues.empty())
        sink.report(noModeProblem(first.subcase.label, method, context.model.elementSet()));
    CondensedStatics::ModeVectors vectors = condensed.recoverModes(solved, budget);
    solve.scales = scaleEigenvectorsOnSet(vectors.vectors, vectors.isAnalysisSet.span(), method, dofMap, sink);
    solve.eigenvalues = solution.eigenvalues;
    solve.shifts = solution.shifts;
    solve.factorisationCount = solution.factorisationCount;
    solve.verifiedCount = solution.verifiedCount;
    solve.summary = eigenSolveSummaryOf(solution);
    solve.isComplete = solution.isComplete;

    // The output volume, then the tables of each mode for each subcase (their plans without the units not
    // recovered).
    const std::size_t modes = solution.eigenvalues.size();
    const std::vector<ModeShare> shares = modeSharesOf(context.subcases, context.group, modes);
    output::OutputVolumeEstimate estimate(context.model.elementSet(), dofMap);
    for (std::size_t k = 0; k < context.group.size(); ++k)
        for (std::size_t mode = 0; mode < shares[k].count; ++mode)
            estimate.addCase(context.plans[context.group[k]], false, [](const std::string&) { return true; });
    estimate.requireWithin(options.outputLimitBytes.value_or(
        static_cast<std::uint64_t>(OUTPUT_BUDGET_FRACTION * static_cast<double>(budget.available()))));
    progress = beginStage(options.monitor, "recovery", modes);
    const ModeRecovery recovery(context.model, "modes", options.recoveryRangeElements, options.isRecoveredCaseByCase);
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    // The strain energies of every mode at once (ModeRecovery::strainEnergyTables), then each mode's tables.
    // per subcase of the group, per mode of its share
    std::vector<std::vector<std::vector<output::ElementResultTable>>> energies;
    std::vector<std::vector<std::vector<output::ElementResultTable>>> elementTables; // the same, by blocks of modes
    for (std::size_t k = 0; k < context.group.size(); ++k)
    {
        const std::size_t s = context.group[k];
        const linalg::ConstDenseMatrixView share = modesOf(vectors.vectors.view(), shares[k]);
        energies.push_back(recovery.strainEnergyTables(context.subcases[s].subcase.label, context.plans[s], share,
                                                       budget, options.pool, options.cancellation));
        elementTables.push_back(recovery.elementTables(context.subcases[s].subcase.label, context.plans[s], share,
                                                       budget, options.pool, options.cancellation));
    }
    for (std::size_t mode = 0; mode < modes; ++mode)
    {
        if (options.cancellation != nullptr)
            options.cancellation->throwIfCancelled();
        const std::span<const double> modeG(&vectors.vectors(0, mode), gSize);
        // The stabilisation of the elements against the strain energy of the mode, ½ φᵀ K φ = ½ s² λ with the
        // generalised mass s² (a model without entities).
        if (context.model.formulation() == nullptr)
            reportStabilisationEnergy(
                stabilisationEnergyOf(context.model.elementSet(), dofMap, modeG, options.pool),
                0.5 * solve.scales[mode] * solve.scales[mode] * solution.eigenvalues[mode],
                base::concatenate({"mode ", std::to_string(mode + 1), " of subcase ",
                                   std::to_string(context.subcases[context.group.front()].subcase.label)}),
                sink);
        for (std::size_t k = 0; k < context.group.size(); ++k)
        {
            if (!shares[k].holds(mode))
                continue;
            const std::size_t s = context.group[k];
            const std::size_t at = mode - shares[k].first;
            recovery.recover(context.subcases[s].subcase.label, context.plans[s], modeG,
                             static_cast<std::int32_t>(mode + 1), solution.eigenvalues[mode], nullptr, 0.0, budget,
                             options.pool, options.cancellation, results.arrays,
                             energies[k].empty() ? nullptr : &energies[k][at],
                             elementTables[k].empty() ? nullptr : &elementTables[k][at]);
        }
        if (progress != nullptr)
            progress->advance();
    }
    solve.eigenvectors = std::move(vectors.vectors);
    for (std::size_t k = 0; k < context.group.size(); ++k)
    {
        ModesSubcaseResult result;
        result.subcase = context.subcases[context.group[k]].subcase.label;
        result.solve = results.solves.size();
        result.isFirstOfSolve = k == 0;
        result.firstMode = shares[k].first;
        result.modeCount = shares[k].count;
        result.eigenvalues = eigenvalueTableOf(result.subcase, solve.eigenvalues, solve.scales);
        result.eigenvalues.solveSummary = solve.summary;
        results.subcases.push_back(std::move(result));
    }
    results.timings.recovery += context.watch.lap();
    results.solves.push_back(std::move(solve));
    results.condensed = condensed.record();
}

// The pencil from the elements assembles neither Kgg nor Mgg: the SPC and MPC forces of
// the modes (Kgg·φ − λ·Mgg·φ) and their grid point forces are not asked of the recovery, MEFFMASS (Mgg on the
// analysis set) and PARAM
// WeightReferenceNode (Mgg) are not produced; one information diagnostic each, naming the assembled pencil that gives
// them.
void reportElementPencilOutputs(std::vector<ModalSubcase>& subcases, std::span<const std::size_t> group,
                                bool hasGridPointWeight, base::DiagnosticSink& sink)
{
    const char* remedy = "; choose the assembled pencil (the assembled matrices) for them";
    for (const std::size_t s : group)
    {
        ModalSubcase& modal = subcases[s];
        for (const output::OutputKind kind :
             {output::OutputKind::SpcForces, output::OutputKind::MpcForces, output::OutputKind::GridPointForces})
            if (modal.plan.of(kind).isRequested)
            {
                sink.report(subcaseProblem(modal.subcase.label, base::Severity::Information, "output-not-produced",
                                           base::concatenate({output::requestNameOf(kind),
                                                              " of the modes is not produced on the pencil from the "
                                                              "elements (no Kgg is assembled)",
                                                              remedy})));
                modal.plan.setRequest(kind, output::OutputRequestPlan{});
            }
        if (modal.plan.modalEffectiveMass().isRequested)
            sink.report(subcaseProblem(
                modal.subcase.label, base::Severity::Information, "output-not-produced",
                base::concatenate({"ModalEffectiveMassOutput is not produced on the pencil from the elements "
                                   "(no mass matrix is assembled)",
                                   remedy})));
    }
    if (hasGridPointWeight && !group.empty())
        sink.report(subcaseProblem(
            subcases[group.front()].subcase.label, base::Severity::Information, "output-not-produced",
            base::concatenate({"PARAM WeightReferenceNode: the grid point weight generator is not produced "
                               "on the pencil from the elements (no Mgg is assembled)",
                               remedy})));
}

} // namespace

ModesResults ModesSolution::run(base::MemoryBudget& budget) const
{
    const input::ModelSnapshot& snapshot = *m_snapshot;
    const base::CancellationToken* cancellation = m_options.cancellation;
    base::ThreadPool* pool = m_options.pool;
    ModesResults results;
    Stopwatch watch;
    base::DiagnosticSink sink;

    // 1. The checks, the model, the subcases with their methods and outputs.
    base::ProgressCounter* progress = beginStage(m_options.monitor, "connectivity", 1);
    AnalysisModelOptions modelOptions;
    modelOptions.usesAeroTransfer = m_options.usesAeroTransfer;
    modelOptions.index = m_options.snapshotIndex;
    // The condensed path (Craig-Bampton for SOL 103) assembles no Kgg: each unit computes its own matrices. Multilevel
    // substructuring and the factor out of core take their pencil from the elements: no matrix of the analysis set
    // assembled; the outputs that need Kgg or Mgg are not produced there.
    const bool isCondensedPath = m_options.condensation && !m_options.condensation->isFullPath();
    const bool isSubstructuring = m_options.eigenSolver.solver == EigenSolver::Substructuring;
    const bool isFromElements = (isSubstructuring || m_options.eigenSolver.solver == EigenSolver::OutOfCore) &&
                                m_options.eigenSolver.pencil == EigenPencil::Elements;
    // PERFORMANCE: the element stiffness matrices are computed once, as in a static analysis: the connectivity pass
    // keeps them (within KEPT_STIFFNESS_BUDGET_FRACTION of the budget left) for the assembly of Kgg, which adds the
    // same matrices in the same order (the same bits). The paths that assemble no Kgg keep none.
    // Measured on hexahedra of MixedHybridFormulation of degree 4, whose kernels beyond those their part keeps whole
    // were built twice (WebAssembly, six modes with their stresses): 125 of them with 2 GB of memory on one thread
    // from 27.0 s to 21.7 s, 512 of them on eight threads from 127.3 s to 118.6 s.
    // A prestressed analysis keeps none either: its static solution would run with them held.
    base::DiagnosticSink deckSink; // the problems of the subcases solved are reported below
    const std::vector<StaticSubcase> deck = staticSubcasesOf(snapshot, {}, deckSink);
    const std::vector<base::EntityId> preloadLabels = preloadLabelsOf(snapshot, deck);
    modelOptions.keptStiffnessBudgetFraction =
        isCondensedPath || isFromElements || !preloadLabels.empty() ? 0.0 : KEPT_STIFFNESS_BUDGET_FRACTION;
    AnalysisModel model(snapshot, AnalysisKind::Modes, budget, pool, cancellation, sink, modelOptions);
    if (progress != nullptr)
        progress->advance();
    const assembly::DofMap& dofMap = model.dofMap();
    results.gSetSize = dofMap.gSetSize();
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    std::vector<ModalSubcase> subcases; // bounded by the subcases of the deck
    for (const StaticSubcase& subcase : staticSubcasesOf(snapshot, m_options.subcases, sink))
    {
        if (subcase.isCombination)
        {
            sink.report(
                subcaseProblem(subcase.label, base::Severity::Error, "unsupported-subcase",
                               "a SubcaseCombination combines static subcases: it has no meaning in a real eigenvalue "
                               "analysis (SOL 103); remove it"));
            continue;
        }
        // A static subcase that prestresses others, unless the caller asks for its modes by its number.
        if (m_options.subcases.empty() &&
            std::find(preloadLabels.begin(), preloadLabels.end(), subcase.label) != preloadLabels.end())
            continue;
        // Member by member: GCC 12 warns falsely (-Wmaybe-uninitialized) on the aggregate with an empty method.
        ModalSubcase modal;
        modal.subcase = subcase;
        modal.plan = output::OutputPlan::forSubcase(snapshot, subcase.tableId, sink, m_options.cornerResults);
        modal.plan.addRequired(m_options.requiredOutputs);
        if (m_options.method)
            modal.method = *m_options.method;
        else
        {
            std::optional<std::int32_t> methodId;
            if (snapshot.hasTable(input::TableRole::Subcases))
                methodId = snapshot.subcases().selectedSet(subcase.tableId, "method");
            if (!methodId)
            {
                sink.report(subcaseProblem(
                    subcase.label, base::Severity::Error, "missing-method",
                    "expected EigenMethodSelection = the set ID of an LanczosEigenMethod (or "
                    "RealEigenMethod) "
                    "card in the subcase or the global section of a real eigenvalue analysis, found none; add "
                    "EigenMethodSelection to the Case Control"));
                continue;
            }
            const std::optional<EigenMethod> method =
                readEigenMethod(snapshot, *methodId, AnalysisKind::Modes, subcase.label, sink);
            if (!method)
                continue;
            modal.method = *method;
        }
        if (snapshot.hasTable(input::TableRole::Subcases))
        {
            if (const std::optional<std::int32_t> repetition = snapshot.subcases().modeRepetition(subcase.tableId))
            {
                if (*repetition < 1)
                {
                    sink.report(subcaseProblem(subcase.label, base::Severity::Error, "invalid-mode-repetition",
                                               "expected ModeRepetition = a number of modes of at least 1, found " +
                                                   std::to_string(*repetition) + "; correct the Case Control"));
                    continue;
                }
                modal.modeCount = static_cast<std::size_t>(*repetition);
            }
        }
        modal.preload = prestressOf(snapshot, deck, subcase, sink);
        if (modal.preload && modal.plan.of(output::OutputKind::GridPointForces).isRequested)
        {
            sink.report(subcaseProblem(subcase.label, base::Severity::Information, "output-not-produced",
                                       "NodeForceOutput of the modes of a prestressed structure is not produced: the "
                                       "forces of the differential stiffness are not shared among the elements"));
            modal.plan.setRequest(output::OutputKind::GridPointForces, output::OutputRequestPlan{});
        }
        if (modal.plan.of(output::OutputKind::AppliedLoads).isRequested)
            sink.report(subcaseProblem(subcase.label, base::Severity::Information, "output-not-produced",
                                       "AppliedLoadOutput gives no table in a real eigenvalue analysis (a mode has "
                                       "no applied load)"));
        if (!assembly::supportDofsOf(snapshot, dofMap, subcase.tableId, sink).empty())
            sink.report(subcaseProblem(subcase.label, base::Severity::Warning, "free-body-support-in-modes",
                                       "FreeBodySupport in a real eigenvalue analysis: the r set is not separated; the "
                                       "rigid-body modes are found by the Lanczos solver from the free stiffness "
                                       "(eigenvalues at round-off instead of exact zeros)"));
        subcases.push_back(std::move(modal));
    }
    if (m_options.refusesSelectedMassSets)
        for (const ModalSubcase& modal : subcases)
            refuseSelectedMassSets(std::span<const StaticSubcase>(&modal.subcase, 1),
                                   "the eigenvalue analyses of a design problem, whose derivatives do not take it",
                                   sink);
    const assembly::DifferentialStiffnessAssembler differential(model.elementSet(), dofMap);
    if (std::any_of(subcases.begin(), subcases.end(), [](const ModalSubcase& modal) { return modal.preload; }))
        differential.check(sink);
    stopOnErrors(sink, "the eigenvalue solution");
    reportBarsWithoutTorsionalInertia(model, sink);

    // The static solution of the subcases that prestress the structure, with the results they ask for.
    StaticOptions staticOptions;
    std::map<base::EntityId, std::span<const double>> given; // the preloads the caller gives, on this g set
    for (const ModalSubcase& modal : subcases)
    {
        if (!modal.preload)
            continue;
        const auto displacements = m_options.givenPreloads.find(modal.preload->label);
        if (displacements != m_options.givenPreloads.end() && displacements->second.size() == gSize)
            given.insert(*displacements);
        else
            keepDisplacementsOf(modal.preload->label, staticOptions);
    }
    if (!staticOptions.keptDisplacements.empty())
    {
        results.timings.setup += watch.lap();
        staticOptions.subcases = staticOptions.keptDisplacements;
        staticOptions.usesAeroTransfer = m_options.usesAeroTransfer;
        shareWithPreload(m_options, model, AnalysisKind::Modes, staticOptions);
        results.preload = StaticSolution(snapshot, staticOptions).run(budget);
        results.arrays = std::move(results.preload.arrays);
        results.timings.preload += watch.lap();
    }
    for (const auto& [subcase, displacements] : given)
    {
        KeptDisplacements kept;
        kept.subcase = subcase;
        kept.values = base::BudgetedBuffer<double>(budget, gSize, "prestress displacements");
        std::copy(displacements.begin(), displacements.end(), kept.values.data());
        if (const auto forces = m_options.givenPreloadForces.find(subcase);
            forces != m_options.givenPreloadForces.end() && forces->second.size() == gSize)
        {
            kept.constraintForces = base::BudgetedBuffer<double>(budget, gSize, "prestress relation forces");
            std::copy(forces->second.begin(), forces->second.end(), kept.constraintForces.data());
        }
        results.preload.keptDisplacements.push_back(std::move(kept));
    }

    // 2. The solves: one per constraint set and method.
    std::vector<std::vector<std::size_t>> groups; // bounded by the subcases
    for (std::size_t s = 0; s < subcases.size(); ++s)
    {
        bool isPlaced = false;
        for (std::vector<std::size_t>& group : groups)
            if (isSameSolve(subcases[group.front()], subcases[s]))
            {
                group.push_back(s);
                isPlaced = true;
                break;
            }
        if (!isPlaced)
            groups.push_back({s});
    }
    const linalg::DenseKernels kernels(m_options.kernel, linalg::DenseKernelOptions{pool});
    results.kernel = std::string(linalg::kernelName(m_options.kernel));
    const input::ParamTable* params = model.params();
    const std::int32_t weightReferenceNode =
        assembly::findIntegerParam(params, "WeightReferenceNode", std::nullopt, sink)
            .value_or(NO_WEIGHT_REFERENCE_NODE);

    // The condensed path (Craig-Bampton for SOL 103): the units of the plan condensed once
    // for every subcase with their mass (CondensedStatics with isCraigBampton), the outputs of the units not recovered
    // left out of the plans (and listed).
    std::vector<StaticSubcase> condensedSubcases; // bounded by the subcases
    std::vector<assembly::SpcSet> spcSets;
    std::vector<std::size_t> solvedIndices;
    std::vector<output::OutputPlan> modalPlans;
    std::unique_ptr<assembly::LoadVectorBuilder> loadBuilder;
    std::unique_ptr<CondensedStatics> condensed;
    std::vector<output::OutputPlan> condensedPlans;
    if (isCondensedPath)
    {
        base::ProgressCounter* stage = beginStage(m_options.monitor, "condensation", 1);
        const input::ConstraintTable* constraints =
            snapshot.hasTable(input::TableRole::Spc) ? &snapshot.constraints() : nullptr;
        spcSets.reserve(subcases.size());
        for (std::size_t s = 0; s < subcases.size(); ++s)
        {
            // A mode has no load: the units are condensed without load patterns.
            StaticSubcase subcase = subcases[s].subcase;
            subcase.load.reset();
            subcase.dropInitialStrains();
            condensedSubcases.push_back(subcase);
            // With the supports the element formulation derives on its edges and faces (none for most).
            spcSets.push_back(assembly::withFormulationSupports(
                assembly::SpcSet(constraints, snapshot.findLoads(), dofMap, subcase.spc, std::nullopt, budget, sink),
                dofMap, model.formulation(), model.layoutKind(), budget, sink));
            solvedIndices.push_back(s);
            modalPlans.push_back(subcases[s].plan);
        }
        stopOnErrors(sink, "the constraints");
        loadBuilder = std::make_unique<assembly::LoadVectorBuilder>(model.elementSet(), dofMap, budget);
        CondensedStatics::Inputs inputs;
        inputs.snapshot = &snapshot;
        inputs.model = &model;
        inputs.plan = m_options.condensation.get();
        inputs.loads = loadBuilder.get();
        inputs.subcases = condensedSubcases;
        inputs.spcSets = spcSets;
        inputs.solved = solvedIndices;
        inputs.plans = modalPlans;
        inputs.recoveredUnits = m_options.recoveredUnits;
        inputs.recoversDrivenUnits = m_options.recoversDrivenUnits;
        inputs.alsoRecoveredUnits = m_options.alsoRecoveredUnits;
        inputs.cache = m_options.cache;
        inputs.cacheModelTag = m_options.cacheModelTag;
        inputs.designStamps = m_options.designStamps;
        inputs.kernels = &kernels;
        inputs.pool = pool;
        inputs.cancellation = cancellation;
        inputs.stage = CondensedStage::Condensation;
        inputs.isCraigBampton = true;
        inputs.plansOnly = m_options.plansCondensedMemory;
        inputs.hasPreload = !staticOptions.keptDisplacements.empty();
        inputs.reducedMatrixCount = inputs.hasPreload ? 2 : 1;
        // The modes asked: the largest count of the subcases, none counted when one asks every mode of a range.
        bool hasOpenCount = false;
        for (const ModalSubcase& modal : subcases)
        {
            const std::size_t count = eigenRequestOf(modal.method, AnalysisKind::Modes).modeCount;
            hasOpenCount = hasOpenCount || count == 0;
            inputs.eigenModeCount = std::max(inputs.eigenModeCount, count);
        }
        if (hasOpenCount)
            inputs.eigenModeCount = 0;
        condensed = std::make_unique<CondensedStatics>(inputs, budget, sink);
        if (m_options.plansCondensedMemory)
        {
            results.path = AnalysisPath::Condensed;
            results.condensed = condensed->record();
            results.diagnostics = sink.diagnostics();
            return results;
        }
        // The plans of the subcases, in their order (modalPlans); the stresses of the shells at their grid points
        // are left out when a unit is not recovered (CondensedStatics::outputPlanOf).
        for (std::size_t s = 0; s < modalPlans.size(); ++s)
        {
            condensedPlans.push_back(condensed->outputPlanOf(modalPlans[s]));
            if (modalPlans[s].gridPointStresses().isRequested() &&
                !condensedPlans.back().gridPointStresses().isRequested())
                sink.report(subcaseProblem(
                    subcases[s].subcase.label, base::Severity::Information, "output-not-produced",
                    "NodeStressOutput, NodeStressDiscontinuityOutput and ElemStressDiscontinuityOutput are not "
                    "produced on the condensed path when a unit is not recovered (they read the stresses of every "
                    "shell around a grid point); run the full path (no condensation) for them"));
        }
        if (stage != nullptr)
            stage->advance();
        results.path = AnalysisPath::Condensed;
        for (const ModalSubcase& modal : subcases)
        {
            if (modal.plan.of(output::OutputKind::SpcForces).isRequested ||
                modal.plan.of(output::OutputKind::MpcForces).isRequested ||
                modal.plan.of(output::OutputKind::GridPointForces).isRequested)
                sink.report(subcaseProblem(modal.subcase.label, base::Severity::Information, "output-not-produced",
                                           "SinglePointConstrForceOutput, MultiPointConstrForceOutput and "
                                           "NodeForceOutput of the modes are not produced on the condensed "
                                           "path of this version (no Kgg is assembled there); run the full path "
                                           "(no condensation) for them"));
            if (modal.plan.modalEffectiveMass().isRequested)
                sink.report(subcaseProblem(
                    modal.subcase.label, base::Severity::Information, "output-not-produced",
                    "ModalEffectiveMassOutput is not produced on the condensed path of this version; run the "
                    "full path (no condensation) for it"));
        }
        if (weightReferenceNode != NO_WEIGHT_REFERENCE_NODE)
            sink.report(subcaseProblem(
                subcases.empty() ? 1 : subcases.front().subcase.label, base::Severity::Information,
                "output-not-produced",
                "PARAM WeightReferenceNode: the grid point weight generator is not produced on the condensed "
                "path of this version; run the full path (no condensation) for it"));
    }
    results.timings.setup += watch.lap();

    for (std::size_t groupIndex = 0; groupIndex < groups.size(); ++groupIndex)
    {
        const std::vector<std::size_t>& group = groups[groupIndex];
        if (cancellation != nullptr)
            cancellation->throwIfCancelled();
        const ModalSubcase& first = subcases[group.front()];
        const EigenMethod& method = first.method;
        if (condensed)
        {
            solveCondensedGroup(CondensedGroupContext{snapshot, model, *condensed, condensedPlans, spcSets, subcases,
                                                      group, groupIndex, kernels, m_options, budget, sink, results,
                                                      watch});
            continue;
        }

        // 3. The constrained stiffness, the mass, the analysis-set ordering, the pencil.
        progress = beginStage(m_options.monitor, "assembly", 1);
        const ConstraintSelection selection{first.subcase.label, first.subcase.spc, first.subcase.mpc, std::nullopt,
                                            first.subcase.contact};
        std::optional<SolvedPreload> preload;
        if (first.preload)
            preload.emplace(snapshot, model, *first.preload, results.preload, budget, sink);
        std::unique_ptr<ElementEigenSystem> elementSystem;
        std::unique_ptr<ConstrainedSystem> assembledSystem;
        if (isFromElements)
        {
            ElementEigenSystem::Inputs inputs;
            inputs.model = &model;
            inputs.selection = selection;
            inputs.thresholds = orderingThresholdsOf(m_options.eigenSolver);
            inputs.transform = linalg::SpectralTransform::Vibration;
            inputs.nonStructuralMass = first.subcase.nonStructuralMass;
            if (preload)
                inputs.constantPreload = preload->state();
            inputs.pool = pool;
            inputs.cancellation = cancellation;
            elementSystem = std::make_unique<ElementEigenSystem>(inputs, budget, sink);
            reportElementPencilOutputs(subcases, group, weightReferenceNode != NO_WEIGHT_REFERENCE_NODE, sink);
        }
        else
        {
            ConstrainedSystemOptions systemOptions;
            systemOptions.structures = m_options.structures;
            // The matrices the connectivity pass kept, released after the first assembly of Kgg: no eigenvalue solve
            // runs with them held, and a constraint set after the first computes its matrices again.
            systemOptions.keptStiffness = &model.keptStiffness();
            systemOptions.releasesKeptStiffness = true;
            if (preload)
                systemOptions.addStiffness = [&](linalg::BlockSparseMatrix& stiffness)
                { differential.assemble(preload->state(), stiffness, pool, cancellation); };
            assembledSystem =
                std::make_unique<ConstrainedSystem>(model, selection, budget, pool, cancellation, sink, systemOptions);
        }
        const ConstrainedSystem& system = isFromElements ? elementSystem->system() : *assembledSystem;
        if (!system.singularityTable().empty())
            results.singularityTables.push_back(system.singularityTable());
        // The mass: assembled on the g set, read by the grid point weight generator, then brought to the n set in
        // place, the blocks its reduction changes saved first: the pencil reads Mnn, the inertia forces of the
        // recovery Mgg (the reduced matrix with its saved blocks), and one matrix holds both.
        std::optional<linalg::BlockSparseMatrix> mass;
        linalg::SavedBlocks savedMass;
        if (!isFromElements)
        {
            mass.emplace(system.pattern(), budget, "mass Mgg");
            // With the non-structural mass set the subcases of the group select (isSameSolve), if any.
            const assembly::NonStructuralMassShares shares(model.elementSet(), first.subcase.nonStructuralMass, budget,
                                                           sink);
            stopOnErrors(sink, "the selected non-structural mass");
            assembly::MassAssembler(model.elementSet(), dofMap, shares,
                                    assembly::MassAssemblyOptions::fromParams(params, first.subcase.label, sink))
                .assemble(*mass, pool, cancellation);
        }
        if (weightReferenceNode != NO_WEIGHT_REFERENCE_NODE && !results.gridPointWeight && mass)
        {
            // PARAM WeightReferenceNode: the rigid-body mass properties, in the units of the input masses (WeightToMass
            // removed).
            base::Vec3 referencePoint{};
            if (weightReferenceNode > 0)
            {
                if (const std::optional<std::int32_t> row = model.index().points().findGrid(weightReferenceNode))
                    referencePoint = dofMap.positionInBasic(*row);
                else
                    assembly::refuseParam(sink, "WeightReferenceNode", "-1, 0 or a grid point of the model");
            }
            const double weightToMass =
                assembly::findRealParam(params, "WeightToMass", first.subcase.label, sink).value_or(1.0);
            const assembly::RigidBodyModes rigid(dofMap, referencePoint, budget);
            base::MatN<6> rigidMass = rigid.rigidBodyMass(*mass, budget);
            if (weightToMass != 0.0)
                rigidMass *= 1.0 / weightToMass;
            results.gridPointWeight = assembly::GridPointWeight::fromRigidBodyMass(
                rigidMass, std::max(weightReferenceNode, 0), referencePoint);
        }
        // Mnn over Mgg (nothing changes without an m set, ConstrainedSystem::hasMset).
        std::optional<linalg::OriginalMatrix> mgg;
        if (mass)
        {
            savedMass = system.reduceSaving(*mass, budget, "mass Mgg (blocks the elimination changed)", pool);
            mgg.emplace(*mass, savedMass);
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

        ModesSolve solve;
        for (const std::size_t s : group)
            solve.subcases.push_back(subcases[s].subcase.label);
        solve.method = method;
        solve.preloadSubcase = first.preloadLabel();
        solve.analysisSetSize = ordering.equationCount();
        results.largestAnalysisSetSize = std::max(results.largestAnalysisSetSize, solve.analysisSetSize);
        linalg::EigenSolution solution;
        if (ordering.equationCount() == 0)
            sink.report(subcaseProblem(first.subcase.label, base::Severity::Warning, "no-free-dof",
                                       "every DOF is constrained: the analysis set is empty and there is no mode"));
        else
        {
            const linalg::DofSelection& dofs = ordering.selection();
            // The block Lanczos solver in memory reads K and M in their node blocks (SparsePencil): no scalar copy of
            // them is made for it. The assembled pencil of the other solvers takes scalar copies.
            const bool isInBlocks = !isFromElements && m_options.eigenSolver.solver == EigenSolver::Lanczos;
            std::optional<linalg::SymmetricCsc> stiffness;
            std::optional<linalg::SymmetricCsc> scalarMass;
            if (!isFromElements && !isInBlocks)
            {
                stiffness.emplace(linalg::SymmetricCsc::fromBlocks(system.knn(), dofs, budget, pool));
                scalarMass.emplace(linalg::SymmetricCsc::fromBlocks(*mass, dofs, budget, pool));
            }
            linalg::FactorOptions factorOptions;
            factorOptions.equationNamer = [&dofMap, &dofs](std::int32_t equation)
            { return equationName(dofMap, static_cast<base::DofIndex>(dofs.dofOfEquation(equation))); };
            factorOptions.cancellation = cancellation;
            const linalg::EigenRequest request = eigenRequestOf(method, AnalysisKind::Modes);
            linalg::LanczosOptions lanczos;
            if (method.blockSize > 0)
                lanczos.blockSize = method.blockSize;
            lanczos.control.cancellation = cancellation;
            lanczos.control.progress = beginStage(m_options.monitor, "eigenvalues", request.modeCount);
            FullPathEigen eigen = solvedUnlessMassless(
                model.elementSet(),
                [&]
                {
                    return isFromElements ? solveFullPathEigen(m_options.eigenSolver, ordering.symbolic(),
                                                               *elementSystem->pencil(),
                                                               elementSystem->productBytes(lanczos.blockSize),
                                                               linalg::SpectralTransform::Vibration, request, lanczos,
                                                               factorOptions, kernels, budget)
                           : isInBlocks ? solveFullPathModes(ordering.symbolic(), system.knn(), *mass, dofs, request,
                                                             lanczos, factorOptions, kernels, budget)
                                        : solveFullPathEigen(m_options.eigenSolver, ordering.symbolic(), *stiffness,
                                                             *scalarMass, linalg::SpectralTransform::Vibration, request,
                                                             lanczos, factorOptions, kernels, budget);
                });
            if (isInBlocks)
            {
                // The modal effective mass multiplies the mass of the analysis set: its scalar copy is made for it
                // alone, now that the factor is gone.
                const bool asksEffectiveMass =
                    std::any_of(group.begin(), group.end(),
                                [&](std::size_t s) { return subcases[s].plan.modalEffectiveMass().isRequested; });
                if (asksEffectiveMass)
                    scalarMass.emplace(linalg::SymmetricCsc::fromBlocks(*mass, dofs, budget, pool));
            }
            results.eigenPencil = isFromElements ? "elements" : "assembled";
            solution = std::move(eigen.solution);
            if (eigen.substructuring)
                results.substructuring = std::move(eigen.substructuring);
            if (eigen.outOfCore)
                results.outOfCore = std::move(eigen.outOfCore);
            results.timings.eigenvalues += watch.lap();

            // 4. The normalisation, the eigenvalue table, the output volume, the tables of the modes.
            solve.scales = scaleEigenvectors(solution.eigenvectors, method, dofMap, dofs, sink);
            solve.eigenvalues = solution.eigenvalues;
            solve.shifts = solution.shifts;
            solve.factorisationCount = solution.factorisationCount;
            solve.verifiedCount = solution.verifiedCount;
            solve.summary = eigenSolveSummaryOf(solution);
            solve.isComplete = solution.isComplete;
            if (!solution.isComplete)
                sink.report(incompleteProblem(first.subcase.label, method, solution));
            else if (solution.eigenvalues.empty())
                sink.report(noModeProblem(first.subcase.label, method, model.elementSet()));
            if (!isFromElements && !solution.eigenvalues.empty() && solution.eigenvalues.front() < 0.0)
            {
                const base::BudgetedBuffer<double> diagonal =
                    linalg::OwnedBlocks(system.knn().pattern(), dofs, budget).diagonalOf(system.knn(), budget);
                if (const std::size_t count = negativeEigenvaluesOf(solution, diagonal.span()); count > 0)
                    sink.report(negativeEigenvaluesProblem(first.subcase.label, count, solution.eigenvalues.front(),
                                                           first.preloadLabel()));
            }
            const std::size_t modes = solution.eigenvalues.size();
            const std::vector<ModeShare> shares = modeSharesOf(subcases, group, modes);
            output::OutputVolumeEstimate estimate(model.elementSet(), dofMap);
            for (std::size_t k = 0; k < group.size(); ++k)
                for (std::size_t mode = 0; mode < shares[k].count; ++mode)
                    estimate.addCase(subcases[group[k]].plan, system.gm().rowCount() > 0,
                                     [](const std::string&) { return true; });
            estimate.requireWithin(m_options.outputLimitBytes.value_or(
                static_cast<std::uint64_t>(OUTPUT_BUDGET_FRACTION * static_cast<double>(budget.available()))));

            progress = beginStage(m_options.monitor, "recovery", modes);
            const ModeRecovery recovery(model, system, "modes", m_options.recoveryRangeElements,
                                        m_options.isRecoveredCaseByCase);
            solve.eigenvectors = linalg::DenseMatrix(budget, gSize, modes, "eigenvectors");
            for (std::size_t mode = 0; mode < modes; ++mode)
            {
                if (cancellation != nullptr)
                    cancellation->throwIfCancelled();
                const base::BudgetedBuffer<double> modeG = recovery.expand(solution.eigenvectors, mode, dofs, budget);
                std::copy(modeG.data(), modeG.data() + gSize, &solve.eigenvectors(0, mode));
            }
            // The strain energies of every mode at once (ModeRecovery::strainEnergyTables), then each mode's tables.
            // per subcase, per mode of its share
            std::vector<std::vector<std::vector<output::ElementResultTable>>> energies;
            std::vector<std::vector<std::vector<output::ElementResultTable>>> elementTables; // the same
            for (std::size_t k = 0; k < group.size(); ++k)
            {
                const std::size_t s = group[k];
                const linalg::ConstDenseMatrixView share = modesOf(solve.eigenvectors.view(), shares[k]);
                energies.push_back(recovery.strainEnergyTables(subcases[s].subcase.label, subcases[s].plan, share,
                                                               budget, pool, cancellation));
                elementTables.push_back(recovery.elementTables(subcases[s].subcase.label, subcases[s].plan, share,
                                                               budget, pool, cancellation));
            }
            for (std::size_t mode = 0; mode < modes; ++mode)
            {
                if (cancellation != nullptr)
                    cancellation->throwIfCancelled();
                const std::span<const double> modeG(&solve.eigenvectors(0, mode), gSize);
                // The stabilisation of the elements against the strain energy of the mode, ½ φᵀ K φ = ½ s² λ with
                // the generalised mass s² (a model without entities).
                if (model.formulation() == nullptr)
                    reportStabilisationEnergy(
                        stabilisationEnergyOf(model.elementSet(), dofMap, modeG, pool),
                        0.5 * solve.scales[mode] * solve.scales[mode] * solution.eigenvalues[mode],
                        base::concatenate({"mode ", std::to_string(mode + 1), " of subcase ",
                                           std::to_string(subcases[group.front()].subcase.label)}),
                        sink);
                for (std::size_t k = 0; k < group.size(); ++k)
                {
                    if (!shares[k].holds(mode))
                        continue;
                    const std::size_t s = group[k];
                    const std::size_t at = mode - shares[k].first;
                    recovery.recover(subcases[s].subcase.label, subcases[s].plan, modeG,
                                     static_cast<std::int32_t>(mode + 1), solution.eigenvalues[mode],
                                     mgg ? &*mgg : nullptr, -solution.eigenvalues[mode], budget, pool, cancellation,
                                     results.arrays, energies[k].empty() ? nullptr : &energies[k][at],
                                     elementTables[k].empty() ? nullptr : &elementTables[k][at]);
                }
                if (progress != nullptr)
                    progress->advance();
            }

            // The modal effective mass of the solve, with the request of the first subcase of the group that asks.
            const ModalSubcase* asksEffectiveMass = nullptr;
            for (const std::size_t s : group)
                if (asksEffectiveMass == nullptr && subcases[s].plan.modalEffectiveMass().isRequested)
                    asksEffectiveMass = &subcases[s];
            for (std::size_t k = 0; k < group.size(); ++k)
            {
                const ModalSubcase& modal = subcases[group[k]];
                ModesSubcaseResult result;
                result.subcase = modal.subcase.label;
                result.solve = results.solves.size();
                result.isFirstOfSolve = k == 0;
                result.firstMode = shares[k].first;
                result.modeCount = shares[k].count;
                result.eigenvalues = eigenvalueTableOf(modal.subcase.label, solution.eigenvalues, solve.scales);
                result.eigenvalues.solveSummary = solve.summary;
                if (k == 0 && asksEffectiveMass != nullptr && scalarMass)
                {
                    const output::ModalEffectiveMassRequest& meff = asksEffectiveMass->plan.modalEffectiveMass();
                    base::Vec3 referencePosition{};
                    std::int32_t referencePoint = 0;
                    if (meff.referencePoint > 0)
                    {
                        if (const std::optional<std::int32_t> row =
                                model.index().points().findGrid(meff.referencePoint))
                        {
                            referencePosition = dofMap.positionInBasic(*row);
                            referencePoint = meff.referencePoint;
                        }
                        else
                            sink.report(subcaseProblem(
                                modal.subcase.label, base::Severity::Warning, "modal-effective-mass-unknown-grid",
                                base::concatenate(
                                    {"ModalEffectiveMassOutput(GRID = ", std::to_string(meff.referencePoint),
                                     "): no such grid point; the reference point is the origin of the "
                                     "basic system"})));
                    }
                    const double weightToMass =
                        assembly::findRealParam(params, "WeightToMass", modal.subcase.label, sink).value_or(1.0);
                    result.modalEffectiveMass = modalEffectiveMassOf(
                        modal.subcase.label, referencePoint, referencePosition, model, dofs, *scalarMass,
                        solution.eigenvectors, solution.eigenvalues, solve.scales, weightToMass, budget, pool);
                }
                results.subcases.push_back(std::move(result));
            }
            results.timings.recovery += watch.lap();
        }
        if (ordering.equationCount() == 0)
            for (std::size_t k = 0; k < group.size(); ++k)
            {
                ModesSubcaseResult result;
                result.subcase = subcases[group[k]].subcase.label;
                result.solve = results.solves.size();
                result.isFirstOfSolve = k == 0;
                result.eigenvalues.subcase = result.subcase;
                results.subcases.push_back(std::move(result));
            }
        results.solves.push_back(std::move(solve));
    }
    results.diagnostics = sink.diagnostics();
    return results;
}

} // namespace oos::solutions
