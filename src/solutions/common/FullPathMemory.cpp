#include "oos/solutions/common/FullPathMemory.hpp"

#include "oos/assembly/assemble/ParamLookup.hpp"
#include "oos/assembly/loads/LoadVectorBuilder.hpp"
#include "oos/base/diagnostics/DiagnosticSink.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/contract/TableRole.hpp"
#include "oos/linalg/eigen/BlockLanczos.hpp"
#include "oos/linalg/eigen/SparsePencil.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/supernodal/ScratchSpool.hpp"
#include "oos/output/arrays/OutputPlan.hpp"
#include "oos/output/volume/OutputVolumeEstimate.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/common/CondensationPlanner.hpp"
#include "oos/solutions/common/EigenMethod.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"

#include <algorithm>
#include <span>
#include <utility>

namespace oos::solutions
{

namespace
{

constexpr std::uint64_t VALUE_BYTES = sizeof(double);
constexpr std::uint64_t ROW_BYTES = sizeof(std::int32_t);
constexpr std::uint64_t OFFSET_BYTES = sizeof(std::int64_t);
// The quantities a basis vector and a case hold on the g set (StaticSolution's Quantity: the displacements, the
// applied loads, the SPC forces, the reduced loads and the residuals; the MPC forces with an m set), and the
// right-hand side of a basis vector on its equations, counted as one more.
constexpr std::uint64_t CASE_QUANTITIES = 5;
// What a run holds per DOF of the g set beside its model, its matrices and its factor: its DOF sets and selections,
// the node graph, the pattern and the ordering, the plan of its solves, and the vectors of one load case with the
// work vectors of its solve (StaticSolution steps 4 and 5).
// Measured as the smallest budget a static run passes in, less its factor, its fronts, its matrices and its model:
// 160 bytes a DOF on a plate of 16 384 ShellQuad4 (99 846 DOFs), 135 on a block of 3 375 SolidHexa (185 856), 164 on
// 8 464 shells of the mixed hybrid formulation (774 462).
constexpr std::uint64_t SETUP_BYTES_PER_DOF = 170;
// What the smallest run reserves whatever its size (the buffers of a run have a smallest capacity).
// Measured: a static run of one rod between two grid points passes in 16.6 kB, of which its terms count 3.3 kB.
constexpr std::uint64_t FIXED_BYTES = 16 * 1024;
// The matrices of an eigenvalue problem: the stiffness, and the mass or the differential stiffness.
constexpr std::uint64_t PENCIL_MATRICES = 2;
// The fronts of an indefinite factorisation (a shifted matrix) beside the peak of Liu's stack: a front is held whole
// while its pivots are chosen, and its old contents while it grows with the pivots delayed to it.
// Measured, the working storage the factorisation of one thread reserved against Liu's stack: 36 MB for 30 MB on a
// plate of 16 384 ShellQuad4, 105 MB for 92 MB on 3 364 shells of the mixed hybrid formulation.
constexpr double INDEFINITE_FRONT_FACTOR = 1.25;
// The margin of an estimate, a share of its sum: the sums were 0.97 to 1.08 of the smallest budgets measured on
// sixteen runs (docs/memory-estimate.md), themselves found within 2 %, so that every estimate is at or above the
// budget measured.
constexpr double MARGIN_SHARE = 0.05;
// The result tables may take half of the memory left once the model is built (OUTPUT_BUDGET_FRACTION of the
// solutions): the budget is at least the model and this many times the tables.
constexpr std::uint64_t OUTPUT_ROOM_FACTOR = 2;

// The sizes every analysis starts from.
struct ModelSizes
{
    std::uint64_t gSetSize = 0;
    std::uint64_t equations = 0;
    std::uint64_t massMatrixBytes = 0;   // one matrix in node blocks on the g set
    std::uint64_t blockMatrixBytes = 0;  // one matrix in node blocks on the g set, and Knn beside it with an m set
    std::uint64_t scalarMatrixBytes = 0; // one linalg::SymmetricCsc of the equations
    std::uint64_t panelBytes = 0;        // the panels of the factor
    std::uint64_t keptFactorBytes = 0;   // the panels and their rows: what a factor holds once made
    bool hasMset = false;
};

// The values of the node blocks of the lower triangle of a matrix on the g set (linalg::SparsePattern: the diagonal
// block of each node whole, and one block per coupling).
std::uint64_t blockValueCount(const linalg::NodeGraph& graph, std::span<const std::uint8_t> dofCounts)
{
    std::uint64_t values = 0;
    for (std::int32_t node = 0; node < graph.nodeCount(); ++node)
    {
        const std::uint64_t dofs = dofCounts[static_cast<std::size_t>(node)];
        std::uint64_t coupled = dofs;
        for (const std::int32_t neighbour : graph.neighbours(node))
            if (neighbour > node)
                coupled += dofCounts[static_cast<std::size_t>(neighbour)];
        values += dofs * coupled;
    }
    return values;
}

ModelSizes sizesOf(const CondensationPlanner& planner, const reduction::InterfaceEstimate& factor)
{
    const AnalysisModel& model = planner.analysisModel();
    ModelSizes sizes;
    sizes.gSetSize = static_cast<std::uint64_t>(model.dofMap().gSetSize());
    sizes.equations = static_cast<std::uint64_t>(factor.dofCount);
    sizes.hasMset = !planner.planGraph().dependents().empty();
    const std::uint64_t blockBytes =
        VALUE_BYTES * blockValueCount(planner.planGraph().graph(), model.nodeDofCounts());
    sizes.massMatrixBytes = blockBytes;
    sizes.blockMatrixBytes = sizes.hasMset ? 2 * blockBytes : blockBytes;
    sizes.scalarMatrixBytes = static_cast<std::uint64_t>(factor.matrixValueCount) * (VALUE_BYTES + ROW_BYTES) +
                              (sizes.equations + 1) * OFFSET_BYTES;
    sizes.panelBytes = static_cast<std::uint64_t>(factor.factorValueCount) * VALUE_BYTES;
    sizes.keptFactorBytes = sizes.panelBytes + static_cast<std::uint64_t>(factor.factorRowCount) * ROW_BYTES;
    return sizes;
}

// The cases of the run: its subcases and its combinations.
std::vector<StaticSubcase> casesOf(const input::ModelSnapshot& snapshot, const FullPathRequest& request)
{
    base::DiagnosticSink scratch; // the problems of the subcases are the run's to report
    std::vector<StaticSubcase> subcases;
    if (snapshot.hasTable(input::TableRole::Subcases))
        subcases = staticSubcasesOf(snapshot, request.subcases, scratch);
    return subcases;
}

// Whether a static run forms its mass (StaticSolution step 4: Mgg for an inertial load, for inertia relief and for
// the grid point weight generator): a solved subcase whose load set holds an inertial load, PARAM InertiaRelief
// (counted whatever the supports of the model, which decide it in the run), or PARAM WeightReferenceNode.
bool needsMass(const AnalysisModel& model, std::span<const StaticSubcase> solved, base::MemoryBudget& budget)
{
    base::DiagnosticSink scratch;
    const input::ParamTable* params = model.params();
    if (assembly::findIntegerParam(params, "WeightReferenceNode", std::nullopt, scratch).value_or(0) > 0)
        return true;
    const assembly::LoadVectorBuilder loads(model.elementSet(), model.dofMap(), budget);
    for (const StaticSubcase& subcase : solved)
    {
        if (assembly::findIntegerParam(params, "InertiaRelief", subcase.label, scratch).value_or(0) != 0)
            return true;
        if (subcase.load && loads.needsMass(*subcase.load))
            return true;
    }
    return false;
}

// The result tables of the run: each subcase's requests, once per case it gives (`casesPerSubcase`: 1 for a static
// subcase, the modes of an eigenvalue subcase).
std::uint64_t outputBytesOf(const input::ModelSnapshot& snapshot, const AnalysisModel& model,
                            const FullPathRequest& request, std::span<const StaticSubcase> subcases,
                            std::size_t casesPerSubcase, bool hasMset)
{
    base::DiagnosticSink scratch;
    output::OutputVolumeEstimate volume(model.elementSet(), model.dofMap());
    const output::EnvelopeAccumulator envelopes(request.envelopes);
    for (const StaticSubcase& subcase : subcases)
    {
        const output::OutputPlan plan =
            output::OutputPlan::forSubcase(snapshot, subcase.tableId, scratch, request.cornerResults);
        for (std::size_t c = 0; c < casesPerSubcase; ++c)
            volume.addCase(plan, hasMset,
                           [&](const std::string& kind) { return request.keepsCaseTables || !envelopes.takes(kind); });
    }
    return volume.totalBytes();
}

// What the Lanczos solver holds for the eigenvalue subcase that asks the most: its bytes and the modes it counts.
struct LanczosNeed
{
    std::uint64_t bytes = 0;
    std::size_t modeCount = 0;
    bool hasOpenCount = false; // a subcase asks every mode of a range: their count is not known
};

LanczosNeed lanczosNeedOf(const input::ModelSnapshot& snapshot, AnalysisKind analysis,
                          std::span<const StaticSubcase> subcases, std::uint64_t equations, bool keepsEigenvectors)
{
    base::DiagnosticSink scratch;
    LanczosNeed need;
    const auto take = [&](const linalg::LanczosOptions& options, const linalg::EigenRequest& request)
    {
        const auto dimension = static_cast<std::size_t>(equations);
        const std::size_t modes = std::min(request.modeCount, dimension);
        need.hasOpenCount = need.hasOpenCount || request.modeCount == 0;
        need.modeCount = std::max(need.modeCount, modes);
        need.bytes = std::max(need.bytes, linalg::BlockLanczos(options).estimateMemoryBytes(
                                              dimension, request, keepsEigenvectors ? modes : 0));
    };
    const AnalysisKind methodKind = analysis == AnalysisKind::Modes ? AnalysisKind::Modes : AnalysisKind::Buckling;
    for (const StaticSubcase& subcase : subcases)
    {
        const std::optional<std::int32_t> methodId = snapshot.subcases().selectedSet(subcase.tableId, "method");
        if (!methodId)
            continue;
        const std::optional<EigenMethod> method =
            readEigenMethod(snapshot, *methodId, methodKind, subcase.label, scratch);
        if (!method)
            continue;
        linalg::LanczosOptions options;
        if (method->blockSize > 0)
            options.blockSize = method->blockSize;
        take(options, eigenRequestOf(*method, methodKind));
    }
    // No method read (a problem of the model the run reports): the solver's defaults for one mode.
    if (need.bytes == 0)
    {
        linalg::EigenRequest request;
        request.modeCount = 1;
        take(linalg::LanczosOptions{}, request);
    }
    return need;
}

// The terms of an estimate, in the order they are added.
struct Terms
{
    std::vector<MemoryTerm> terms; // bounded by the parts of an analysis

    void add(std::string name, std::uint64_t bytes)
    {
        if (bytes > 0)
            terms.push_back({std::move(name), bytes});
    }
    [[nodiscard]] std::uint64_t total() const
    {
        std::uint64_t sum = 0;
        for (const MemoryTerm& term : terms)
            sum += term.bytes;
        return sum;
    }
};

// What every analysis holds whatever it solves: its model, what its setup builds, the factor of its matrix and the
// working storage of its factorisation.
void addCommonTerms(Terms& terms, const ModelSizes& sizes, const reduction::InterfaceEstimate& factor,
                    std::uint64_t modelBytes, bool isIndefinite, bool isFactorOnDisk)
{
    terms.add("model", modelBytes);
    terms.add("DOF sets, pattern, ordering and work vectors", FIXED_BYTES + sizes.gSetSize * SETUP_BYTES_PER_DOF);
    const std::uint64_t onDisk = isFactorOnDisk ? sizes.panelBytes : 0;
    terms.add(isFactorOnDisk ? "rows of the factor (its panels are on the scratch disk)" : "factor",
              sizes.keptFactorBytes - onDisk);
    // The update matrices in the order of one thread (Liu's stack: SymbolicFactor::memoryPeakBytes counts the panels,
    // their rows and the peak of the stack).
    const std::uint64_t stackBytes =
        factor.memoryPeakBytes - std::min<std::uint64_t>(factor.memoryPeakBytes, sizes.keptFactorBytes);
    terms.add("fronts and update matrices of the factorisation",
              isIndefinite ? static_cast<std::uint64_t>(INDEFINITE_FRONT_FACTOR * static_cast<double>(stackBytes))
                           : stackBytes);
}

// A static solve: its stiffness, its mass when it forms one, the vectors of the basis vectors beyond the first (whose
// vectors the setup term counts) and its result tables.
void addStaticTerms(Terms& terms, const ModelSizes& sizes, bool hasMass, std::size_t solvedCount,
                    std::uint64_t outputBytes)
{
    terms.add("stiffness matrices", sizes.blockMatrixBytes + sizes.scalarMatrixBytes);
    terms.add("mass matrix", hasMass ? sizes.massMatrixBytes : 0);
    const std::uint64_t quantities = CASE_QUANTITIES + (sizes.hasMset ? 1 : 0);
    const std::uint64_t moreVectors = solvedCount > 1 ? solvedCount - 1 : 0;
    terms.add("vectors of the load cases", sizes.gSetSize * VALUE_BYTES * moreVectors * (quantities + 1));
    terms.add("result tables", outputBytes);
}

// An eigenvalue solve: the two matrices of its pencil and the shifted matrix, the Lanczos basis with the eigenvectors,
// the eigenvectors on the g set for the recovery, and its result tables.
void addEigenTerms(Terms& terms, const ModelSizes& sizes, const FullPathRequest& request, const LanczosNeed& lanczos,
                   std::uint64_t outputBytes)
{
    const bool isModes = request.analysis == AnalysisKind::Modes;
    // The stiffness and the second matrix of the pencil (the mass, or the differential stiffness) in node blocks and
    // as scalar copies, and the shifted matrix; normal modes keep the non-zero terms of a coupled mass too
    // (linalg::SparsePencil::COMPACT_MASS_SHARE of a scalar copy at most; a lumped mass keeps its diagonal, less).
    // The out-of-core solver assembles none: it reads the elements.
    const auto compactMassBytes = static_cast<std::uint64_t>(linalg::SparsePencil::COMPACT_MASS_SHARE *
                                                             static_cast<double>(sizes.scalarMatrixBytes));
    if (request.eigenSolver != EigenSolver::OutOfCore)
    {
        terms.add(isModes ? "stiffness, mass and shifted matrices"
                          : "stiffness, differential stiffness and shifted matrices",
                  PENCIL_MATRICES * sizes.blockMatrixBytes + (PENCIL_MATRICES + 1) * sizes.scalarMatrixBytes +
                      (isModes ? compactMassBytes : 0));
    }
    else
    {
        // The spool of the factor in scratch files: each thread that writes panels appends them through a block of
        // its own, and the converged vectors beyond the memory go through one more.
        terms.add("blocks of the scratch spool",
                  (request.threadCount + 1) * linalg::ScratchSpool::DEFAULT_BLOCK_BYTES);
    }
    terms.add("Lanczos basis and eigenvectors", lanczos.bytes);
    terms.add("eigenvectors on the g set", sizes.gSetSize * VALUE_BYTES * lanczos.modeCount);
    terms.add("result tables", outputBytes);
}

} // namespace

FullPathMemory estimateFullPathMemory(const input::ModelSnapshot& snapshot, const CondensationPlanner& planner,
                                      const reduction::InterfaceEstimate& factor, const FullPathRequest& request,
                                      base::MemoryBudget& budget)
{
    FullPathMemory estimate;
    const bool isEigen = request.analysis == AnalysisKind::Modes || request.analysis == AnalysisKind::Buckling ||
                         request.analysis == AnalysisKind::TrimPreloadedBuckling;
    if (isEigen && request.eigenSolver == EigenSolver::Substructuring)
    {
        estimate.note = "the memory of multilevel substructuring is not estimated: it depends on the modes its "
                        "subtrees keep, known once they are solved";
        return estimate;
    }
    const AnalysisModel& model = planner.analysisModel();
    const ModelSizes sizes = sizesOf(planner, factor);
    const std::vector<StaticSubcase> cases = casesOf(snapshot, request);
    // The solved subcases: a combination holds nothing of its own before the recovery.
    std::vector<StaticSubcase> subcases = cases;
    std::erase_if(subcases, [](const StaticSubcase& subcase) { return subcase.isCombination; });

    Terms terms;
    std::uint64_t outputBytes = 0;
    const bool isOutOfCore = isEigen && request.eigenSolver == EigenSolver::OutOfCore;
    addCommonTerms(terms, sizes, factor, request.modelBytes, isEigen, isOutOfCore);
    if (!isEigen)
    {
        // Every case gives its tables, a combination too.
        outputBytes = outputBytesOf(snapshot, model, request, cases, 1, sizes.hasMset);
        // A trim forms the mass for its inertial loads whatever its subcases select.
        const bool isTrim = request.analysis == AnalysisKind::StaticAeroelastic;
        addStaticTerms(terms, sizes, isTrim || needsMass(model, subcases, budget), subcases.size(), outputBytes);
        if (isTrim)
            estimate.note = "the aerodynamic matrices and the flexibility solves of the trim are not counted";
    }
    else
    {
        // The out-of-core solver keeps in memory as many converged vectors as the rest allows: none counted.
        const LanczosNeed lanczos =
            lanczosNeedOf(snapshot, request.analysis, subcases, sizes.equations, !isOutOfCore);
        outputBytes = outputBytesOf(snapshot, model, request, subcases, std::max<std::size_t>(1, lanczos.modeCount),
                                    false);
        addEigenTerms(terms, sizes, request, lanczos, outputBytes);
        if (request.analysis != AnalysisKind::Modes)
        {
            // The static preload of a buckling analysis is a static solve of its own, made before the eigenvalues with
            // its stiffness assembled and its factor in memory whatever the eigenvalue solver: the larger of the two.
            Terms preload;
            addCommonTerms(preload, sizes, factor, request.modelBytes, false, false);
            addStaticTerms(preload, sizes, needsMass(model, subcases, budget), 1, 0);
            if (preload.total() > terms.total())
                terms = std::move(preload);
        }
        if (lanczos.hasOpenCount)
            estimate.note = "a subcase asks every mode of a range: the vectors of the modes found are not counted, "
                            "their number being known after the solve";
        if (isOutOfCore)
            estimate.note = base::concatenate(
                {estimate.note, estimate.note.empty() ? "" : "; ", "the factor (", base::formatBytes(sizes.panelBytes),
                 " for each shift held) is on the scratch disk, and the converged vectors beyond the memory with it"});
    }

    terms.add("margin of the estimate", static_cast<std::uint64_t>(MARGIN_SHARE * static_cast<double>(terms.total())));
    // The room the run asks for its result tables.
    const std::uint64_t outputRoom = request.modelBytes + OUTPUT_ROOM_FACTOR * outputBytes;
    if (outputRoom > terms.total())
        terms.add("room kept free for the result tables (they may take half of the memory left)",
                  outputRoom - terms.total());

    estimate.isEstimated = true;
    estimate.memoryBytes = terms.total();
    estimate.terms = std::move(terms.terms);
    std::stable_sort(estimate.terms.begin(), estimate.terms.end(),
                     [](const MemoryTerm& a, const MemoryTerm& b) { return a.bytes > b.bytes; });
    return estimate;
}

} // namespace oos::solutions
