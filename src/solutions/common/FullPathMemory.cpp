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
#include "oos/reduction/plan/PlanGraph.hpp"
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
// The vectors of the g set a solved subcase beyond the first adds to the solve and the recovery (StaticSolution steps
// 5 and 6): the quantities of its basis vector (the displacements, the applied loads, the SPC forces, the reduced
// loads, the residuals, the enforced displacements), its right-hand side, and its share of the products and of the
// combined cases; one more with an m set (the MPC forces).
// Measured: an assembly of 36 panels with a load case each (104 544 DOFs, the displacements of every grid point
// asked) passes in 553 MB, which is 8.8 vectors a case beyond its model, its stiffness, its factor and its tables.
constexpr std::uint64_t CASE_VECTORS = 9;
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
// The margin of an estimate, a share of its sum: the sums were 1.00 to 1.09 of the smallest budgets measured on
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
    std::uint64_t blockMatrixBytes = 0;  // one matrix in node blocks on the g set
    // The blocks of a matrix the elimination of the dependent DOFs changes, saved before it when the matrix is read
    // on the g set afterwards (linalg::SavedBlocks: the stiffness, the mass of normal modes); nothing without an m set.
    std::uint64_t savedBlockBytes = 0;
    std::uint64_t scalarMatrixBytes = 0; // one linalg::SymmetricCsc of the equations
    std::uint64_t blockIndexBytes = 0;   // the index a factorisation reads the blocks through (linalg::OwnedBlocks)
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

// The blocks of the lower triangle of a matrix on the g set: one per node and one per coupling.
std::uint64_t blockCount(const linalg::NodeGraph& graph)
{
    return static_cast<std::uint64_t>(graph.nodeCount()) + static_cast<std::uint64_t>(graph.adjacencySize()) / 2;
}

// The DOFs of the nodes the relations of a node read (the terms of the rows of its dependent DOFs).
std::uint64_t relationDofsOf(const reduction::PlanGraph& plan, std::span<const std::uint8_t> dofCounts,
                             std::int32_t node)
{
    std::uint64_t dofs = 0;
    for (const reduction::DependentPoint& entry : plan.dependentsOf(node))
        for (const std::int32_t independent : entry.independentNodes)
            dofs += dofCounts[static_cast<std::size_t>(independent)];
    return dofs;
}

// A bound of what linalg::SavedBlocks holds of a matrix on the g set: the blocks the elimination of the dependent
// DOFs changes (assembly::MsetElimination::changedBlocks), their values and, per block, its index and the place of
// its values. For a node D with dependent DOFs, T(D) the nodes its relations read: the blocks of T(D) with D, with
// the nodes coupled to D, with T(D) and with T(E) for each node E coupled to D. A block several nodes change is
// counted for each of them, a block of two nodes of T for both: the bound is at most the matrix with an entry per
// block.
std::uint64_t savedBlockBytesBound(const reduction::PlanGraph& plan, std::span<const std::uint8_t> dofCounts,
                                   std::uint64_t matrixBytes)
{
    const linalg::NodeGraph& graph = plan.graph();
    const std::uint64_t entryBytes = 2 * OFFSET_BYTES;
    std::uint64_t bytes = 0;
    std::int32_t lastNode = -1;
    for (const reduction::DependentPoint& entry : plan.dependents())
    {
        // The dependents come sorted by node: a node with several relations is taken once.
        if (entry.node == lastNode)
            continue;
        lastNode = entry.node;
        std::uint64_t relationNodes = 0;
        for (const reduction::DependentPoint& own : plan.dependentsOf(entry.node))
            relationNodes += own.independentNodes.size();
        const std::uint64_t relationDofs = relationDofsOf(plan, dofCounts, entry.node);
        std::uint64_t otherNodes = 1 + relationNodes + graph.neighbours(entry.node).size();
        std::uint64_t otherDofs = dofCounts[static_cast<std::size_t>(entry.node)] + relationDofs;
        for (const std::int32_t neighbour : graph.neighbours(entry.node))
        {
            otherDofs += dofCounts[static_cast<std::size_t>(neighbour)] + relationDofsOf(plan, dofCounts, neighbour);
            for (const reduction::DependentPoint& coupled : plan.dependentsOf(neighbour))
                otherNodes += coupled.independentNodes.size();
        }
        bytes += VALUE_BYTES * relationDofs * otherDofs + entryBytes * relationNodes * otherNodes;
    }
    return std::min(bytes, matrixBytes + entryBytes * blockCount(graph));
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
    sizes.blockMatrixBytes = blockBytes;
    sizes.savedBlockBytes = savedBlockBytesBound(planner.planGraph(), model.nodeDofCounts(), blockBytes);
    sizes.scalarMatrixBytes = static_cast<std::uint64_t>(factor.matrixValueCount) * (VALUE_BYTES + ROW_BYTES) +
                              (sizes.equations + 1) * OFFSET_BYTES;
    // Per block its index and its column node, per node its first equation, its place among the owners and the start
    // of its blocks.
    sizes.blockIndexBytes = blockCount(planner.planGraph().graph()) * (OFFSET_BYTES + ROW_BYTES) +
                            static_cast<std::uint64_t>(planner.planGraph().graph().nodeCount()) *
                                (OFFSET_BYTES + 2 * ROW_BYTES);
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

// What the Lanczos solver holds for the eigenvalue subcase that asks the most, in each phase: its bytes, and the modes
// it counts.
struct LanczosNeed
{
    linalg::LanczosMemory memory;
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
        const linalg::LanczosMemory memory =
            linalg::BlockLanczos(options).estimateMemory(dimension, request, keepsEigenvectors ? modes : 0);
        need.memory.besideFactorisation = std::max(need.memory.besideFactorisation, memory.besideFactorisation);
        need.memory.besideFactor = std::max(need.memory.besideFactor, memory.besideFactor);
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
    if (need.memory.besideFactor == 0)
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

// What a run holds from its setup to its end: its model and what the setup builds.
void addModelTerms(Terms& terms, const ModelSizes& sizes, std::uint64_t modelBytes)
{
    terms.add("model", modelBytes);
    terms.add("DOF sets, pattern, ordering and work vectors", FIXED_BYTES + sizes.gSetSize * SETUP_BYTES_PER_DOF);
}

// The factor (its rows alone when its panels go to the scratch disk).
void addFactorTerm(Terms& terms, const ModelSizes& sizes, bool isFactorOnDisk)
{
    const std::uint64_t onDisk = isFactorOnDisk ? sizes.panelBytes : 0;
    terms.add(isFactorOnDisk ? "rows of the factor (its panels are on the scratch disk)" : "factor",
              sizes.keptFactorBytes - onDisk);
}

// A factorisation: the factor and the working storage.
void addFactorisationTerms(Terms& terms, const ModelSizes& sizes, const reduction::InterfaceEstimate& factor,
                           bool isIndefinite, bool isFactorOnDisk)
{
    addFactorTerm(terms, sizes, isFactorOnDisk);
    // The update matrices in the order of one thread (Liu's stack: SymbolicFactor::memoryPeakBytes counts the panels,
    // their rows and the peak of the stack).
    const std::uint64_t stackBytes =
        factor.memoryPeakBytes - std::min<std::uint64_t>(factor.memoryPeakBytes, sizes.keptFactorBytes);
    terms.add("fronts and update matrices of the factorisation",
              isIndefinite ? static_cast<std::uint64_t>(INDEFINITE_FRONT_FACTOR * static_cast<double>(stackBytes))
                           : stackBytes);
}

// What a static solve asks beside its stiffness and its factor.
struct StaticNeeds
{
    bool hasMass = false;           // it forms the mass in node blocks
    bool isMassFormedFirst = false; // before the factorisation (a trim), not after it (a static run)
    std::size_t solvedCount = 1;    // the solved subcases
    std::uint64_t outputBytes = 0;  // its result tables
};

// The phase of a static solve that holds the most. Its factorisation: the stiffness in node blocks (Knn written over
// Kgg, with the blocks of Kgg the elimination changed), which the factorisation reads as they are through the index
// of linalg::BlockFrontSource, the factor and its working storage.
// Or its solve and recovery: the stiffness, the mass when it forms one, the factor, the vectors of the load cases
// beyond the first (whose vectors the setup term counts) and the result tables; the working storage of the
// factorisation is released by then.
Terms staticTerms(const ModelSizes& sizes, const reduction::InterfaceEstimate& factor, std::uint64_t modelBytes,
                  const StaticNeeds& needs)
{
    Terms factorisation;
    addModelTerms(factorisation, sizes, modelBytes);
    factorisation.add("stiffness matrix", sizes.blockMatrixBytes + sizes.savedBlockBytes + sizes.blockIndexBytes);
    factorisation.add("mass matrix", needs.hasMass && needs.isMassFormedFirst ? sizes.massMatrixBytes : 0);
    addFactorisationTerms(factorisation, sizes, factor, false, false);

    Terms recovery;
    addModelTerms(recovery, sizes, modelBytes);
    recovery.add("stiffness matrix", sizes.blockMatrixBytes + sizes.savedBlockBytes);
    recovery.add("mass matrix", needs.hasMass ? sizes.massMatrixBytes : 0);
    recovery.add("factor", sizes.keptFactorBytes);
    const std::uint64_t moreCases = needs.solvedCount > 1 ? needs.solvedCount - 1 : 0;
    recovery.add("vectors of the load cases",
                 sizes.gSetSize * VALUE_BYTES * moreCases * (CASE_VECTORS + (sizes.hasMset ? 1 : 0)));
    recovery.add("result tables", needs.outputBytes);
    return recovery.total() > factorisation.total() ? recovery : factorisation;
}

// The matrices of the pencil of an eigenvalue solve, held from its first factorisation to its recovery. The shifted
// matrix is not formed (it goes to the factorisation front by front).
// - Normal modes read K and M in their node blocks (linalg::SparsePencil on blocks): the blocks of both and their
//   index, the blocks of both the elimination changed (the recovery reads Kgg and Mgg), and for the products of the
//   mass its diagonal and at most linalg::SparsePencil::COMPACT_MASS_SHARE of a scalar copy (the terms that are not
//   zero of a lumped mass with offsets, or of a coupled mass that stores mostly zeros; the products of any other
//   coupled mass read its blocks).
// - Buckling reads K and K_d in their node blocks (linalg::BucklingPencil on blocks), factorisations and products:
//   the blocks of both and their index, and the blocks of K the elimination changed (nothing reads K_d on the g set
//   once it is reduced).
// - The out-of-core solver assembles none: it reads the elements, and writes its panels through the blocks of its
//   spool.
void addPencilTerms(Terms& terms, const ModelSizes& sizes, const FullPathRequest& request)
{
    const bool isModes = request.analysis == AnalysisKind::Modes;
    if (request.eigenSolver == EigenSolver::OutOfCore)
    {
        // Each thread that writes panels appends them through a block of its own, and the converged vectors beyond
        // the memory go through one more.
        terms.add("blocks of the scratch spool",
                  (request.threadCount + 1) * linalg::ScratchSpool::DEFAULT_BLOCK_BYTES);
    }
    else if (isModes)
    {
        const auto compactMassBytes = static_cast<std::uint64_t>(linalg::SparsePencil::COMPACT_MASS_SHARE *
                                                                 static_cast<double>(sizes.scalarMatrixBytes));
        const std::uint64_t massProducts = sizes.equations * VALUE_BYTES + compactMassBytes;
        terms.add("stiffness and mass matrices",
                  PENCIL_MATRICES * (sizes.blockMatrixBytes + sizes.savedBlockBytes) + sizes.blockIndexBytes +
                      massProducts);
    }
    else
    {
        terms.add("stiffness and differential stiffness matrices",
                  PENCIL_MATRICES * sizes.blockMatrixBytes + sizes.savedBlockBytes + sizes.blockIndexBytes);
    }
}

// The phase of an eigenvalue solve that holds the most, with the matrices of its pencil in each:
// - a factorisation, its working storage, and the eigenvectors the earlier shifts found;
// - a Lanczos run on the factor: the basis and the eigenvectors (the working storage of the factorisation is released
//   by then, and the basis before the next factorisation);
// - the recovery, the factor gone: the eigenvectors, then on the g set, and the result tables.
Terms eigenTerms(const ModelSizes& sizes, const reduction::InterfaceEstimate& factor, const FullPathRequest& request,
                 const LanczosNeed& lanczos, std::uint64_t outputBytes)
{
    const bool isOutOfCore = request.eigenSolver == EigenSolver::OutOfCore;
    Terms factorisation;
    addModelTerms(factorisation, sizes, request.modelBytes);
    addPencilTerms(factorisation, sizes, request);
    addFactorisationTerms(factorisation, sizes, factor, true, isOutOfCore);
    factorisation.add("eigenvectors", lanczos.memory.besideFactorisation);

    Terms run;
    addModelTerms(run, sizes, request.modelBytes);
    addPencilTerms(run, sizes, request);
    addFactorTerm(run, sizes, isOutOfCore);
    run.add("Lanczos basis and eigenvectors", lanczos.memory.besideFactor);

    Terms recovery;
    addModelTerms(recovery, sizes, request.modelBytes);
    addPencilTerms(recovery, sizes, request);
    recovery.add("eigenvectors", (sizes.equations + sizes.gSetSize) * VALUE_BYTES * lanczos.modeCount);
    recovery.add("result tables", outputBytes);

    Terms& largest = run.total() > factorisation.total() ? run : factorisation;
    return recovery.total() > largest.total() ? recovery : largest;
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
    if (!isEigen)
    {
        // Every case gives its tables, a combination too.
        outputBytes = outputBytesOf(snapshot, model, request, cases, 1, sizes.hasMset);
        // A trim forms the mass for its inertial loads whatever its subcases select, before it factorises.
        const bool isTrim = request.analysis == AnalysisKind::StaticAeroelastic;
        const StaticNeeds needs{isTrim || needsMass(model, subcases, budget), isTrim, subcases.size(), outputBytes};
        terms = staticTerms(sizes, factor, request.modelBytes, needs);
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
        terms = eigenTerms(sizes, factor, request, lanczos, outputBytes);
        if (request.analysis != AnalysisKind::Modes)
        {
            // The static preload of a buckling analysis is a static solve of its own, made before the eigenvalues with
            // its stiffness assembled and its factor in memory whatever the eigenvalue solver: the larger of the two.
            Terms preload =
                staticTerms(sizes, factor, request.modelBytes, {needsMass(model, subcases, budget), false, 1, 0});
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
