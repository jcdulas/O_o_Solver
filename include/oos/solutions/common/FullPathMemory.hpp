#pragma once

#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/output/envelopes/EnvelopeAccumulator.hpp"
#include "oos/reduction/plan/InterfaceEstimate.hpp"
#include "oos/solutions/common/FullPathEigen.hpp"
#include "oos/solutions/common/RunCatalog.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace oos::solutions
{

class CondensationPlanner;

// One part of the memory an analysis holds at its peak.
struct MemoryTerm
{
    std::string name;
    std::uint64_t bytes = 0;
};

// The run whose full path is estimated: the analysis and what its settings change of its memory.
struct FullPathRequest
{
    AnalysisKind analysis = AnalysisKind::Statics;
    std::vector<base::EntityId> subcases; // the subcases of the run; empty: every subcase of the Case Control
    std::optional<bool> cornerResults;    // as StaticOptions::cornerResults
    // Statics: the envelopes, and whether the per-case tables of their kinds are kept (StaticOptions).
    std::vector<output::EnvelopeSpec> envelopes;
    bool keepsCaseTables = true;
    // Normal modes and buckling: the eigenvalue solver of the run.
    EigenSolver eigenSolver = EigenSolver::Lanczos;
    // The threads of the run. The estimate does not depend on them, but for the solver with its factor in scratch
    // files, where each thread that writes holds a block of the spool.
    std::size_t threadCount = 1;
    // What the model of the analysis holds in the budget before its first matrix (the analysis model: its index, its
    // elements, its DOF map and connectivity, the model of an element formulation): measured on the planner's own,
    // which is the model a run builds.
    std::uint64_t modelBytes = 0;
};

// The memory the full path of an analysis is estimated to need, before any matrix exists.
struct FullPathMemory
{
    bool isEstimated = false;      // false: `note` says why (a solver whose memory is not estimated)
    std::uint64_t memoryBytes = 0; // the smallest memory budget the run is estimated to pass in
    // What the run holds at its peak, largest first; they sum to memoryBytes.
    std::vector<MemoryTerm> terms;
    std::string note; // what the estimate leaves out or assumes, in a sentence; empty when nothing
};

// The memory of the full path of `request` on the model of `planner`, from `factor`, the planner's estimate of the
// factorisation of the whole model (CondensationPlanner::fullPathEstimate). Nothing is assembled.
//
// The sum of what the full path holds, each part sized as the run sizes it:
// - the model (FullPathRequest::modelBytes);
// - what the setup builds and the vectors of one load case, a measured share per DOF of the g set;
// - its matrices: the stiffness in node blocks on the g set (the lower triangle of the blocks of the stiffness
//   pattern: linalg::SparsePattern), Knn written over Kgg when a relation makes DOFs dependent, with the blocks of
//   Kgg the elimination changes (ConstrainedSystem; a bound of them from the relations and the couplings of their
//   nodes, at most a second matrix); a static factorisation reads these blocks as they are
//   (linalg::BlockFrontSource), and so do normal modes, which hold the blocks of the mass too and, for its products,
//   its diagonal and at most a third of a scalar copy of it (linalg::SymmetricCsc: 8 bytes a value and 4 a row), and
//   buckling, which holds the blocks of K_d too (its products read the blocks: linalg::BlockProduct). No analysis
//   forms a shifted matrix: it goes to the factorisation front by front; a static run holds the mass in node blocks
//   when it forms it (an inertial load, inertia relief, the grid point weight), a trim always;
// - the factor: its panels and their rows, as the symbolic analysis counts them;
// - the fronts and update matrices of the factorisation in the order of one thread (the peak of Liu's stack,
//   linalg::SymbolicFactor::memoryPeakBytes). On several threads a run takes the parallel order of the factorisation
//   when the memory allows it and the order of one thread when it does not: the smallest budget is that of one
//   thread, whatever the threads of the run; an indefinite factorisation (a shifted matrix) holds a measured share
//   more; with its factor in scratch files, the blocks the threads write the spool through (linalg::ScratchSpool);
// - normal modes and buckling: the basis of the Lanczos solver and the eigenvectors (linalg::BlockLanczos::
//   estimateMemoryBytes with the request of the subcase that asks the most);
// - statics: the vectors of the basis vectors of the loads beyond the first (StaticSolution step 5), with as many
//   basis vectors as solved subcases (an upper bound: cases that share their loads share a vector);
// - the result tables (output::OutputVolumeEstimate), which the run refuses above half of the memory left once the
//   model is built: the budget is at least the model and twice the tables.
// A static solve is the larger of its two phases: its factorisation (the stiffness, the factor and its working
// storage), or its solve and recovery (the stiffness, the mass, the factor, the vectors and the tables), the working
// storage of the factorisation being released between them. A buckling analysis is the larger of its static preload
// (a static solve of its own, its factor in memory whatever the eigenvalue solver) and of its eigenvalue solve. An
// eigenvalue solve is the larger of its three phases: a factorisation, a Lanczos run on the factor (the working storage
// of the factorisation released), the recovery of the modes (the factor released). A margin of 5 % of the sum is added,
// the spread of the sums around the smallest budgets measured.
//
// The estimate is the smallest budget the run passes in, not what it uses when it is given more: with memory to
// spare a run keeps element matrices between its passes and factorises in the parallel order
// (docs/memory-estimate.md gives the estimates beside the smallest budgets measured by bisection).
//
// Not estimated: multilevel substructuring (its memory depends on the modes its subtrees keep). Left out, and said in
// the note: the aerodynamic matrices of a trim; the vectors of a request of every mode of a range, whose count is not
// known before the solve.
//
// `budget`: where the reading of the loads reserves its index while the estimate is made.
// Throws std::invalid_argument for a subcase the Case Control does not have, MemoryBudgetError.
[[nodiscard]] FullPathMemory estimateFullPathMemory(const input::ModelSnapshot& snapshot,
                                                    const CondensationPlanner& planner,
                                                    const reduction::InterfaceEstimate& factor,
                                                    const FullPathRequest& request, base::MemoryBudget& budget);

} // namespace oos::solutions
