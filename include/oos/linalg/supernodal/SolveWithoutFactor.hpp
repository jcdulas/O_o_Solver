#pragma once

#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseKernels.hpp"
#include "oos/linalg/dense/DenseMatrixView.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"
#include "oos/linalg/supernodal/PartialFactor.hpp"
#include "oos/linalg/supernodal/PivotDiagnostics.hpp"
#include "oos/linalg/supernodal/SupernodalFactor.hpp"
#include "oos/linalg/symbolic/SymbolicFactor.hpp"

#include <cstddef>
#include <cstdint>

namespace oos::linalg
{

// The backward sweep by regions of a solve without the factor for one region bound (SolveWithoutFactor, and the recovery of
// PartialFactor::recoverWithoutFactor): the panels the forward run keeps (the top of the tree), the subtrees factorised
// again for the regions below it and their flops, and the most panel values kept at once. Measured by a solve, or
// planned from the symbolic factor alone (SolveWithoutFactor::regionCost): the same figures.
struct RegionSweepCost
{
    std::int64_t regionValues = 0;   // the bound (panel values, in WorkspacePool's size classes)
    std::int64_t topValues = 0;      // the panels of the top kept from the forward run
    std::int64_t keptValues = 0;     // the most panel values kept at once (the top, or one region run)
    std::int64_t regionRunCount = 0; // the subtrees factorised again
    double recomputedFlops = 0.0;    // their factorisation's flops (FactorSchedule::supernodeFlops)
};

// What a solve without the factor reserves, from the symbolic factor alone (SolveWithoutFactor::estimate): the releasing
// factorisation's figures (PartialFactor::estimateWithoutFactor, no trailing set: the skeleton, the pivots, the
// working storage and the resident panels of a run, the accumulators of the forward sweep), every panel of the factor
// it does not keep, and the flops of one factorisation.
struct SolveWithoutFactorEstimate
{
    WithoutFactorEstimate run;
    std::int64_t panelValues = 0; // every panel, in WorkspacePool's size classes
    double flopCount = 0.0;
    std::int32_t supernodeCount = 0;

    // The bytes of a solve of `columnCount` right-hand sides by regions of at most regionValues panel values (at least
    // the largest panel: a region holds one; above panelValues, every panel kept from the forward run).
    [[nodiscard]] std::uint64_t bytes(std::size_t columnCount, std::int64_t regionValues) const noexcept;
};

// What a solve without the factor did.
struct SolveWithoutFactorResult
{
    PivotDiagnostics diagnostics; // the ratio test of its factorisation (SupernodalFactor's)
    FactorWorkspaceUsage workspace;
    RegionSweepCost regions;
};

// The solve of a positive definite system A·X = B without keeping its factor (releasing factorisation): the interface
// problem of a condensed analysis whose factor does not fit.
//
// Method: the multifrontal factorisation that keeps no factor (ReleasingFactorisation: each panel made in a block of its own and
// released once used), FactorSolve's forward sweep run unit by unit as the panels are made, keeping the panels of the
// top of the tree up to the bound; the diagonal from the pivots kept; then the backward sweep top-down: the top's
// panels, then each subtree below it factorised again with as many of its top supernodes kept as fit the bound (at
// least its root), swept and released, its rest a forest handled the same way (the recovery by regions of a
// unit carried to a complete factor). Every panel is the factor's (the same fronts, kernels and schedule) and every
// value keeps FactorSolve's chain of terms, so X has the bits of FactorSolve::solve on a SupernodalFactor of the same
// symbolic factor, matrix and kernel family, whatever the bound and the threads.
//
// Cost: the forward run is one factorisation; the regions factorise again the subtrees below the top (none when the
// bound holds every panel: the factor made for the solve and released after it). Every right-hand side is swept in
// the one pass: a later solve factorises again.
//
// Thread-safety: stateless; the calls share nothing. Ownership: none (the caller's matrices outlive the call).
class SolveWithoutFactor
{
public:
    // B ← A⁻¹·B (B of symbolic.dofCount() rows, in the equation numbering of the matrix), by regions of at most
    // regionValues panel values. Throws std::invalid_argument when the matrix or B do not have the symbolic factor's
    // dimension, the symbolic factor has a trailing set, or the options are not positive definite; MemoryBudgetError
    // before any numeric work; SingularityError for a zero pivot or when the ratio test fails and the policy stops (a
    // mechanism, as SupernodalFactor::factorise); OperationCancelledError.
    [[nodiscard]] static SolveWithoutFactorResult solve(const SymbolicFactor& symbolic, const SymmetricCsc& matrix,
                                                   DenseMatrixView rightHandSides, const DenseKernels& kernels,
                                                   const FactorOptions& options, base::MemoryBudget& budget,
                                                   std::int64_t regionValues);

    // An upper bound of what solve() reserves with a pool of threadCount threads (the right-hand sides are the
    // caller's), from the symbolic factor alone.
    [[nodiscard]] static SolveWithoutFactorEstimate estimate(const SymbolicFactor& symbolic, std::size_t threadCount);
    // The regions solve() sweeps with this bound, from the symbolic factor alone (the figures solve() reports).
    [[nodiscard]] static RegionSweepCost regionCost(const SymbolicFactor& symbolic, std::int64_t regionValues);
};

} // namespace oos::linalg
