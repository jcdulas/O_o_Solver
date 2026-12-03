#pragma once

#include "oos/output/arrays/OutputPlan.hpp"
#include "oos/reduction/plan/CondensationPlan.hpp"
#include "oos/solutions/common/PathChoice.hpp"

#include <cstdint>
#include <span>

namespace oos::solutions
{

// What a recovered unit adds to the time of the condensed path, as a share of the factorisation of its interior: its
// interior factor made again when it was released, or its solves on the boundary basis and the cases when it was
// kept, and the second pass over its elements.
// Measured on twelve threads with the units cut by the solver (28 of them). With every unit recovered (the
// displacements of every grid point asked): on a plate of 160 000 ShellQuad4 in one component (964 806 DOFs, one load
// case), the condensed path took 1.6 times the time of the full path; on an assembly of 36 panels joined by
// fasteners (969 624 DOFs, 36 load cases), 1.3 times, the recovery of 27 more units taking 2.4 times the condensation
// of the 28. With the displacements of one panel asked on that assembly, 0.9 times.
// With 2, the estimate gives 1.95 to 2.05 on these models when every unit is recovered (the full path is then taken,
// PATH_TIME_MARGIN) and 1.06 to 1.15 when one is (a tie: the size rule), as measured (docs/benchmarks/condensation).
// It was 1 while the interface problem was ordered on the units alone, whose estimate was twice what it is
// (InterfaceEstimate::orderOfLeastWork): with 1 the estimate of every unit recovered would now be 1.5, a tie.
inline constexpr double RECOVERY_FLOP_SHARE = 2.0;

// The estimated costs of both paths of a static analysis, as choosePath reads them, and what they were made from.
struct PathCostEstimate
{
    PathCost full;      // its time; its memory is the caller's to give (estimateFullPathMemory)
    PathCost condensed; // its time; its memory is left to its memory plan (not given)
    std::int64_t dofCount = 0;         // the DOFs of the full path's factorisation
    std::uint64_t fullFactorBytes = 0; // the memory peak of the full path's factorisation
    std::int64_t condensedUnitCount = 0;
    std::int64_t recoveredUnitCount = 0; // the condensed units an output request reaches
};

// The costs of both paths from a condensation plan, whose symbolic analyses count the operations of every
// factorisation before any matrix exists:
// - the full path: the factorisation of the whole model (CondensationPlan::fullPathEstimate). Its memory is not
//   given here: the choice reads the estimate of the whole run (estimateFullPathMemory: the model, the matrices,
//   the factorisation, the vectors and the result tables), which the caller makes while the planner lives;
// - the condensed path: the condensation of every condensed unit, the interface problem, and for each unit an output
//   request reaches (`outputs`, one plan per subcase: a point or an element of the unit in a requested table) its
//   recovery, RECOVERY_FLOP_SHARE of its condensation.
// Times at reduction::ESTIMATE_FLOP_RATE on one thread: the choice reads their ratio, which the threads change little
// (both paths factorise on the same pool).
[[nodiscard]] PathCostEstimate estimatePathCosts(const reduction::CondensationPlan& plan,
                                                 std::span<const output::OutputPlan> outputs);

} // namespace oos::solutions
