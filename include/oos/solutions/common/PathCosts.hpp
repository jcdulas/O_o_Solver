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
// Measured with every unit recovered (the displacements of every grid point asked, 12 threads): on a plate of
// 160 000 ShellQuad4 in one component cut into automatic units (964 806 DOFs, one load case), the condensed path took
// 2.3 times the time of the full path with 16 units and 3.9 times with 64 units recovered in sequence; on an
// assembly of 36 panels joined by fasteners (969 624 DOFs, 36 load cases), 1.5 to 1.8 times. With the displacements of
// one panel asked on that assembly, 1.04 times with the units cut by the solver. With 1, the estimate gives about 2
// when every unit is recovered (the full path is then taken, PATH_TIME_MARGIN) and a tie when few are (the size
// rule), as measured (docs/benchmarks/condensation).
inline constexpr double RECOVERY_FLOP_SHARE = 1.0;

// The estimated costs of both paths of a static analysis, as choosePath reads them, and what they were made from.
struct PathCostEstimate
{
    PathCost full;      // its factorisation and its matrices
    PathCost condensed; // its time; its memory is left to its memory plan (not given)
    std::int64_t dofCount = 0;         // the DOFs of the full path's factorisation
    std::uint64_t fullFactorBytes = 0; // the memory peak of the full path's factorisation
    std::int64_t condensedUnitCount = 0;
    std::int64_t recoveredUnitCount = 0; // the condensed units an output request reaches
};

// The costs of both paths from a condensation plan, whose symbolic analyses count the operations of every
// factorisation before any matrix exists:
// - the full path: the factorisation of the whole model (CondensationPlan::fullPathEstimate), its memory peak with
//   the three copies of the stiffness the full path holds (Kgg, Knn and the copy the factorisation reads);
// - the condensed path: the condensation of every condensed unit, the interface problem, and for each unit an output
//   request reaches (`outputs`, one plan per subcase: a point or an element of the unit in a requested table) its
//   recovery, RECOVERY_FLOP_SHARE of its condensation.
// Times at reduction::ESTIMATE_FLOP_RATE on one thread: the choice reads their ratio, which the threads change little
// (both paths factorise on the same pool).
[[nodiscard]] PathCostEstimate estimatePathCosts(const reduction::CondensationPlan& plan,
                                                 std::span<const output::OutputPlan> outputs);

} // namespace oos::solutions
