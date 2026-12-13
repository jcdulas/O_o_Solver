#pragma once

#include "oos/linalg/eigen/BlockLanczos.hpp"
#include "oos/output/arrays/EigenvalueTable.hpp"

namespace oos::solutions
{

// The summary of a block Lanczos solve for the eigenvalue tables of the subcases it serves: its block size, its
// factorisations, the roots it found and its block solves (the block steps of its Lanczos runs, summed over the
// shifts).
[[nodiscard]] output::EigenSolveSummary eigenSolveSummaryOf(const linalg::EigenSolution& solution);

} // namespace oos::solutions
