#include "oos/solutions/common/EigenSolveSummary.hpp"

namespace oos::solutions
{

output::EigenSolveSummary eigenSolveSummaryOf(const linalg::EigenSolution& solution)
{
    output::EigenSolveSummary summary;
    summary.blockSize = solution.blockSize;
    summary.factorisations = solution.factorisationCount;
    summary.roots = solution.eigenvalues.size();
    for (const linalg::ShiftRecord& shift : solution.shifts)
        summary.blockSolves += shift.blockSteps;
    return summary;
}

} // namespace oos::solutions
