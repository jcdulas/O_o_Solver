#include "oos/aero/divergence/DivergenceSystem.hpp"

#include "oos/linalg/eigen/ArnoldiEigenSolver.hpp"

#include <algorithm>
#include <span>
#include <stdexcept>

namespace oos::aero
{

DivergenceRoots DivergenceSystem::solve(const linalg::DenseLu& normalwashFactor, const linalg::DenseMatrix& slopes,
                                        std::size_t rootCount, base::MemoryBudget& budget)
{
    const std::size_t n = normalwashFactor.order();
    if (slopes.rows() != n || slopes.columns() != n)
        throw std::invalid_argument("DivergenceSystem: the slopes and the normalwash factor must have the same order");
    // y = D⁻¹·(E·x): the product column by column of E, then the solve in place.
    const auto apply = [&](std::span<const double> x, std::span<double> y)
    {
        std::fill(y.begin(), y.end(), 0.0);
        for (std::size_t j = 0; j < n; ++j)
        {
            const double* column = slopes.data() + j * slopes.leadingDimension();
            const double factor = x[j];
            for (std::size_t i = 0; i < n; ++i)
                y[i] += column[i] * factor;
        }
        normalwashFactor.solve(linalg::DenseMatrixView{y.data(), n, 1, n});
    };
    const linalg::PositiveEigenvalues eigenvalues =
        linalg::ArnoldiEigenSolver::largestPositive(n, apply, rootCount, budget);
    DivergenceRoots roots;
    roots.isComplete = eigenvalues.isComplete;
    for (const double eigenvalue : eigenvalues.values)
        roots.dynamicPressures.push_back(1.0 / eigenvalue);
    return roots;
}

} // namespace oos::aero
