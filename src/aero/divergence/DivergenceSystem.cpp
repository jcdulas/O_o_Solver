#include "oos/aero/divergence/DivergenceSystem.hpp"

#include "oos/linalg/eigen/ArnoldiEigenSolver.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <span>
#include <stdexcept>

namespace oos::aero
{

DivergenceRoots DivergenceSystem::solve(const linalg::DenseLu& normalwashFactor, const linalg::DenseMatrix& slopes,
                                        std::size_t rootCount, std::size_t extractedCount, base::MemoryBudget& budget)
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
    if (extractedCount == 0)
        return roots;
    // The roots of smallest modulus, of every kind: the eigenvalues of largest modulus, q = 1/μ. A conjugate pair
    // has one modulus to rounding: within the tolerance of a real part the root of negative imaginary part comes first.
    const linalg::LargestEigenvalues largest =
        linalg::ArnoldiEigenSolver::largestModulus(n, apply, extractedCount, budget);
    roots.isComplete = roots.isComplete && largest.isComplete;
    for (const std::complex<double>& eigenvalue : largest.values)
    {
        // A real eigenvalue comes out of the iteration with an imaginary part of rounding: it is given real.
        const bool isReal =
            std::abs(eigenvalue.imag()) <= linalg::ArnoldiEigenSolver::REAL_PART_TOLERANCE * std::abs(eigenvalue);
        roots.roots.push_back(1.0 / (isReal ? std::complex<double>(eigenvalue.real(), 0.0) : eigenvalue));
    }
    std::stable_sort(roots.roots.begin(), roots.roots.end(),
                     [](const std::complex<double>& a, const std::complex<double>& b)
                     { return std::abs(a) < std::abs(b); });
    for (std::size_t i = 0; i + 1 < roots.roots.size(); ++i)
    {
        std::complex<double>& a = roots.roots[i];
        std::complex<double>& b = roots.roots[i + 1];
        const double tolerance = linalg::ArnoldiEigenSolver::REAL_PART_TOLERANCE * std::abs(b);
        if (std::abs(std::abs(b) - std::abs(a)) <= tolerance && b.imag() < a.imag())
            std::swap(a, b);
    }
    if (roots.roots.size() > extractedCount)
        roots.roots.resize(extractedCount);
    return roots;
}

} // namespace oos::aero
