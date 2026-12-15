// The checks of the eigenvalue solvers of matrices that are not symmetric: the complete decomposition of a Hessenberg
// matrix (linalg::HessenbergEigenSolver) against the roots of a polynomial and the residuals of its pairs, and the
// largest positive real eigenvalues of an operator (linalg::ArnoldiEigenSolver) built from its eigenvalues.

#include "CheckRunner.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"
#include "oos/linalg/dense/HessenbergEigenSolver.hpp"
#include "oos/linalg/eigen/ArnoldiEigenSolver.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <random>
#include <span>
#include <string>
#include <vector>

using oos::linalg::ArnoldiEigenSolver;
using oos::linalg::DenseMatrix;
using oos::linalg::HessenbergEigenpairs;
using oos::linalg::HessenbergEigenSolver;
using oos::linalg::LargestEigenvalues;
using oos::linalg::PositiveEigenvalues;

namespace
{

using Complex = std::complex<double>;

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 26;
constexpr std::uint32_t SEED = 7;

double uniform(std::mt19937& random)
{
    return static_cast<double>(random()) / 4294967296.0;
}

// The largest ‖H·y − λ·y‖ over the pairs of `pairs`, each y of norm 1.
double largestResidual(const DenseMatrix& h, const HessenbergEigenpairs& pairs)
{
    const std::size_t order = h.rows();
    double largest = 0.0;
    for (std::size_t k = 0; k < order; ++k)
    {
        const Complex* y = pairs.eigenvectors.data() + k * order;
        double sum = 0.0;
        for (std::size_t i = 0; i < order; ++i)
        {
            Complex term = -pairs.eigenvalues[k] * y[i];
            for (std::size_t j = 0; j < order; ++j)
                term += h(i, j) * y[j];
            sum += std::norm(term);
        }
        largest = std::max(largest, std::sqrt(sum));
    }
    return largest;
}

// The distance from `value` to the nearest of `values`.
double distanceTo(const std::vector<Complex>& values, Complex value)
{
    double nearest = 1.0e300;
    for (const Complex& item : values)
        nearest = std::min(nearest, std::abs(item - value));
    return nearest;
}

// An operator of order `order` with chosen eigenvalues: A = P·B·P⁻¹, B block diagonal (a 1 × 1 block per real
// eigenvalue, a 2 × 2 block [a −b; b a] per pair a ± ib) and P = I + N with N strictly upper triangular of small random
// terms (P⁻¹·x is a back substitution), so that A is neither symmetric nor normal.
class BlockOperator
{
public:
    BlockOperator(std::size_t order, std::mt19937& random) : m_order(order), m_diagonal(order, 0.0)
    {
        m_coupling.assign(order, 0.0);
        m_upper.assign(order * order, 0.0);
        for (std::size_t j = 0; j < order; ++j)
            for (std::size_t i = 0; i < j; ++i)
                m_upper[i + j * order] = 0.2 * (uniform(random) - 0.5);
    }

    void setReal(std::size_t index, double value) { m_diagonal[index] = value; }
    // The pair real ± i·imaginary on the rows index and index + 1.
    void setPair(std::size_t index, double real, double imaginary)
    {
        m_diagonal[index] = real;
        m_diagonal[index + 1] = real;
        m_coupling[index] = imaginary;
    }

    void apply(std::span<const double> x, std::span<double> y) const
    {
        // z = P⁻¹·x, from the last row up.
        std::vector<double> z(x.begin(), x.end());
        for (std::size_t i = m_order; i-- > 0;)
            for (std::size_t j = i + 1; j < m_order; ++j)
                z[i] -= m_upper[i + j * m_order] * z[j];
        // w = B·z.
        std::vector<double> w(m_order, 0.0);
        for (std::size_t i = 0; i < m_order; ++i)
            w[i] = m_diagonal[i] * z[i];
        for (std::size_t i = 0; i + 1 < m_order; ++i)
            if (m_coupling[i] != 0.0)
            {
                w[i] -= m_coupling[i] * z[i + 1];
                w[i + 1] += m_coupling[i] * z[i];
            }
        // y = P·w.
        for (std::size_t i = 0; i < m_order; ++i)
        {
            y[i] = w[i];
            for (std::size_t j = i + 1; j < m_order; ++j)
                y[i] += m_upper[i + j * m_order] * w[j];
        }
    }

private:
    std::size_t m_order;
    std::vector<double> m_diagonal;
    std::vector<double> m_coupling; // the imaginary part of the pair that starts at each row, 0 without
    std::vector<double> m_upper;    // N, column-major
};

} // namespace

CHECK_CASE("unsymmetric eigen: the companion matrix of a polynomial has its roots, real and complex")
{
    // (x − 1)(x − 2)(x − 3)(x² + 4)(x² − 2x + 5): the roots 1, 2, 3, ±2i, 1 ± 2i; the coefficients are built from
    // the roots (real, the complex roots being in conjugate pairs).
    const std::vector<Complex> roots{{1.0, 0.0}, {2.0, 0.0}, {3.0, 0.0}, {0.0, 2.0},
                                     {0.0, -2.0}, {1.0, 2.0}, {1.0, -2.0}};
    std::vector<Complex> coefficients{{1.0, 0.0}}; // of increasing degree
    for (const Complex& root : roots)
    {
        std::vector<Complex> next(coefficients.size() + 1);
        for (std::size_t k = 0; k < coefficients.size(); ++k)
        {
            next[k + 1] += coefficients[k];
            next[k] -= root * coefficients[k];
        }
        coefficients = next;
    }
    const std::size_t order = roots.size();
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    // The companion matrix: ones on the subdiagonal, minus the coefficients in the last column.
    DenseMatrix companion(budget, order, order, "companion");
    for (std::size_t i = 1; i < order; ++i)
        companion(i, i - 1) = 1.0;
    for (std::size_t i = 0; i < order; ++i)
        companion(i, order - 1) = -coefficients[i].real();

    const HessenbergEigenpairs pairs = HessenbergEigenSolver::decompose(companion.view(), true);
    runner.expect(pairs.eigenvalues.size() == order, "one eigenvalue per row");
    double farthest = 0.0;
    for (const Complex& root : roots)
        farthest = std::max(farthest, distanceTo(pairs.eigenvalues, root));
    runner.expect(farthest < 1.0e-11, "every root is an eigenvalue: farthest " + std::to_string(farthest));
    const double residual = largestResidual(companion, pairs);
    runner.expect(residual < 1.0e-11, "the pairs satisfy H y = lambda y: residual " + std::to_string(residual));
}

CHECK_CASE("unsymmetric eigen: a random Hessenberg matrix is decomposed to rounding")
{
    constexpr std::size_t ORDER = 80;
    std::mt19937 random(SEED);
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    DenseMatrix h(budget, ORDER, ORDER, "random Hessenberg");
    double trace = 0.0;
    for (std::size_t j = 0; j < ORDER; ++j)
        for (std::size_t i = 0; i < std::min(ORDER, j + 2); ++i)
        {
            h(i, j) = 2.0 * uniform(random) - 1.0;
            if (i == j)
                trace += h(i, j);
        }
    const HessenbergEigenpairs pairs = HessenbergEigenSolver::decompose(h.view(), true);
    Complex sum{0.0, 0.0};
    for (const Complex& value : pairs.eigenvalues)
        sum += value;
    runner.expectNear(sum.real(), trace, 1.0e-11, "the eigenvalues sum to the trace");
    runner.expectNear(sum.imag(), 0.0, 1.0e-11, "the imaginary parts cancel in pairs");
    const double residual = largestResidual(h, pairs);
    runner.expect(residual < 1.0e-11, "the pairs satisfy H y = lambda y: residual " + std::to_string(residual));
    // Without the vectors, the same eigenvalues to the bit (the rotations of the vectors do not enter the matrix).
    const HessenbergEigenpairs valuesOnly = HessenbergEigenSolver::decompose(h.view(), false);
    runner.expect(valuesOnly.eigenvectors.empty(), "no vector when they are not asked for");
    runner.expect(valuesOnly.eigenvalues == pairs.eigenvalues, "the same eigenvalues with and without the vectors");
}

CHECK_CASE("unsymmetric eigen: the Arnoldi iteration finds the largest positive real eigenvalues among the others")
{
    constexpr std::size_t ORDER = 600; // above the largest Krylov space: the search must end by itself
    std::mt19937 random(SEED + 1);
    BlockOperator blocks(ORDER, random);
    // Three positive real eigenvalues, a pair on their right (6 ± 2i), a negative one of the largest modulus, a
    // positive one below the floor, and the rest small and negative.
    blocks.setReal(0, 5.0);
    blocks.setReal(1, 3.5);
    blocks.setReal(2, 2.0);
    blocks.setPair(3, 6.0, 2.0);
    blocks.setReal(5, -8.0);
    blocks.setReal(6, 1.0e-9);
    for (std::size_t i = 7; i < ORDER; ++i)
        blocks.setReal(i, -0.01 * static_cast<double>(i) / static_cast<double>(ORDER));
    const ArnoldiEigenSolver::Operator apply = [&blocks](std::span<const double> x, std::span<double> y)
    { blocks.apply(x, y); };

    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const PositiveEigenvalues two = ArnoldiEigenSolver::largestPositive(ORDER, apply, 2, budget);
    runner.expect(two.isComplete, "the search of two eigenvalues ends by itself");
    runner.expect(two.values.size() == 2, "two eigenvalues asked for, two found");
    if (two.values.size() == 2)
    {
        runner.expectNear(two.values[0], 5.0, 1.0e-8, "the largest positive real eigenvalue");
        runner.expectNear(two.values[1], 3.5, 1.0e-8, "the second");
    }
    runner.expect(two.krylovSize < ArnoldiEigenSolver::MAX_KRYLOV_SIZE, "well before the largest space allowed");

    // More asked for than the operator has above the floor: the three, and the search still ends.
    const PositiveEigenvalues five = ArnoldiEigenSolver::largestPositive(ORDER, apply, 5, budget);
    runner.expect(five.isComplete, "the search of five eigenvalues ends by itself");
    runner.expect(five.values.size() == 3, "three positive real eigenvalues above the floor: found " +
                                               std::to_string(five.values.size()));
    if (five.values.size() == 3)
        runner.expectNear(five.values[2], 2.0, 1.0e-8, "the third");
    // The same call gives the same bits.
    const PositiveEigenvalues again = ArnoldiEigenSolver::largestPositive(ORDER, apply, 5, budget);
    runner.expect(again.values == five.values, "the same operator gives the same bits");

    // The eigenvalues of largest modulus, of every kind: −8, the pair 6 ± 2i (modulus 6.32), 5.
    const LargestEigenvalues three = ArnoldiEigenSolver::largestModulus(ORDER, apply, 3, budget);
    runner.expect(three.isComplete, "the search of the largest moduli ends by itself");
    runner.expect(three.values.size() == 3, "three asked for, three found: " + std::to_string(three.values.size()));
    if (three.values.size() == 3)
    {
        runner.expectNear(three.values[0].real(), -8.0, 1.0e-8, "the largest modulus, a negative eigenvalue");
        runner.expectNear(std::abs(three.values[1].imag()), 2.0, 1.0e-8, "then the pair");
        runner.expect(std::abs(three.values[2] - std::conj(three.values[1])) < 1.0e-8, "with its conjugate");
    }
    // Two asked for cut the pair: its conjugate comes with it, one more than asked for.
    const LargestEigenvalues cut = ArnoldiEigenSolver::largestModulus(ORDER, apply, 2, budget);
    runner.expect(cut.values.size() == 3, "a pair is not cut: found " + std::to_string(cut.values.size()));
    const LargestEigenvalues four = ArnoldiEigenSolver::largestModulus(ORDER, apply, 4, budget);
    runner.expect(four.values.size() == 4 && std::abs(four.values[3] - Complex{5.0, 0.0}) < 1.0e-8,
                  "the fourth is the largest positive real eigenvalue");
}

CHECK_CASE("unsymmetric eigen: an operator smaller than the Krylov space gives all its positive real eigenvalues")
{
    constexpr std::size_t ORDER = 12;
    std::mt19937 random(SEED + 2);
    BlockOperator blocks(ORDER, random);
    blocks.setReal(0, 4.0);
    blocks.setReal(1, 0.25);
    blocks.setPair(2, -1.0, 3.0);
    for (std::size_t i = 4; i < ORDER; ++i)
        blocks.setReal(i, -1.0 - static_cast<double>(i));
    const ArnoldiEigenSolver::Operator apply = [&blocks](std::span<const double> x, std::span<double> y)
    { blocks.apply(x, y); };
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const PositiveEigenvalues found = ArnoldiEigenSolver::largestPositive(ORDER, apply, 4, budget);
    runner.expect(found.isComplete, "complete at the order of the operator");
    runner.expect(found.values.size() == 2,
                  "two positive real eigenvalues: found " + std::to_string(found.values.size()));
    if (found.values.size() == 2)
    {
        runner.expectNear(found.values[0], 4.0, 1.0e-10, "the largest");
        runner.expectNear(found.values[1], 0.25, 1.0e-10, "the smallest");
    }
    // An operator without a positive real eigenvalue: nothing, and the search is complete.
    blocks.setReal(0, -4.0);
    blocks.setReal(1, -0.25);
    const PositiveEigenvalues none = ArnoldiEigenSolver::largestPositive(ORDER, apply, 1, budget);
    runner.expect(none.isComplete && none.values.empty(), "no positive real eigenvalue, none found");
}
