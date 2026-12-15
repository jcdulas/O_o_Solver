#include "oos/linalg/eigen/ArnoldiEigenSolver.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"
#include "oos/linalg/dense/HessenbergEigenSolver.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace oos::linalg
{
namespace
{

// The first decomposition of the projected matrix waits for this many vectors beyond twice the count asked for: the
// first Ritz values of a small space are far from eigenvalues.
constexpr std::size_t FIRST_CHECK_MARGIN = 20;
// A new vector whose part outside the space is below this fraction of the product it comes from has left nothing
// outside: the space is invariant (2⁻⁴⁰, about 1e-12: the rounding of the two orthogonalisation passes is 1e-16).
constexpr double BREAKDOWN_RATIO = 0x1p-40;
// The linear congruential generator of Knuth's MMIX (The Art of Computer Programming, volume 2, section 3.3.4).
constexpr std::uint64_t GENERATOR_MULTIPLIER = 6364136223846793005ULL;
constexpr std::uint64_t GENERATOR_INCREMENT = 1442695040888963407ULL;
constexpr std::uint64_t GENERATOR_SEED = 144;

// One Ritz value of the projected matrix with the residual of its Ritz pair.
struct RitzValue
{
    std::complex<double> value;
    double residual = 0.0;

    [[nodiscard]] bool isReal() const noexcept
    {
        return std::abs(value.imag()) <= ArnoldiEigenSolver::REAL_PART_TOLERANCE * std::abs(value);
    }
    [[nodiscard]] bool hasConverged() const noexcept
    {
        return residual <= ArnoldiEigenSolver::CONVERGENCE_TOLERANCE * std::abs(value);
    }
};

double dot(const double* a, const double* b, std::size_t count) noexcept
{
    double sum = 0.0;
    for (std::size_t i = 0; i < count; ++i)
        sum += a[i] * b[i];
    return sum;
}

double normOf(const double* a, std::size_t count) noexcept
{
    return std::sqrt(dot(a, a, count));
}

// The start vector: pseudo-random numbers in [−1, 1), of norm 1.
void fillStartVector(double* vector, std::size_t count)
{
    std::uint64_t state = GENERATOR_SEED;
    for (std::size_t i = 0; i < count; ++i)
    {
        state = state * GENERATOR_MULTIPLIER + GENERATOR_INCREMENT;
        // The 53 high bits, as a number in [0, 1).
        vector[i] = 2.0 * (static_cast<double>(state >> 11) * 0x1p-53) - 1.0;
    }
    const double norm = normOf(vector, count);
    for (std::size_t i = 0; i < count; ++i)
        vector[i] /= norm;
}

// The Ritz values of the leading `size` rows and columns of `h`, their residuals from the term below the block.
std::vector<RitzValue> ritzValuesOf(const DenseMatrix& h, std::size_t size, double belowBlock)
{
    const HessenbergEigenpairs pairs = HessenbergEigenSolver::decompose(h.view().block(0, 0, size, size), true);
    std::vector<RitzValue> ritz(size);
    for (std::size_t k = 0; k < size; ++k)
    {
        ritz[k].value = pairs.eigenvalues[k];
        // The last component of the eigenvector of norm 1.
        ritz[k].residual = std::abs(belowBlock) * std::abs(pairs.eigenvectors[(size - 1) + k * size]);
    }
    return ritz;
}

// What a set of Ritz values says of the eigenvalues looked for.
struct Selection
{
    std::vector<double> values; // the largest positive real Ritz values that have converged, decreasing
    bool isSettled = false;     // nothing that has not converged could still change them
};

Selection select(const std::vector<RitzValue>& ritz, std::size_t count)
{
    double largestModulus = 0.0;
    for (const RitzValue& item : ritz)
        largestModulus = std::max(largestModulus, std::abs(item.value));
    const double floor = ArnoldiEigenSolver::FLOOR_RATIO * largestModulus;

    // The positive real Ritz values above the floor, decreasing, converged or not.
    std::vector<const RitzValue*> candidates;
    for (const RitzValue& item : ritz)
        if (item.isReal() && item.value.real() > floor)
            candidates.push_back(&item);
    std::stable_sort(candidates.begin(), candidates.end(),
                     [](const RitzValue* a, const RitzValue* b) { return a->value.real() > b->value.real(); });
    if (candidates.size() > count)
        candidates.resize(count);

    // Everything at or on the right of the last value wanted (of the floor, when there are fewer than asked for)
    // must have converged.
    const double threshold = candidates.size() == count ? candidates.back()->value.real() : floor;
    Selection selection;
    selection.isSettled = true;
    for (const RitzValue& item : ritz)
        if (item.value.real() >= threshold && std::abs(item.value) > floor && !item.hasConverged())
            selection.isSettled = false;
    for (const RitzValue* item : candidates)
        if (item->hasConverged())
            selection.values.push_back(item->value.real());
    return selection;
}

// What a set of Ritz values says of the eigenvalues of largest modulus.
struct ModulusSelection
{
    std::vector<std::complex<double>> values; // the converged ones, decreasing modulus
    bool isSettled = false;
};

ModulusSelection selectByModulus(const std::vector<RitzValue>& ritz, std::size_t count)
{
    double largestModulus = 0.0;
    for (const RitzValue& item : ritz)
        largestModulus = std::max(largestModulus, std::abs(item.value));
    const double floor = ArnoldiEigenSolver::FLOOR_RATIO * largestModulus;

    std::vector<const RitzValue*> candidates;
    for (const RitzValue& item : ritz)
        if (std::abs(item.value) > floor)
            candidates.push_back(&item);
    std::stable_sort(candidates.begin(), candidates.end(),
                     [](const RitzValue* a, const RitzValue* b) { return std::abs(a->value) > std::abs(b->value); });
    // The modulus of the last one wanted, less the tolerance of a real part: the conjugate of a complex one, of the
    // same modulus to rounding, is kept with it.
    const double threshold = candidates.size() >= count ? std::abs(candidates[count - 1]->value) *
                                                              (1.0 - ArnoldiEigenSolver::REAL_PART_TOLERANCE)
                                                        : floor;
    ModulusSelection selection;
    selection.isSettled = true;
    for (const RitzValue* item : candidates)
    {
        if (std::abs(item->value) < threshold)
            break;
        if (!item->hasConverged())
            selection.isSettled = false;
        else
            selection.values.push_back(item->value);
    }
    return selection;
}

// The Ritz values of the last check of the Arnoldi iteration, which grows the space until `isSettled` says the
// values looked for have converged, the space is invariant or it is as large as allowed.
struct KrylovSearch
{
    std::vector<RitzValue> ritz;
    bool isComplete = true;
    std::size_t krylovSize = 0;
};

KrylovSearch searchKrylov(std::size_t order, const ArnoldiEigenSolver::Operator& apply, std::size_t count,
                          base::MemoryBudget& budget,
                          const std::function<bool(const std::vector<RitzValue>&)>& isSettled)
{
    KrylovSearch found;
    if (order == 0)
        return found;
    const std::size_t largestSize = std::min(order, ArnoldiEigenSolver::MAX_KRYLOV_SIZE);
    DenseMatrix basis(budget, order, largestSize + 1, "Arnoldi basis");
    DenseMatrix projected(budget, largestSize + 1, largestSize, "Arnoldi projected matrix");
    fillStartVector(&basis(0, 0), order);

    std::size_t nextCheck = std::min(largestSize, 2 * count + FIRST_CHECK_MARGIN);
    for (std::size_t j = 0; j < largestSize; ++j)
    {
        // w = A·v_j, in the place of v_(j+1).
        double* w = &basis(0, j + 1);
        apply(std::span<const double>(&basis(0, j), order), std::span<double>(w, order));
        const double productNorm = normOf(w, order);
        if (!std::isfinite(productNorm))
            throw base::SolverError(
                base::concatenate({"ArnoldiEigenSolver: expected finite products of the operator, found one that is "
                                   "not at vector ",
                                   std::to_string(j + 1), "; check the matrices of the operator"}));
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t i = 0; i <= j; ++i)
            {
                const double* v = &basis(0, i);
                const double coefficient = dot(v, w, order);
                for (std::size_t row = 0; row < order; ++row)
                    w[row] -= coefficient * v[row];
                projected(i, j) += coefficient;
            }
        const double outside = normOf(w, order);
        const bool isInvariant = outside <= BREAKDOWN_RATIO * productNorm;
        projected(j + 1, j) = isInvariant ? 0.0 : outside;
        const std::size_t size = j + 1;
        found.krylovSize = size;
        if (isInvariant || size == nextCheck || size == largestSize)
        {
            std::vector<RitzValue> ritz = ritzValuesOf(projected, size, projected(j + 1, j));
            const bool settled = isSettled(ritz);
            if (settled || isInvariant || size == largestSize)
            {
                found.ritz = std::move(ritz);
                // At the order of the operator the basis spans everything: the Ritz values are its eigenvalues.
                found.isComplete = settled || isInvariant || size == order;
                return found;
            }
            nextCheck = std::min(largestSize, size + size / 2);
        }
        for (std::size_t row = 0; row < order; ++row)
            w[row] /= outside;
    }
    return found;
}

void checkCount(std::size_t count)
{
    if (count == 0)
        throw std::invalid_argument("ArnoldiEigenSolver: expected a positive count of eigenvalues, found 0");
}

} // namespace

PositiveEigenvalues ArnoldiEigenSolver::largestPositive(std::size_t order, const Operator& apply, std::size_t count,
                                                        base::MemoryBudget& budget)
{
    checkCount(count);
    const KrylovSearch search = searchKrylov(order, apply, count, budget, [count](const std::vector<RitzValue>& ritz)
                                             { return select(ritz, count).isSettled; });
    PositiveEigenvalues found;
    found.values = select(search.ritz, count).values;
    found.isComplete = search.isComplete;
    found.krylovSize = search.krylovSize;
    return found;
}

LargestEigenvalues ArnoldiEigenSolver::largestModulus(std::size_t order, const Operator& apply, std::size_t count,
                                                      base::MemoryBudget& budget)
{
    checkCount(count);
    const KrylovSearch search = searchKrylov(order, apply, count, budget, [count](const std::vector<RitzValue>& ritz)
                                             { return selectByModulus(ritz, count).isSettled; });
    LargestEigenvalues found;
    found.values = selectByModulus(search.ritz, count).values;
    found.isComplete = search.isComplete;
    found.krylovSize = search.krylovSize;
    return found;
}

} // namespace oos::linalg
