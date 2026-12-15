#pragma once

#include "oos/base/memory/MemoryBudget.hpp"

#include <complex>
#include <cstddef>
#include <functional>
#include <span>
#include <vector>

namespace oos::linalg
{

// The largest positive real eigenvalues of an operator, as ArnoldiEigenSolver finds them.
struct PositiveEigenvalues
{
    std::vector<double> values; // decreasing; fewer than asked for when the operator has no more above the floor
    // Whether the search ended by itself: false when it stopped at the largest Krylov space allowed before every
    // eigenvalue it was after had converged (`values` then holds those that had, and may miss some).
    bool isComplete = true;
    std::size_t krylovSize = 0; // the vectors of the Krylov space at the end
};

// The eigenvalues of largest modulus of an operator, real or complex, as ArnoldiEigenSolver finds them.
struct LargestEigenvalues
{
    // Decreasing modulus, those that had converged; the conjugate of the last one is among them when it is complex,
    // so that there may be one more than asked for.
    std::vector<std::complex<double>> values;
    bool isComplete = true;     // as PositiveEigenvalues::isComplete
    std::size_t krylovSize = 0; // the vectors of the Krylov space at the end
};

// The largest positive real eigenvalues of a real operator that is not symmetric (the reciprocals of the divergence
// dynamic pressures of a static aeroelastic analysis: aero::DivergenceSystem), given by its products with a vector.
//
// Method: the Arnoldi iteration (Arnoldi, The principle of minimized iterations in the solution of the matrix
// eigenvalue problem, Quarterly of Applied Mathematics 9, 1951; Saad, Numerical Methods for Large Eigenvalue Problems,
// 2nd ed., SIAM 2011, chapter 6). From a start vector v_1 it builds an orthonormal basis V_m of the Krylov space
// span(v_1, A·v_1, ... A^(m−1)·v_1), one product a vector, each new vector made orthogonal to the earlier ones by two
// passes of the modified Gram-Schmidt process (two are enough for orthogonality to rounding: Giraud, Langou, Rozloznik
// and van den Eshof, Numerische Mathematik 101, 2005). The coefficients of the process make the upper Hessenberg matrix
// H_m = V_mᵀ·A·V_m, with A·V_m = V_m·H_m + h_(m+1,m)·v_(m+1)·e_mᵀ: an eigenpair (θ, y) of H_m (HessenbergEigenSolver)
// gives the Ritz pair (θ, V_m·y) of A, whose residual ‖A·x − θ·x‖ is |h_(m+1,m)|·|y_m| (Saad, proposition 6.8), read
// without forming x. The eigenvalues at the outside of the spectrum converge first, the largest positive real ones
// among them.
//
// The search grows the space by half at a time and stops when the `count` largest positive real Ritz values have
// converged together with every Ritz value on their right (one that has not could still hide an eigenvalue above
// them), or, when there are fewer than `count`, with every Ritz value of real part above the floor: FLOOR_RATIO times
// the largest modulus, below which an eigenvalue is taken as zero (the operator of a divergence analysis has as many
// zero eigenvalues as boxes the structure does not see, known to its rounding only). A product that leaves the space
// (h_(m+1,m) negligible) ends it at once: the Ritz values are then eigenvalues. The start vector is a fixed sequence
// of pseudo-random numbers, so that it has a part along every eigenvector, whatever the symmetries of the model; an
// eigenvalue with several eigenvectors is found once.
//
// Cost: m products, 2·n·m² flops of orthogonalisation and one decomposition of H_m, of the order of m³ operations,
// at each of the few checks; the basis is n × (m + 1) doubles, reserved in the budget.
//
// Determinism: serial, a fixed order of operations and a fixed start vector: the same operator gives the same bits.
// Thread-safety: stateless; the operator is called from the calling thread.
class ArnoldiEigenSolver
{
public:
    // y = A·x, both of the order of the operator.
    using Operator = std::function<void(std::span<const double> x, std::span<double> y)>;

    // A Ritz value has converged when its residual is below this fraction of its modulus.
    static constexpr double CONVERGENCE_TOLERANCE = 1.0e-10;
    // A Ritz value is real when its imaginary part is below this fraction of its modulus: a double real eigenvalue
    // comes out of the rounding as a pair about √ε (1.5e-8) apart.
    static constexpr double REAL_PART_TOLERANCE = 1.0e-6;
    // The eigenvalues below this fraction of the largest modulus are taken as zero.
    static constexpr double FLOOR_RATIO = 1.0e-6;
    // The largest Krylov space (the order of the operator when smaller, where the Ritz values are all its
    // eigenvalues).
    static constexpr std::size_t MAX_KRYLOV_SIZE = 400;

    // The `count` largest positive real eigenvalues of the operator of order `order`. Throws std::invalid_argument for
    // a zero count, SolverError when a product is not finite, MemoryBudgetError.
    [[nodiscard]] static PositiveEigenvalues largestPositive(std::size_t order, const Operator& apply,
                                                             std::size_t count, base::MemoryBudget& budget);
    // The `count` eigenvalues of largest modulus of the operator, real or complex, those below the floor left out; the
    // search stops when they have converged with every Ritz value of a modulus as large. Throws as largestPositive.
    [[nodiscard]] static LargestEigenvalues largestModulus(std::size_t order, const Operator& apply, std::size_t count,
                                                           base::MemoryBudget& budget);
};

} // namespace oos::linalg
