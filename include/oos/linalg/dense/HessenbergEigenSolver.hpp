#pragma once

#include "oos/linalg/dense/DenseMatrixView.hpp"

#include <complex>
#include <cstddef>
#include <vector>

namespace oos::linalg
{

// The eigenvalues of a small real matrix that is not symmetric, and its eigenvectors when asked for.
struct HessenbergEigenpairs
{
    // The eigenvalues, in the order the iteration leaves them on the diagonal (no particular order); those of a real
    // matrix are real or come in conjugate pairs, to rounding.
    std::vector<std::complex<double>> eigenvalues;
    // The eigenvectors, column k that of eigenvalue k, each of Euclidean norm 1 (m × m, column-major: component i of
    // eigenvector k is eigenvectors[i + k·m]); empty when they are not asked for.
    std::vector<std::complex<double>> eigenvectors;
};

// The complete eigendecomposition of a small upper Hessenberg matrix (zero below its first subdiagonal): the projected
// matrices of the Arnoldi iteration (linalg::ArnoldiEigenSolver), a few hundred rows at most.
//
// Method: the shifted QR algorithm (Francis, The QR transformation, parts I and II, Computer Journal 4, 1961-62) in
// complex arithmetic with one shift a step, on the matrix taken as complex: each step subtracts the shift σ from the
// diagonal of the active block, factors it by Givens rotations, T − σI = Q·R, and forms R·Q + σI, a matrix similar to T
// and still Hessenberg; with σ the eigenvalue of the trailing 2 × 2 block nearest to its last diagonal term (the shift
// of Wilkinson, The Algebraic Eigenvalue Problem, 1965, chapter 8) the last subdiagonal term of the block goes to zero
// quadratically and an eigenvalue is deflated (Golub & Van Loan, Matrix Computations, 4th ed., section 7.5). The
// rotations are applied to the whole rows and columns, so that the result is the Schur form T = Zᴴ·H·Z, upper
// triangular: its diagonal holds the eigenvalues, and the eigenvectors are Z times those of T, each found by a back
// substitution (section 7.6.4 of the same book). The complex form is chosen over the double-shift real one for its
// length: each step is a formula of the book. It costs more operations than the real algorithm, of the order of m³
// like it, which has no weight at this size.
//
// Backward stable (unitary rotations): the eigenvalues are those of H + E with ‖E‖ of the order of m·ε·‖H‖. An
// eigenvalue that is not simple, or nearly so, keeps fewer digits (√ε for a double one), as for any method.
// Serial, with a fixed order of operations, and no function of the mathematical library but the square root of a real
// number: the same matrix gives the same bits on a given platform (the complex division is the compiler's).
//
// Thread-safety: stateless; any number of calls may run at once.
class HessenbergEigenSolver
{
public:
    // The QR steps allowed per eigenvalue before giving up (two or three are typical; EISPACK allows 30).
    static constexpr std::size_t MAX_STEPS_PER_EIGENVALUE = 30;

    // The eigenvalues of the upper Hessenberg `h` (m × m; the terms below its first subdiagonal are not read), with the
    // eigenvectors when `wantsVectors`. Throws std::invalid_argument when `h` is not square, SolverError when a term is
    // not finite or the iteration does not converge.
    [[nodiscard]] static HessenbergEigenpairs decompose(ConstDenseMatrixView h, bool wantsVectors);
};

} // namespace oos::linalg
