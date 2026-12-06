#include "oos/linalg/dense/HessenbergEigenSolver.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace oos::linalg
{
namespace
{

using Complex = std::complex<double>;

// A subdiagonal term is negligible below ε times the two diagonal terms beside it (ε = 2⁻⁵²).
constexpr double MACHINE_EPSILON = 0x1p-52;
// Every this many steps without a deflation, a shift that is not Wilkinson's breaks a cycle of the iteration.
constexpr std::size_t EXCEPTIONAL_SHIFT_PERIOD = 10;
// A component of an eigenvector above this bound scales the vector down, so that the back substitution of a cluster
// of eigenvalues does not overflow (the vector is normalised at the end).
constexpr double LARGE_COMPONENT = 1.0e150;

// √(a² + b²) without overflow or destructive underflow, from √ and divisions only.
double hypotenuse(double a, double b)
{
    const double absA = std::abs(a);
    const double absB = std::abs(b);
    if (absA > absB)
    {
        const double ratio = b / a;
        return absA * std::sqrt(1.0 + ratio * ratio);
    }
    if (b != 0.0)
    {
        const double ratio = a / b;
        return absB * std::sqrt(1.0 + ratio * ratio);
    }
    return 0.0;
}

double magnitude(Complex z)
{
    return hypotenuse(z.real(), z.imag());
}

// The square root of non-negative real part of z = x + iy, from the square root of real numbers: with m = |z|,
// √z = √((m + x)/2) + i·y / (2·√((m + x)/2)) for x >= 0, and the same with the parts exchanged for x < 0 (the form
// that does not subtract two nearly equal numbers).
Complex squareRoot(Complex z)
{
    const double modulus = magnitude(z);
    if (modulus == 0.0)
        return {0.0, 0.0};
    if (z.real() >= 0.0)
    {
        const double real = std::sqrt(0.5 * (modulus + z.real()));
        return {real, z.imag() / (2.0 * real)};
    }
    const double imaginary = std::sqrt(0.5 * (modulus - z.real()));
    return {std::abs(z.imag()) / (2.0 * imaginary), z.imag() >= 0.0 ? imaginary : -imaginary};
}

// A square complex matrix, column-major. Its order is that of a projected matrix (a few hundred at most).
class ComplexSquare
{
public:
    explicit ComplexSquare(std::size_t order) : m_order(order), m_values(order * order) {}

    [[nodiscard]] std::size_t order() const noexcept { return m_order; }
    [[nodiscard]] Complex& operator()(std::size_t i, std::size_t j) noexcept { return m_values[i + j * m_order]; }
    [[nodiscard]] Complex operator()(std::size_t i, std::size_t j) const noexcept { return m_values[i + j * m_order]; }

private:
    std::size_t m_order;
    std::vector<Complex> m_values;
};

// The rotation G = [c̄ s̄; −s c] that turns (a, b) into (r, 0), r = √(|a|² + |b|²): c = a / r, s = b / r.
struct Rotation
{
    Complex c{1.0, 0.0};
    Complex s{0.0, 0.0};
};

Rotation rotationOf(Complex a, Complex b)
{
    const double r = hypotenuse(magnitude(a), magnitude(b));
    if (r == 0.0)
        return {};
    return {a / r, b / r};
}

// The eigenvalue of [a b; c d] nearest to d. Its two eigenvalues are d + δ with δ = h ± √(h² + b·c), h = (a − d)/2,
// and the product of the two δ is −b·c: the smaller one is −b·c over the larger, which loses no digit.
Complex wilkinsonShift(Complex a, Complex b, Complex c, Complex d)
{
    const Complex half = 0.5 * (a - d);
    const Complex root = squareRoot(half * half + b * c);
    const Complex plus = half + root;
    const Complex minus = half - root;
    const Complex larger = magnitude(plus) >= magnitude(minus) ? plus : minus;
    if (magnitude(larger) == 0.0)
        return d;
    return d - b * c / larger;
}

// Whether the subdiagonal term of `row` is negligible beside its two diagonal neighbours (beside the norm of the
// matrix when both are zero).
bool isNegligible(const ComplexSquare& t, std::size_t row, double norm)
{
    double scale = magnitude(t(row - 1, row - 1)) + magnitude(t(row, row));
    if (scale == 0.0)
        scale = norm;
    return magnitude(t(row, row - 1)) <= MACHINE_EPSILON * scale;
}

// One shifted QR step on the active block, rows and columns first to last: T − σI = Q·R by the rotations of its
// subdiagonal, then R·Q + σI. The rotations act on the whole rows to the right and the whole columns above, and on the
// columns of `z` (null: not accumulated), so that Zᴴ·H·Z = T holds for the full matrix.
void qrStep(ComplexSquare& t, ComplexSquare* z, std::size_t first, std::size_t last, Complex shift,
            std::vector<Rotation>& rotations)
{
    const std::size_t order = t.order();
    for (std::size_t k = first; k <= last; ++k)
        t(k, k) -= shift;
    rotations.assign(last - first, Rotation{});
    for (std::size_t k = first; k < last; ++k)
    {
        const Rotation g = rotationOf(t(k, k), t(k + 1, k));
        rotations[k - first] = g;
        for (std::size_t j = k; j < order; ++j)
        {
            const Complex x = t(k, j);
            const Complex y = t(k + 1, j);
            t(k, j) = std::conj(g.c) * x + std::conj(g.s) * y;
            t(k + 1, j) = g.c * y - g.s * x;
        }
        t(k + 1, k) = {0.0, 0.0};
    }
    const auto rotateColumns = [](ComplexSquare& matrix, std::size_t k, std::size_t rowCount, const Rotation& g)
    {
        for (std::size_t i = 0; i < rowCount; ++i)
        {
            const Complex x = matrix(i, k);
            const Complex y = matrix(i, k + 1);
            matrix(i, k) = x * g.c + y * g.s;
            matrix(i, k + 1) = y * std::conj(g.c) - x * std::conj(g.s);
        }
    };
    for (std::size_t k = first; k < last; ++k)
    {
        rotateColumns(t, k, k + 2, rotations[k - first]);
        if (z != nullptr)
            rotateColumns(*z, k, order, rotations[k - first]);
    }
    for (std::size_t k = first; k <= last; ++k)
        t(k, k) += shift;
}

// Brings the Hessenberg `t` to upper triangular form by QR steps, deflating one eigenvalue after the other from the
// bottom; `z` accumulates the rotations when given. False when an eigenvalue takes too many steps.
bool reduceToTriangular(ComplexSquare& t, ComplexSquare* z, double norm)
{
    std::vector<Rotation> rotations;
    std::size_t last = t.order() - 1;
    std::size_t steps = 0;
    while (last > 0)
    {
        // The active block: from the first row above which the subdiagonal is negligible down to `last`.
        std::size_t first = last;
        while (first > 0 && !isNegligible(t, first, norm))
            --first;
        if (first > 0)
            t(first, first - 1) = {0.0, 0.0};
        if (first == last)
        {
            --last;
            steps = 0;
            continue;
        }
        if (++steps > HessenbergEigenSolver::MAX_STEPS_PER_EIGENVALUE)
            return false;
        Complex shift = wilkinsonShift(t(last - 1, last - 1), t(last - 1, last), t(last, last - 1), t(last, last));
        if (steps % EXCEPTIONAL_SHIFT_PERIOD == 0)
        {
            // The ad hoc shift of the EISPACK routine comqr: the sizes of the last two subdiagonal terms.
            const double below = last >= 2 ? magnitude(t(last - 1, last - 2)) : 0.0;
            shift = {magnitude(t(last, last - 1)) + below, 0.0};
        }
        qrStep(t, z, first, last, shift, rotations);
    }
    return true;
}

// The eigenvector of the upper triangular `t` for its diagonal term k, by back substitution: v_k = 1 and, going up,
// v_i = −(Σ_{j>i} t_ij·v_j) / (t_ii − t_kk); a difference of diagonal terms below ε·‖T‖ (a multiple eigenvalue) is
// taken as that bound. Components above k are zero.
void triangularEigenvector(const ComplexSquare& t, std::size_t k, double norm, std::vector<Complex>& v)
{
    const double smallest = std::max(MACHINE_EPSILON * norm, std::numeric_limits<double>::min());
    std::fill(v.begin(), v.end(), Complex{0.0, 0.0});
    v[k] = {1.0, 0.0};
    for (std::size_t i = k; i-- > 0;)
    {
        Complex sum{0.0, 0.0};
        for (std::size_t j = i + 1; j <= k; ++j)
            sum += t(i, j) * v[j];
        Complex difference = t(i, i) - t(k, k);
        if (magnitude(difference) < smallest)
            difference = {smallest, 0.0};
        v[i] = -sum / difference;
        if (magnitude(v[i]) > LARGE_COMPONENT)
            for (std::size_t j = i; j <= k; ++j)
                v[j] /= LARGE_COMPONENT;
    }
}

// The eigenvectors of H = Z·T·Zᴴ: Z times those of T, normalised.
std::vector<Complex> eigenvectorsOf(const ComplexSquare& t, const ComplexSquare& z, double norm)
{
    const std::size_t order = t.order();
    std::vector<Complex> vectors(order * order);
    std::vector<Complex> v(order);
    for (std::size_t k = 0; k < order; ++k)
    {
        triangularEigenvector(t, k, norm, v);
        Complex* column = vectors.data() + k * order;
        double length = 0.0;
        for (std::size_t i = 0; i < order; ++i)
        {
            Complex sum{0.0, 0.0};
            for (std::size_t j = 0; j <= k; ++j)
                sum += z(i, j) * v[j];
            column[i] = sum;
            length = hypotenuse(length, magnitude(sum));
        }
        if (length > 0.0)
            for (std::size_t i = 0; i < order; ++i)
                column[i] /= length;
    }
    return vectors;
}

} // namespace

HessenbergEigenpairs HessenbergEigenSolver::decompose(ConstDenseMatrixView h, bool wantsVectors)
{
    if (h.rows != h.columns)
        throw std::invalid_argument(
            base::concatenate({"HessenbergEigenSolver: expected a square matrix, found ", std::to_string(h.rows), " x ",
                               std::to_string(h.columns)}));
    const std::size_t order = h.rows;
    HessenbergEigenpairs pairs;
    if (order == 0)
        return pairs;

    // The Hessenberg part as a complex matrix, and its largest column sum (the scale of the negligible terms).
    ComplexSquare t(order);
    double norm = 0.0;
    for (std::size_t j = 0; j < order; ++j)
    {
        double columnSum = 0.0;
        for (std::size_t i = 0; i < std::min(order, j + 2); ++i)
        {
            if (!std::isfinite(h(i, j)))
                throw base::SolverError(
                    base::concatenate({"HessenbergEigenSolver: expected finite terms, found ", std::to_string(h(i, j)),
                                       " at row ", std::to_string(i), ", column ", std::to_string(j),
                                       "; check the operator the matrix comes from"}));
            t(i, j) = {h(i, j), 0.0};
            columnSum += std::abs(h(i, j));
        }
        norm = std::max(norm, columnSum);
    }
    ComplexSquare z(wantsVectors ? order : 0);
    for (std::size_t k = 0; k < z.order(); ++k)
        z(k, k) = {1.0, 0.0};

    if (!reduceToTriangular(t, wantsVectors ? &z : nullptr, norm))
        throw base::SolverError(base::concatenate(
            {"HessenbergEigenSolver: the QR iteration did not converge in ", std::to_string(MAX_STEPS_PER_EIGENVALUE),
             " steps for an eigenvalue of a matrix of order ", std::to_string(order),
             "; check that the matrix is finite and well scaled"}));
    pairs.eigenvalues.resize(order);
    for (std::size_t k = 0; k < order; ++k)
        pairs.eigenvalues[k] = t(k, k);
    if (wantsVectors)
        pairs.eigenvectors = eigenvectorsOf(t, z, norm);
    return pairs;
}

} // namespace oos::linalg
