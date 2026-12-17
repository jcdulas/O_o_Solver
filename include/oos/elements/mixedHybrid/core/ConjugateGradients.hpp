#pragma once

#include <cstddef>
#include <span>
#include <vector>

namespace oos::elements::mixedHybrid
{

// The solution of M q = f by conjugate gradients preconditioned by the diagonal of M, for a symmetric positive definite
// M given by its product: multiply(x, y) writes y = M x. Made for the mass matrices of the linear functions of the
// edges and faces that carry a traction (ShellPart::forcesAlongEdges, SolidPart::forcesOverFaces): scaled by their
// diagonal, their condition number is under 3 on a line of edges and of the order of 10 on a surface, whatever the
// mesh (A. J. Wathen, Realistic eigenvalue bounds for the Galerkin mass matrix, IMA J. Numer. Anal. 7 (1987) 449-457).
//
// Thread-safety: a pure function.

// The iterations stop at this share of the norm of the right-hand side, or after this many steps.
inline constexpr double MASS_SOLVE_TOLERANCE = 1e-15;
inline constexpr std::size_t MASS_SOLVE_STEP_LIMIT = 500;

template <typename Multiply>
[[nodiscard]] std::vector<double> solveMassSystem(const Multiply& multiply, std::span<const double> diagonal,
                                                  std::span<const double> rhs)
{
    const std::size_t n = rhs.size();
    std::vector<double> q(n, 0.0);
    std::vector<double> residual(rhs.begin(), rhs.end());
    std::vector<double> scaled(n);
    std::vector<double> direction(n);
    std::vector<double> image(n);
    double rhsNorm = 0.0;
    for (const double value : rhs)
        rhsNorm += value * value;
    if (rhsNorm == 0.0)
        return q;
    double product = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        scaled[i] = residual[i] / diagonal[i];
        direction[i] = scaled[i];
        product += residual[i] * scaled[i];
    }
    for (std::size_t step = 0; step < MASS_SOLVE_STEP_LIMIT; ++step)
    {
        multiply(std::span<const double>(direction), std::span<double>(image));
        double curvature = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            curvature += direction[i] * image[i];
        if (!(curvature > 0.0))
            break;
        const double alpha = product / curvature;
        double residualNorm = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            q[i] += alpha * direction[i];
            residual[i] -= alpha * image[i];
            residualNorm += residual[i] * residual[i];
        }
        if (residualNorm <= MASS_SOLVE_TOLERANCE * MASS_SOLVE_TOLERANCE * rhsNorm)
            break;
        double next = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            scaled[i] = residual[i] / diagonal[i];
            next += residual[i] * scaled[i];
        }
        const double beta = next / product;
        product = next;
        for (std::size_t i = 0; i < n; ++i)
            direction[i] = scaled[i] + beta * direction[i];
    }
    return q;
}

} // namespace oos::elements::mixedHybrid
