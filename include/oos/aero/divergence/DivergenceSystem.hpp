#pragma once

#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseLu.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <complex>
#include <cstddef>
#include <vector>

namespace oos::aero
{

// The divergence dynamic pressures of a structure at one Mach number.
struct DivergenceRoots
{
    std::vector<double> dynamicPressures; // increasing; empty when the structure does not diverge
    // The roots of the eigenvalue problem of smallest modulus as complex dynamic pressures q = 1/μ, increasing modulus
    // (a conjugate pair, of the same modulus, the root of negative imaginary part first): real positive ones are
    // divergences, the others no static equilibrium. Empty when none were asked for.
    std::vector<std::complex<double>> roots;
    // False when a search stopped before every root it was after was settled (linalg::ArnoldiEigenSolver): the
    // pressures given are roots, and some may be missing.
    bool isComplete = true;
};

// The static divergence of a restrained structure: the dynamic pressures at which the aerodynamic loads of a
// deformation hold that deformation without any other load (Bisplinghoff, Ashley and Halfman, Aeroelasticity, 1955,
// chapter 8). With the structure held at its supports, its deformation under the pressures of the boxes and the
// pressures of the slopes of that deformation are (solutions::TrimSolution)
//     u_l = q·K_ll⁻¹·T·Δcp,    D·Δcp = S·u_l,
// so that a deformation without a cause satisfies D·Δcp = q·E·Δcp with E = S·K_ll⁻¹·T:
//     (D⁻¹·E)·Δcp = μ·Δcp,    q = 1 / μ.
// This is the eigenvalue problem [K_ll − q·Q_ll]·u_l = 0 of the structural degrees of freedom brought to the space of
// the boxes (the non-zero eigenvalues are the same), where E is already known to a trim. D⁻¹·E is not symmetric: its
// eigenvalues are real or in conjugate pairs, and only a positive real one is a divergence (a negative one would need
// a negative dynamic pressure, a complex one is no static equilibrium). The lowest divergence pressures are the
// largest positive real eigenvalues, found by linalg::ArnoldiEigenSolver from products with D⁻¹·E alone: a product
// with E then a solve with the factor of D, n² flops each for n boxes.
//
// Thread-safety: stateless.
class DivergenceSystem
{
public:
    // The `rootCount` lowest divergence dynamic pressures: `normalwashFactor` the factor of D at the Mach number,
    // `slopes` E (n × n, per unit dynamic pressure); with them the `extractedCount` roots of smallest modulus, real or
    // complex (the eigenvalues μ of largest modulus; none for 0). Throws std::invalid_argument when the sizes differ,
    // SolverError, MemoryBudgetError.
    [[nodiscard]] static DivergenceRoots solve(const linalg::DenseLu& normalwashFactor,
                                               const linalg::DenseMatrix& slopes, std::size_t rootCount,
                                               std::size_t extractedCount, base::MemoryBudget& budget);
};

} // namespace oos::aero
