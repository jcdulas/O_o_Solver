// The checks of the quadrature rules of the tetrahedron (elements/core/SolidIntegrationRules): each rule integrates the
// monomials of the volume coordinates up to its degree, and no weight is negative (a negative one takes the stiffness
// of a nearly incompressible curved element out of the positive definite matrices).

#include "CheckRunner.hpp"
#include "oos/elements/core/SolidIntegrationRules.hpp"

#include <cmath>
#include <cstddef>
#include <string>

namespace
{

double factorial(std::size_t n)
{
    double value = 1.0;
    for (std::size_t k = 2; k <= n; ++k)
        value *= static_cast<double>(k);
    return value;
}

} // namespace

CHECK_CASE("tetrahedron rules: exact for every monomial up to their degree, with positive weights")
{
    constexpr double TOLERANCE = 1.0e-15;
    for (std::size_t degree = 1; degree <= 5; ++degree)
    {
        const oos::elements::SolidRule& rule = oos::elements::tetrahedronRule(degree);
        const std::string name = "degree " + std::to_string(degree);
        for (const oos::elements::SolidQuadraturePoint& point : rule.all())
            runner.expect(point.weight > 0.0, name + ": a weight is not positive");
        for (std::size_t a = 0; a <= degree; ++a)
            for (std::size_t b = 0; a + b <= degree; ++b)
                for (std::size_t c = 0; a + b + c <= degree; ++c)
                {
                    double sum = 0.0;
                    for (const oos::elements::SolidQuadraturePoint& point : rule.all())
                        sum += point.weight * std::pow(point.point.xi, static_cast<double>(a)) *
                               std::pow(point.point.eta, static_cast<double>(b)) *
                               std::pow(point.point.zeta, static_cast<double>(c));
                    // ∫ L2^a L3^b L4^c dV = a! b! c! / (a + b + c + 3)! on the parent tetrahedron.
                    const double exact = factorial(a) * factorial(b) * factorial(c) / factorial(a + b + c + 3);
                    runner.expect(std::abs(sum - exact) <= TOLERANCE, name + ": a monomial is not exact");
                }
    }
}
