// The checks of the radial interpolation of a surface spline (aero::SurfaceSpline with a Wendland function): it passes
// through the structural points, it carries a plane exactly wherever the target is, and its slope is the derivative
// of its deflection.

#include "CheckRunner.hpp"
#include "oos/aero/splines/SurfaceSpline.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

using oos::aero::SurfaceSpline;

namespace
{

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 24;
constexpr double RADIUS = 1.5;
// Eight structural points of a wing-like patch, none on a line with all the others.
const std::vector<std::array<double, 2>> POINTS{{0.0, 0.0}, {1.0, 0.1}, {0.1, 1.0}, {1.1, 1.2},
                                               {0.5, 0.4}, {0.3, 1.7}, {0.9, 2.0}, {0.6, 1.1}};
// A deflection that is a plane: a rigid motion of the patch.
double plane(const std::array<double, 2>& p)
{
    return 2.0 + 3.0 * p[0] - p[1];
}

// The deflection at each target of the points moved by `values`.
std::vector<double> deflectionOf(const oos::linalg::DenseMatrix& transfer, const std::vector<double>& values)
{
    std::vector<double> deflection(transfer.rows(), 0.0);
    for (std::size_t t = 0; t < transfer.rows(); ++t)
        for (std::size_t i = 0; i < values.size(); ++i)
            deflection[t] += transfer(t, i) * values[i];
    return deflection;
}

void checkKernel(oos::checks::CheckRunner& runner, SurfaceSpline::KernelKind kind, const std::string& name)
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const SurfaceSpline::Kernel kernel{kind, RADIUS};

    // At the structural points themselves the spline gives back the values: the identity.
    const SurfaceSpline::Interpolation atPoints =
        SurfaceSpline::interpolate(POINTS, 0.0, POINTS, budget, nullptr, kernel);
    double offIdentity = 0.0;
    for (std::size_t t = 0; t < POINTS.size(); ++t)
        for (std::size_t i = 0; i < POINTS.size(); ++i)
            offIdentity = std::max(offIdentity, std::abs(atPoints.plunge(t, i) - (t == i ? 1.0 : 0.0)));
    runner.expect(offIdentity < 1.0e-10,
                  name + ": the spline passes through its points: " + std::to_string(offIdentity));

    // A plane is carried exactly, near the points and beyond the radius of every one of them.
    std::vector<double> values;
    for (const std::array<double, 2>& p : POINTS)
        values.push_back(plane(p));
    const std::vector<std::array<double, 2>> targets{{0.4, 0.8}, {0.7, 1.5}, {6.0, -5.0}};
    const SurfaceSpline::Interpolation carried =
        SurfaceSpline::interpolate(POINTS, 0.0, targets, budget, nullptr, kernel);
    const std::vector<double> deflection = deflectionOf(carried.plunge, values);
    const std::vector<double> slope = deflectionOf(carried.slope, values);
    for (std::size_t t = 0; t < targets.size(); ++t)
    {
        runner.expectNear(deflection[t], plane(targets[t]), 1.0e-10,
                          name + ": the plane at target " + std::to_string(t));
        runner.expectNear(slope[t], 3.0, 1.0e-10, name + ": its slope along x at target " + std::to_string(t));
    }

    // The slope is the derivative of the deflection for any values of the points (central difference, step 1e-6).
    const std::vector<double> bumps{0.3, -0.2, 0.5, 0.1, -0.4, 0.2, 0.0, 0.6};
    constexpr double STEP = 1.0e-6;
    const std::array<double, 2> at{0.45, 0.9};
    const std::vector<std::array<double, 2>> around{at, {at[0] + STEP, at[1]}, {at[0] - STEP, at[1]}};
    const SurfaceSpline::Interpolation local = SurfaceSpline::interpolate(POINTS, 0.0, around, budget, nullptr, kernel);
    const std::vector<double> heights = deflectionOf(local.plunge, bumps);
    const double difference = (heights[1] - heights[2]) / (2.0 * STEP);
    runner.expectNear(deflectionOf(local.slope, bumps)[0], difference, 1.0e-6, name + ": the slope is the derivative");
}

} // namespace

CHECK_CASE("surface spline: the radial interpolation with WendlandFunction2 interpolates and carries a plane")
{
    checkKernel(runner, SurfaceSpline::KernelKind::Wendland2, "WendlandFunction2");
}

CHECK_CASE("surface spline: the radial interpolation with WendlandFunction0 interpolates and carries a plane")
{
    checkKernel(runner, SurfaceSpline::KernelKind::Wendland0, "WendlandFunction0");
}
