// The checks of the finite plate spline (aero::FinitePlateSpline): it passes through the structural points, it
// carries a plane exactly, its slope is the derivative of its deflection, and on a smooth deflection it stays near
// the infinite plate spline of the same points.

#include "CheckRunner.hpp"
#include "oos/aero/splines/FinitePlateSpline.hpp"
#include "oos/aero/splines/SurfaceSpline.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

using oos::aero::FinitePlateSpline;
using oos::aero::SurfaceSpline;

namespace
{

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 27;
// Structural points on a 4 × 5 grid of a wing-like patch of 1 by 2, each shifted a little so that none sits on a
// corner of the plate's mesh.
std::vector<std::array<double, 2>> gridPoints()
{
    std::vector<std::array<double, 2>> points;
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 4; ++i)
            points.push_back({i / 3.0 + 0.013 * j, 0.5 * j + 0.021 * i});
    return points;
}

std::vector<double> deflectionOf(const oos::linalg::DenseMatrix& transfer, const std::vector<double>& values)
{
    std::vector<double> deflection(transfer.rows(), 0.0);
    for (std::size_t t = 0; t < transfer.rows(); ++t)
        for (std::size_t i = 0; i < values.size(); ++i)
            deflection[t] += transfer(t, i) * values[i];
    return deflection;
}

} // namespace

CHECK_CASE("finite plate spline: the plate passes through its points and carries a plane exactly")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const std::vector<std::array<double, 2>> points = gridPoints();
    const FinitePlateSpline::Mesh mesh{6, 8};

    const SurfaceSpline::Interpolation atPoints = FinitePlateSpline::interpolate(points, 0.0, points, mesh, budget);
    double offIdentity = 0.0;
    for (std::size_t t = 0; t < points.size(); ++t)
        for (std::size_t i = 0; i < points.size(); ++i)
            offIdentity = std::max(offIdentity, std::abs(atPoints.plunge(t, i) - (t == i ? 1.0 : 0.0)));
    runner.expect(offIdentity < 1.0e-9, "the plate passes through its points: " + std::to_string(offIdentity));

    // The plane 2 + 3x − y, a rigid motion of the patch: no bending energy, so the plate is the plane.
    std::vector<double> values;
    for (const std::array<double, 2>& p : points)
        values.push_back(2.0 + 3.0 * p[0] - p[1]);
    const std::vector<std::array<double, 2>> targets{{0.4, 0.8}, {0.7, 1.5}, {0.05, 1.95}};
    const SurfaceSpline::Interpolation carried = FinitePlateSpline::interpolate(points, 0.0, targets, mesh, budget);
    const std::vector<double> deflection = deflectionOf(carried.plunge, values);
    const std::vector<double> slope = deflectionOf(carried.slope, values);
    for (std::size_t t = 0; t < targets.size(); ++t)
    {
        runner.expectNear(deflection[t], 2.0 + 3.0 * targets[t][0] - targets[t][1], 1.0e-9,
                          "the plane at target " + std::to_string(t));
        runner.expectNear(slope[t], 3.0, 1.0e-9, "its slope along x at target " + std::to_string(t));
    }
}

CHECK_CASE("finite plate spline: the slope is the derivative of the deflection, and the infinite plate is near")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const std::vector<std::array<double, 2>> points = gridPoints();
    // A smooth deflection of the patch: a bending along the span with a twist.
    std::vector<double> values;
    for (const std::array<double, 2>& p : points)
        values.push_back(0.1 * p[1] * p[1] + 0.05 * p[0] * p[1]);
    const FinitePlateSpline::Mesh mesh{12, 16};

    constexpr double STEP = 1.0e-6;
    const std::array<double, 2> at{0.45, 0.9};
    const std::vector<std::array<double, 2>> around{at, {at[0] + STEP, at[1]}, {at[0] - STEP, at[1]}};
    const SurfaceSpline::Interpolation local = FinitePlateSpline::interpolate(points, 0.0, around, mesh, budget);
    const std::vector<double> heights = deflectionOf(local.plunge, values);
    runner.expectNear(deflectionOf(local.slope, values)[0], (heights[1] - heights[2]) / (2.0 * STEP), 1.0e-6,
                      "the slope is the derivative");

    // Between the points, both splines follow the deflection the points sample: they differ by a small share of its
    // range over the patch (0.5).
    const std::vector<std::array<double, 2>> between{{0.5, 0.75}, {0.2, 1.25}, {0.8, 1.6}, {0.5, 0.3}};
    const SurfaceSpline::Interpolation finite = FinitePlateSpline::interpolate(points, 0.0, between, mesh, budget);
    const SurfaceSpline::Interpolation infinite = SurfaceSpline::interpolate(points, 0.0, between, budget);
    const std::vector<double> ofFinite = deflectionOf(finite.plunge, values);
    const std::vector<double> ofInfinite = deflectionOf(infinite.plunge, values);
    double largest = 0.0;
    for (std::size_t t = 0; t < between.size(); ++t)
        largest = std::max(largest, std::abs(ofFinite[t] - ofInfinite[t]));
    runner.expect(largest < 0.01,
                  "the finite and the infinite plate agree between the points: " + std::to_string(largest));
}

CHECK_CASE("finite plate spline: points on a line do not hold the plate")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const std::vector<std::array<double, 2>> line{{0.0, 0.0}, {0.5, 0.5}, {1.0, 1.0}, {2.0, 2.0}};
    bool isRefused = false;
    try
    {
        (void)FinitePlateSpline::interpolate(line, 0.0, line, FinitePlateSpline::Mesh{}, budget);
    }
    catch (const oos::base::SolverError&)
    {
        isRefused = true;
    }
    runner.expect(isRefused, "a finite plate spline through points on a line is refused");
}
