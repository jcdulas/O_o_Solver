// The checks of the radial interpolation of a beam spline (aero::RadialBeamSpline): it passes through the deflections,
// the slopes and the twists of its stations, it carries the rigid motions exactly wherever the box is, and its slopes
// are the derivatives of its deflection.

#include "CheckRunner.hpp"
#include "oos/aero/splines/RadialBeamSpline.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

using oos::aero::BeamSpline;
using oos::aero::RadialBeamSpline;
using oos::aero::SurfaceSpline;

namespace
{

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 24;
constexpr double RADIUS = 1.2;
// Five stations along the axis, two of them nearer than the radius, one alone beyond it.
const std::vector<double> STATIONS{0.0, 0.7, 1.5, 2.6, 3.0};
constexpr std::size_t UNKNOWNS = 3; // a station: u_z, θx, θy
// Slopes and twists attached rigidly, the structure passing through every point.
const BeamSpline::Flexibility ATTACHED{0.0, 0.0, 0.0, 1.0};

// Σ_u transfer(t, u)·values_u at each target.
std::vector<double> applied(const oos::linalg::DenseMatrix& transfer, const std::vector<double>& values)
{
    std::vector<double> result(transfer.rows(), 0.0);
    for (std::size_t t = 0; t < transfer.rows(); ++t)
        for (std::size_t u = 0; u < values.size(); ++u)
            result[t] += transfer(t, u) * values[u];
    return result;
}

void checkKernel(oos::checks::CheckRunner& runner, SurfaceSpline::KernelKind kind, const std::string& name)
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const SurfaceSpline::Kernel kernel{kind, RADIUS};
    const bool hasSlopes = kind == SurfaceSpline::KernelKind::Wendland2;

    // On the axis, at the stations: each deflection, slope (with WendlandFunction2) and twist given back alone.
    std::vector<std::array<double, 2>> atStations;
    for (const double y : STATIONS)
        atStations.push_back({0.0, y});
    const BeamSpline::Interpolation atPoints =
        RadialBeamSpline::interpolate(STATIONS, ATTACHED, kernel, atStations, budget);
    double offIdentity = 0.0;
    for (std::size_t t = 0; t < STATIONS.size(); ++t)
        for (std::size_t k = 0; k < STATIONS.size(); ++k)
        {
            const double expected = t == k ? 1.0 : 0.0;
            offIdentity = std::max(offIdentity, std::abs(atPoints.plunge(t, UNKNOWNS * k) - expected));
            offIdentity = std::max(offIdentity, std::abs(atPoints.slope(t, UNKNOWNS * k + 2) + expected));
            if (hasSlopes)
                offIdentity = std::max(offIdentity, std::abs(atPoints.spanSlope(t, UNKNOWNS * k + 1) - expected));
            else
                offIdentity = std::max(offIdentity, std::abs(atPoints.plunge(t, UNKNOWNS * k + 1)));
        }
    runner.expect(offIdentity < 1.0e-10,
                  name + ": the spline passes through the values of its stations: " + std::to_string(offIdentity));

    // A rigid motion, h = a + b·y − c·x (a plunge, a rotation b about x, a rotation c about y), near the stations and
    // beyond the radius of every one of them.
    constexpr double PLUNGE = 0.4;
    constexpr double ROLL = -0.3;
    constexpr double PITCH = 0.25;
    std::vector<double> values;
    for (const double y : STATIONS)
        values.insert(values.end(), {PLUNGE + ROLL * y, ROLL, PITCH});
    const std::vector<std::array<double, 2>> targets{{0.3, 0.4}, {-0.6, 2.2}, {1.0, 7.5}, {-2.0, -4.0}};
    const BeamSpline::Interpolation carried =
        RadialBeamSpline::interpolate(STATIONS, ATTACHED, kernel, targets, budget);
    const std::vector<double> plunge = applied(carried.plunge, values);
    const std::vector<double> slope = applied(carried.slope, values);
    const std::vector<double> spanSlope = applied(carried.spanSlope, values);
    for (std::size_t t = 0; t < targets.size(); ++t)
    {
        const std::string where = name + ": the rigid motion at target " + std::to_string(t);
        runner.expectNear(plunge[t], PLUNGE + ROLL * targets[t][1] - PITCH * targets[t][0], 1.0e-10, where);
        runner.expectNear(slope[t], -PITCH, 1.0e-10, where + ", its slope along x");
        runner.expectNear(spanSlope[t], ROLL, 1.0e-10, where + ", its slope along y");
    }

    // The slopes are the derivatives of the deflection for any values of the stations (central differences).
    std::vector<double> bumps;
    for (std::size_t k = 0; k < UNKNOWNS * STATIONS.size(); ++k)
        bumps.push_back(std::sin(1.0 + 0.7 * static_cast<double>(k)));
    constexpr double STEP = 1.0e-6;
    const std::array<double, 2> at{0.35, 1.1};
    const std::vector<std::array<double, 2>> around{
        at, {at[0] + STEP, at[1]}, {at[0] - STEP, at[1]}, {at[0], at[1] + STEP}, {at[0], at[1] - STEP}};
    const BeamSpline::Interpolation local = RadialBeamSpline::interpolate(STATIONS, ATTACHED, kernel, around, budget);
    const std::vector<double> heights = applied(local.plunge, bumps);
    runner.expectNear(applied(local.slope, bumps)[0], (heights[1] - heights[2]) / (2.0 * STEP), 1.0e-6,
                      name + ": the slope along x is the derivative");
    runner.expectNear(applied(local.spanSlope, bumps)[0], (heights[3] - heights[4]) / (2.0 * STEP), 1.0e-6,
                      name + ": the slope along y is the derivative");
}

} // namespace

CHECK_CASE("beam spline: the radial interpolation with WendlandFunction2 interpolates slopes and carries rigid motions")
{
    checkKernel(runner, SurfaceSpline::KernelKind::Wendland2, "WendlandFunction2");
}

CHECK_CASE("beam spline: the radial interpolation with WendlandFunction0 interpolates and carries rigid motions")
{
    checkKernel(runner, SurfaceSpline::KernelKind::Wendland0, "WendlandFunction0");
}
