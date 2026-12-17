#include "oos/aero/splines/RadialBeamSpline.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/linalg/dense/DenseLu.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace oos::aero
{

namespace
{

// The unknowns of a station, in the order of BeamSpline::Interpolation: the deflection, the rotation about x (the
// slope), the rotation about y (the twist).
constexpr std::size_t STATION_UNKNOWNS = 3;
constexpr std::size_t SLOPE_UNKNOWN = 1;
constexpr std::size_t TWIST_UNKNOWN = 2;
// The polynomial part of the deflection, a0 + a1·y, and of the twist, b0.
constexpr std::size_t BENDING_TERMS = 2;
constexpr std::size_t TWIST_TERMS = 1;
// WendlandFunction2, φ(ρ) = (1 − ρ)⁴·(4ρ + 1), has φ''(ρ) = −20·(1 − ρ)²·(1 − 4ρ).
constexpr double WENDLAND_2_CURVATURE = -20.0;

// Φ(d) = φ(|d| / R) and its derivative along the axis (0 at d = 0, the mean of the two sides for WendlandFunction0).
double valueOf(const SurfaceSpline::Kernel& kernel, double d)
{
    return kernel.value(d * d);
}

double slopeOf(const SurfaceSpline::Kernel& kernel, double d)
{
    return kernel.slope(d, 0.0);
}

// Φ''(d) of WendlandFunction2, φ''(|d| / R) / R², continuous at d = 0: the one function whose slopes are attached.
double curvatureOf(const SurfaceSpline::Kernel& kernel, double d)
{
    const double rho = std::abs(d) / kernel.radius;
    if (rho >= 1.0)
        return 0.0;
    const double left = 1.0 - rho;
    return WENDLAND_2_CURVATURE * left * left * (1.0 - 4.0 * rho) / (kernel.radius * kernel.radius);
}

void requireTwoStations(std::span<const double> stations)
{
    std::vector<double> distinct(stations.begin(), stations.end());
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    if (distinct.size() < 2)
        throw base::SolverError(base::concatenate(
            {"a beam spline needs structural points at two stations along its axis at least, found ",
             std::to_string(distinct.size()), "; add points to its AeroBeamSplineBoxList.nodeSetId"}));
}

// The deflection columns: [a0, a1, F, M] for a unit deflection, then a unit slope, of each station.
void interpolateBending(std::span<const double> stations, const BeamSpline::Flexibility& flexibility,
                        const SurfaceSpline::Kernel& kernel, bool hasSlopes,
                        std::span<const std::array<double, 2>> targets, base::MemoryBudget& budget,
                        BeamSpline::Interpolation& result)
{
    const std::size_t n = stations.size();
    const std::size_t couples = hasSlopes ? n : 0;
    const std::size_t order = BENDING_TERMS + n + couples;
    // The conditions first, then a row for the deflection of each station and one for its slope.
    linalg::DenseMatrix system(budget, order, order, "radial beam spline bending system");
    for (std::size_t j = 0; j < n; ++j)
    {
        const std::size_t row = BENDING_TERMS + j;
        system(row, 0) = system(0, row) = 1.0;
        system(row, 1) = system(1, row) = stations[j];
        for (std::size_t i = 0; i < n; ++i)
            system(row, BENDING_TERMS + i) = valueOf(kernel, stations[j] - stations[i]);
        system(row, row) += flexibility.dz;
        if (!hasSlopes)
            continue;
        const std::size_t slopeRow = BENDING_TERMS + n + j;
        system(slopeRow, 1) = system(1, slopeRow) = 1.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            const double d = stations[j] - stations[i];
            system(row, BENDING_TERMS + n + i) = -slopeOf(kernel, d);
            system(slopeRow, BENDING_TERMS + i) = slopeOf(kernel, d);
            system(slopeRow, BENDING_TERMS + n + i) = -curvatureOf(kernel, d);
        }
        system(slopeRow, slopeRow) += flexibility.dthx;
    }
    linalg::DenseLu factor(std::move(system), budget);
    if (factor.isSingular())
        throw base::SolverError(
            "the bending system of the radial interpolation of a beam spline is singular (structural points at the "
            "same station with no attachment flexibility); give AeroBeamSplineBoxList.linearFlexibility > 0 (and "
            "AeroBeamSplineBoxList.rotationFlexibilityX > 0 with attached slopes) or remove the repeated points");
    const std::size_t attached = n + couples;
    linalg::DenseMatrix coefficients(budget, order, attached, "radial beam spline bending coefficients");
    for (std::size_t k = 0; k < attached; ++k)
        coefficients(BENDING_TERMS + k, k) = 1.0;
    factor.solve(coefficients.view());
    for (std::size_t t = 0; t < targets.size(); ++t)
    {
        const double y = targets[t][1];
        for (std::size_t k = 0; k < attached; ++k)
        {
            double w = coefficients(0, k) + coefficients(1, k) * y;
            double slope = coefficients(1, k);
            for (std::size_t i = 0; i < n; ++i)
            {
                const double d = y - stations[i];
                const double force = coefficients(BENDING_TERMS + i, k);
                w += force * valueOf(kernel, d);
                slope += force * slopeOf(kernel, d);
                if (!hasSlopes)
                    continue;
                const double couple = coefficients(BENDING_TERMS + n + i, k);
                w -= couple * slopeOf(kernel, d);
                slope -= couple * curvatureOf(kernel, d);
            }
            // The column of the deflection (k < n) or of the slope (k ≥ n) of its station.
            const std::size_t column = k < n ? STATION_UNKNOWNS * k : STATION_UNKNOWNS * (k - n) + SLOPE_UNKNOWN;
            result.plunge(t, column) = w;
            result.spanSlope(t, column) = slope;
        }
    }
}

// The twist columns: [b0, T] for a unit twist of each station; a box turns by θ about y, h = −x·θ.
void interpolateTwist(std::span<const double> stations, const BeamSpline::Flexibility& flexibility,
                      const SurfaceSpline::Kernel& kernel, std::span<const std::array<double, 2>> targets,
                      base::MemoryBudget& budget, BeamSpline::Interpolation& result)
{
    const std::size_t n = stations.size();
    linalg::DenseMatrix system(budget, TWIST_TERMS + n, TWIST_TERMS + n, "radial beam spline twist system");
    for (std::size_t j = 0; j < n; ++j)
    {
        system(TWIST_TERMS + j, 0) = system(0, TWIST_TERMS + j) = 1.0;
        for (std::size_t i = 0; i < n; ++i)
            system(TWIST_TERMS + j, TWIST_TERMS + i) = valueOf(kernel, stations[j] - stations[i]);
        system(TWIST_TERMS + j, TWIST_TERMS + j) += flexibility.dthy;
    }
    linalg::DenseLu factor(std::move(system), budget);
    if (factor.isSingular())
        throw base::SolverError(
            "the twist system of the radial interpolation of a beam spline is singular (repeated stations with "
            "attached twists and no flexibility); give AeroBeamSplineBoxList.rotationFlexibilityY > 0 or remove the "
            "repeated points");
    linalg::DenseMatrix coefficients(budget, TWIST_TERMS + n, n, "radial beam spline twist coefficients");
    for (std::size_t k = 0; k < n; ++k)
        coefficients(TWIST_TERMS + k, k) = 1.0;
    factor.solve(coefficients.view());
    for (std::size_t t = 0; t < targets.size(); ++t)
    {
        const double x = targets[t][0];
        const double y = targets[t][1];
        for (std::size_t k = 0; k < n; ++k)
        {
            double theta = coefficients(0, k);
            double twistRate = 0.0;
            for (std::size_t i = 0; i < n; ++i)
            {
                theta += coefficients(TWIST_TERMS + i, k) * valueOf(kernel, y - stations[i]);
                twistRate += coefficients(TWIST_TERMS + i, k) * slopeOf(kernel, y - stations[i]);
            }
            const std::size_t column = STATION_UNKNOWNS * k + TWIST_UNKNOWN;
            result.plunge(t, column) = -x * theta;
            result.slope(t, column) = -theta;
            result.spanSlope(t, column) = -x * twistRate;
        }
    }
}

} // namespace

BeamSpline::Interpolation RadialBeamSpline::interpolate(std::span<const double> stations,
                                                        const BeamSpline::Flexibility& flexibility,
                                                        const SurfaceSpline::Kernel& kernel,
                                                        std::span<const std::array<double, 2>> targets,
                                                        base::MemoryBudget& budget)
{
    if (kernel.kind == SurfaceSpline::KernelKind::Plate || !(kernel.radius > 0.0))
        throw std::invalid_argument(
            "RadialBeamSpline::interpolate: expected a Wendland function with a positive radius");
    requireTwoStations(stations);
    const std::size_t columns = STATION_UNKNOWNS * stations.size();
    BeamSpline::Interpolation result{
        linalg::DenseMatrix(budget, targets.size(), columns, "radial beam spline plunge"),
        linalg::DenseMatrix(budget, targets.size(), columns, "radial beam spline slope"),
        linalg::DenseMatrix(budget, targets.size(), columns, "radial beam spline span slope")};
    const bool hasSlopes = flexibility.dthx >= 0.0 && kernel.kind == SurfaceSpline::KernelKind::Wendland2;
    interpolateBending(stations, flexibility, kernel, hasSlopes, targets, budget, result);
    if (flexibility.dthy >= 0.0)
        interpolateTwist(stations, flexibility, kernel, targets, budget, result);
    return result;
}

} // namespace oos::aero
