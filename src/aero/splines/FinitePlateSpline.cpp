#include "oos/aero/splines/FinitePlateSpline.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/linalg/dense/DenseLu.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace oos::aero
{

namespace
{

// The values of a corner of the element: w, w_x, w_y, w_xy.
constexpr std::size_t CORNER_VALUES = 4;
// The cubic Hermite functions of one variable on an element: the value and the slope at each of its two ends.
constexpr std::size_t HERMITE_COUNT = 4;
using HermiteMatrix = std::array<std::array<double, HERMITE_COUNT>, HERMITE_COUNT>;
// A = ∫ H''·H''ᵀ over an element of length L (the bending stiffness of a beam of unit EI).
HermiteMatrix curvatureMatrix(double length)
{
    const double l = length;
    const double f = 1.0 / (l * l * l);
    return {{{12.0 * f, 6.0 * l * f, -12.0 * f, 6.0 * l * f},
             {6.0 * l * f, 4.0 * l * l * f, -6.0 * l * f, 2.0 * l * l * f},
             {-12.0 * f, -6.0 * l * f, 12.0 * f, -6.0 * l * f},
             {6.0 * l * f, 2.0 * l * l * f, -6.0 * l * f, 4.0 * l * l * f}}};
}

// B = ∫ H'·H'ᵀ (the geometric stiffness of a beam under a unit axial force).
HermiteMatrix slopeMatrix(double length)
{
    const double l = length;
    const double f = 1.0 / (30.0 * l);
    return {{{36.0 * f, 3.0 * l * f, -36.0 * f, 3.0 * l * f},
             {3.0 * l * f, 4.0 * l * l * f, -3.0 * l * f, -l * l * f},
             {-36.0 * f, -3.0 * l * f, 36.0 * f, -3.0 * l * f},
             {3.0 * l * f, -l * l * f, -3.0 * l * f, 4.0 * l * l * f}}};
}

// C = ∫ H·Hᵀ (the consistent mass of a beam of unit mass a length).
HermiteMatrix valueMatrix(double length)
{
    const double l = length;
    const double f = l / 420.0;
    return {{{156.0 * f, 22.0 * l * f, 54.0 * f, -13.0 * l * f},
             {22.0 * l * f, 4.0 * l * l * f, 13.0 * l * f, -3.0 * l * l * f},
             {54.0 * f, 13.0 * l * f, 156.0 * f, -22.0 * l * f},
             {-13.0 * l * f, -3.0 * l * l * f, -22.0 * l * f, 4.0 * l * l * f}}};
}

// The four Hermite functions at the local coordinate t in [0, 1] of an element of length L, and their derivatives
// with the coordinate itself: the value and the slope at the first end, then at the second.
struct Hermite
{
    std::array<double, HERMITE_COUNT> value{};
    std::array<double, HERMITE_COUNT> slope{};
};

Hermite hermiteAt(double t, double length)
{
    Hermite h;
    h.value = {1.0 - 3.0 * t * t + 2.0 * t * t * t, length * (t - 2.0 * t * t + t * t * t),
               3.0 * t * t - 2.0 * t * t * t, length * (t * t * t - t * t)};
    h.slope = {(6.0 * t * t - 6.0 * t) / length, 1.0 - 4.0 * t + 3.0 * t * t, (6.0 * t - 6.0 * t * t) / length,
               3.0 * t * t - 2.0 * t};
    return h;
}

// The plate: a rectangle from (originX, originY), cut into countX × countY elements of sides (sizeX, sizeY).
struct Plate
{
    double originX = 0.0;
    double originY = 0.0;
    double sizeX = 1.0;
    double sizeY = 1.0;
    std::size_t countX = 1;
    std::size_t countY = 1;

    [[nodiscard]] std::size_t unknownCount() const noexcept { return CORNER_VALUES * (countX + 1) * (countY + 1); }
    // The unknown of the value `value` (0: w, 1: w_x, 2: w_y, 3: w_xy) of the corner (ix, iy) of the mesh.
    [[nodiscard]] std::size_t unknownOf(std::size_t ix, std::size_t iy, std::size_t value) const noexcept
    {
        return CORNER_VALUES * (ix + (countX + 1) * iy) + value;
    }
};

// The rectangle of the points and of the targets, widened, cut as `mesh` asks.
Plate plateOver(std::span<const std::array<double, 2>> points, std::span<const std::array<double, 2>> targets,
                const FinitePlateSpline::Mesh& mesh)
{
    double minX = points.front()[0];
    double maxX = minX;
    double minY = points.front()[1];
    double maxY = minY;
    const auto take = [&](const std::array<double, 2>& p)
    {
        minX = std::min(minX, p[0]);
        maxX = std::max(maxX, p[0]);
        minY = std::min(minY, p[1]);
        maxY = std::max(maxY, p[1]);
    };
    std::for_each(points.begin(), points.end(), take);
    std::for_each(targets.begin(), targets.end(), take);
    // A side without extent (every point at one x) takes the other side's, so that the elements keep a shape.
    const double largest = std::max(maxX - minX, maxY - minY);
    const double sideX = maxX - minX > 0.0 ? maxX - minX : largest;
    const double sideY = maxY - minY > 0.0 ? maxY - minY : largest;
    const double marginX = FinitePlateSpline::MARGIN_RATIO * sideX + 0.5 * (sideX - (maxX - minX));
    const double marginY = FinitePlateSpline::MARGIN_RATIO * sideY + 0.5 * (sideY - (maxY - minY));
    Plate plate;
    plate.countX = mesh.countX;
    plate.countY = mesh.countY;
    plate.originX = minX - marginX;
    plate.originY = minY - marginY;
    plate.sizeX = (maxX - minX + 2.0 * marginX) / static_cast<double>(mesh.countX);
    plate.sizeY = (maxY - minY + 2.0 * marginY) / static_cast<double>(mesh.countY);
    return plate;
}

// The deflection and the slope along x of the plate at a point, as a combination of its unknowns: the sixteen of the
// element that holds the point.
struct PointShape
{
    std::array<std::size_t, CORNER_VALUES * CORNER_VALUES> unknowns{};
    std::array<double, CORNER_VALUES * CORNER_VALUES> plunge{};
    std::array<double, CORNER_VALUES * CORNER_VALUES> slope{};
};

PointShape shapeAt(const Plate& plate, const std::array<double, 2>& p)
{
    // The element of the point (the last one for a point on the far edge) and its local coordinates.
    const auto locate = [](double coordinate, double origin, double size, std::size_t count)
    {
        const double position = (coordinate - origin) / size;
        const double clamped = std::clamp(std::floor(position), 0.0, static_cast<double>(count - 1));
        return std::pair{static_cast<std::size_t>(clamped), position - clamped};
    };
    const auto [ex, tx] = locate(p[0], plate.originX, plate.sizeX, plate.countX);
    const auto [ey, ty] = locate(p[1], plate.originY, plate.sizeY, plate.countY);
    const Hermite hx = hermiteAt(tx, plate.sizeX);
    const Hermite hy = hermiteAt(ty, plate.sizeY);
    PointShape shape;
    std::size_t k = 0;
    // The Hermite function 2·end + order of each variable: the value (order 0) or the slope (order 1) at an end.
    for (std::size_t j = 0; j < HERMITE_COUNT; ++j)
        for (std::size_t i = 0; i < HERMITE_COUNT; ++i, ++k)
        {
            shape.unknowns[k] = plate.unknownOf(ex + i / 2, ey + j / 2, i % 2 + 2 * (j % 2));
            shape.plunge[k] = hx.value[i] * hy.value[j];
            shape.slope[k] = hx.slope[i] * hy.value[j];
        }
    return shape;
}

// K of the whole plate into the leading block of `system`: every element the same matrix,
// A_x ⊗ C_y + 2·B_x ⊗ B_y + C_x ⊗ A_y.
void addStiffness(const Plate& plate, linalg::DenseMatrix& system)
{
    const HermiteMatrix ax = curvatureMatrix(plate.sizeX);
    const HermiteMatrix bx = slopeMatrix(plate.sizeX);
    const HermiteMatrix cx = valueMatrix(plate.sizeX);
    const HermiteMatrix ay = curvatureMatrix(plate.sizeY);
    const HermiteMatrix by = slopeMatrix(plate.sizeY);
    const HermiteMatrix cy = valueMatrix(plate.sizeY);
    for (std::size_t ey = 0; ey < plate.countY; ++ey)
        for (std::size_t ex = 0; ex < plate.countX; ++ex)
            for (std::size_t j = 0; j < HERMITE_COUNT; ++j)
                for (std::size_t i = 0; i < HERMITE_COUNT; ++i)
                {
                    const std::size_t row = plate.unknownOf(ex + i / 2, ey + j / 2, i % 2 + 2 * (j % 2));
                    for (std::size_t n = 0; n < HERMITE_COUNT; ++n)
                        for (std::size_t m = 0; m < HERMITE_COUNT; ++m)
                        {
                            const std::size_t column = plate.unknownOf(ex + m / 2, ey + n / 2, m % 2 + 2 * (n % 2));
                            system(row, column) +=
                                ax[i][m] * cy[j][n] + 2.0 * bx[i][m] * by[j][n] + cx[i][m] * ay[j][n];
                        }
                }
}

} // namespace

SurfaceSpline::Interpolation FinitePlateSpline::interpolate(std::span<const std::array<double, 2>> points, double dz,
                                                            std::span<const std::array<double, 2>> targets,
                                                            const Mesh& mesh, base::MemoryBudget& budget)
{
    if (mesh.countX == 0 || mesh.countY == 0)
        throw std::invalid_argument("FinitePlateSpline::interpolate: the plate needs an element along each side");
    const std::size_t n = points.size();
    const auto refuse = [n]()
    {
        throw base::SolverError(
            base::concatenate({"a finite plate spline needs at least three structural points not on a line, found ",
                               std::to_string(n),
                               " that do not hold its plate; add points off the line to its AeroSurfaceSpline1."
                               "nodeSetId, or use a beam spline (AeroBeamSpline2, AeroBeamSpline5)"}));
    };
    if (n < 3 || SurfaceSpline::areOnALine(points))
        refuse();
    const Plate plate = plateOver(points, targets, mesh);
    const std::size_t unknowns = plate.unknownCount();
    const std::size_t order = unknowns + n;

    // [K Nᵀ; N −DZ·I].
    linalg::DenseMatrix system(budget, order, order, "finite plate spline system");
    addStiffness(plate, system);
    for (std::size_t point = 0; point < n; ++point)
    {
        const PointShape shape = shapeAt(plate, points[point]);
        for (std::size_t k = 0; k < shape.unknowns.size(); ++k)
        {
            system(unknowns + point, shape.unknowns[k]) += shape.plunge[k];
            system(shape.unknowns[k], unknowns + point) += shape.plunge[k];
        }
        system(unknowns + point, unknowns + point) = -dz;
    }
    const linalg::DenseLu factor(std::move(system), budget);
    if (factor.isSingular())
        refuse();
    // The unknowns of the plate for a unit displacement of each point: the columns of the inverse on [0; I].
    linalg::DenseMatrix solution(budget, order, n, "finite plate spline solution");
    for (std::size_t point = 0; point < n; ++point)
        solution(unknowns + point, point) = 1.0;
    factor.solve(solution.view());

    SurfaceSpline::Interpolation result{linalg::DenseMatrix(budget, targets.size(), n, "finite plate spline plunge"),
                                        linalg::DenseMatrix(budget, targets.size(), n, "finite plate spline slope")};
    for (std::size_t t = 0; t < targets.size(); ++t)
    {
        const PointShape shape = shapeAt(plate, targets[t]);
        for (std::size_t point = 0; point < n; ++point)
            for (std::size_t k = 0; k < shape.unknowns.size(); ++k)
            {
                result.plunge(t, point) += shape.plunge[k] * solution(shape.unknowns[k], point);
                result.slope(t, point) += shape.slope[k] * solution(shape.unknowns[k], point);
            }
    }
    return result;
}

} // namespace oos::aero
