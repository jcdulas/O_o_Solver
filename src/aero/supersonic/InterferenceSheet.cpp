#include "oos/aero/supersonic/InterferenceSheet.hpp"

#include "oos/aero/dlm/SlenderBodyTheory.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/linalg/dense/DenseLu.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <cmath>
#include <numbers>
#include <string>

namespace oos::aero
{

namespace
{

constexpr double FOUR_PI = 4.0 * std::numbers::pi;
constexpr double TWO_PI = 2.0 * std::numbers::pi;
// A line of the body itself nearer to a point of its wall than this share of its arc passes through the point.
constexpr double ON_STRIP_SHARE = 0.25;
// The potential of a strip of width ds at its own line is that of a line at ds / (2e) (ln r averaged over the strip).
constexpr double STRIP_RADIUS_SHARE = 0.5 / std::numbers::e;

// Q(x0, r) and ∂Q/∂r of a unit jump of the second derivative of the strength (the class comment); nothing outside the
// cone of the knot.
struct KnotTerms
{
    double value = 0.0;
    double radial = 0.0;
};

KnotTerms knotTerms(double x0, double r, double beta)
{
    const double reach = beta * r;
    if (!(x0 > reach))
        return {};
    const double angle = std::acosh(x0 / reach);
    const double root = std::sqrt(x0 * x0 - reach * reach);
    return {0.5 * (angle * (x0 * x0 + 0.5 * reach * reach) - 1.5 * x0 * root),
            0.5 * beta * (reach * angle - x0 * root / reach)};
}

// The lines of the body (unless `withBodyItself` is false) and their copies in its mirrors, as (y, z, strength factor,
// whether of the body itself): what `perLine` gives for each, summed.
template <typename Value, typename PerLine>
Value sumOverLines(const AeroBody& body, std::span<const InterferenceSheet::Line> lines, SymmetryKeys keys,
                   bool withBodyItself, const PerLine& perLine)
{
    Value sum{};
    if (withBodyItself)
        for (const InterferenceSheet::Line& line : lines)
            sum = sum + perLine(line, line.y, line.z, 1.0, true);
    // A source is a number: its copy in a mirror is at the mirrored place, times the factor of the mirror.
    for (const PlaneMirror& mirror : SlenderBodyTheory::mirrorsOf(body, keys))
        for (const InterferenceSheet::Line& line : lines)
        {
            const base::Vec3 place = mirror.of(base::Vec3{0.0, line.y, line.z});
            sum = sum + perLine(line, place.y(), place.z(), mirror.factor, false);
        }
    return sum;
}

} // namespace

std::vector<InterferenceSheet::Line> InterferenceSheet::linesOf(const AeroBody& body, const InterferenceDof& dof,
                                                                base::MemoryBudget& budget)
{
    const std::vector<TubePoint> points = BodyInterference::tubePointsOf(body, dof);
    const std::size_t count = points.size();
    // The plane flow of the section in a unit crossflow along the direction of the element: the densities σ with
    // σ_i·(1/2 + ds_i·κ_i / 4π) + Σ_(l≠i) σ_l·ds_l·(ρ_il·n_i) / (2π·ρ_il²) = −e·n_i.
    linalg::DenseMatrix plane(budget, count, count, "plane flow of an interference sheet");
    linalg::DenseMatrix densities(budget, count, 1, "densities of an interference sheet");
    for (std::size_t i = 0; i < count; ++i)
    {
        const base::Vec3 normal = points[i].normal;
        for (std::size_t l = 0; l < count; ++l)
        {
            if (l == i)
            {
                plane(i, i) = 0.5 + points[i].arc * points[i].curvature / FOUR_PI;
                continue;
            }
            const double y0 = points[i].point.y() - points[l].point.y();
            const double z0 = points[i].point.z() - points[l].point.z();
            const double squared = y0 * y0 + z0 * z0;
            if (squared > 0.0)
                plane(i, l) = points[l].arc * (y0 * normal.y() + z0 * normal.z()) / (TWO_PI * squared);
        }
        densities(i, 0) = -(dof.isAlongY ? normal.y() : normal.z());
    }
    const linalg::DenseLu factor(std::move(plane), budget);
    if (factor.isSingular())
        throw base::SolverError(base::concatenate(
            {"AeroBody2 ", std::to_string(body.id), ": the plane flow about the section of its interference element ",
             std::to_string(dof.element + 1),
             " cannot be solved at its angles (two of them at the same point of the section); give distinct angles "
             "around the tube in AeroBodyProp2.angleListId1 or angleListId2"}));
    factor.solve(densities.view());
    // Those of a unit doublet strength: of the crossflow 1 / sectionStrength.
    const double perStrength =
        1.0 / SlenderBodyTheory::sectionStrength(body.tubeRadii[dof.element], body.aspectRatio, dof.isAlongY);
    std::vector<Line> lines; // bounded by the angles of the element
    lines.reserve(count);
    for (std::size_t i = 0; i < count; ++i)
    {
        const double density = perStrength * densities(i, 0);
        lines.push_back({points[i].point.y(), points[i].point.z(), density * points[i].arc, points[i].arc,
                         density * (0.5 + points[i].arc * points[i].curvature / FOUR_PI)});
    }
    return lines;
}

base::Vec3 InterferenceSheet::velocity(const AeroBody& body, std::span<const Line> lines,
                                       std::span<const SupersonicLineDoublets::Knot> knots, base::Vec3 point,
                                       double beta, SymmetryKeys keys, bool isOnWall, bool withBodyItself)
{
    return sumOverLines<base::Vec3>(
        body, lines, keys, withBodyItself,
        [&](const Line& line, double y, double z, double factor, bool isOfBody) -> base::Vec3
        {
            const double y0 = point.y() - y;
            const double z0 = point.z() - z;
            const double r = std::hypot(y0, z0);
            if (!(r > 0.0) || (isOnWall && isOfBody && r < ON_STRIP_SHARE * line.arc))
                return {};
            double radial = 0.0;
            for (const SupersonicLineDoublets::Knot& knot : knots)
                radial += knot.jump * knotTerms(point.x() - knot.x, r, beta).radial;
            // φ = −(1/2π)·Σ c·Q: the velocity along the radius is −(1/2π)·Σ c·∂Q/∂r.
            const double along = -factor * line.strength * radial / (TWO_PI * r);
            return {0.0, along * y0, along * z0};
        });
}

double InterferenceSheet::potential(const AeroBody& body, std::span<const Line> lines,
                                    std::span<const SupersonicLineDoublets::Knot> knots, base::Vec3 point, double beta,
                                    SymmetryKeys keys)
{
    return sumOverLines<double>(body, lines, keys, true,
                                [&](const Line& line, double y, double z, double factor, bool isOfBody)
                                {
                                    const double strip = STRIP_RADIUS_SHARE * line.arc;
                                    double r = std::hypot(point.y() - y, point.z() - z);
                                    if (isOfBody && r < strip)
                                        r = strip;
                                    if (!(r > 0.0))
                                        return 0.0;
                                    double value = 0.0;
                                    for (const SupersonicLineDoublets::Knot& knot : knots)
                                        value += knot.jump * knotTerms(point.x() - knot.x, r, beta).value;
                                    return -factor * line.strength * value / TWO_PI;
                                });
}

} // namespace oos::aero
