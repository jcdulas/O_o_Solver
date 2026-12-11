#include "oos/aero/dlm/SlenderBodyTheory.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

namespace oos::aero
{

namespace
{

constexpr double PI = std::numbers::pi;
// A point nearer to the axis than this share of the element's length is on the axis: an element adds nothing there
// (the flow about its own section is the doublet strength itself). A body nearer to a plane of symmetry than this
// share of its length is on it.
constexpr double ON_AXIS_RATIO = 1.0e-9;
// A model carries half of the loads of a body on one of its planes of symmetry.
constexpr double HALF_MODEL_SHARE = 0.5;

// An ellipse whose half-width and half-height differ by less than this share of their sum is a circle.
constexpr double CIRCLE_RATIO = 1.0e-12;
// The far end of a line without end.
constexpr double WITHOUT_END = std::numeric_limits<double>::infinity();

// The velocity over U at the offsets (x − x1, x − x2, y0, z0) from a segment of doublets of the strengths alongY and
// alongZ: the gradient in y and z of (alongY·y0 + alongZ·z0)·F / (4π·r²). A segment without end downstream has
// x − x2 = −∞, where x0/R is −1.
base::Vec3 segmentVelocity(double x01, double x02, double y0, double z0, double beta, double alongY, double alongZ)
{
    const double r2 = y0 * y0 + z0 * z0;
    // x0/R and x0/R³ at an end.
    const auto ratiosAt = [&](double x0) -> std::pair<double, double>
    {
        if (std::isinf(x0))
            return {x0 > 0.0 ? 1.0 : -1.0, 0.0};
        const double length = std::sqrt(x0 * x0 + beta * beta * r2);
        return {x0 / length, x0 / (length * length * length)};
    };
    const auto [ratio1, cube1] = ratiosAt(x01);
    const auto [ratio2, cube2] = ratiosAt(x02);
    const double f = ratio1 - ratio2;
    // (∂F/∂r) / r.
    const double fOverR = -beta * beta * (cube1 - cube2);
    const double along = alongY * y0 + alongZ * z0;
    const double g = along / r2;
    const double gy = alongY / r2 - 2.0 * y0 * along / (r2 * r2);
    const double gz = alongZ / r2 - 2.0 * z0 * along / (r2 * r2);
    return {0.0, (gy * f + g * fOverR * y0) / (4.0 * PI), (gz * f + g * fOverR * z0) / (4.0 * PI)};
}

} // namespace

SlenderBodyTheory::SectionLines SlenderBodyTheory::sectionLines(double halfWidth, double aspectRatio)
{
    SectionLines lines; // a circle: one line on the axis
    const double difference = std::abs(1.0 - aspectRatio);
    if (difference <= CIRCLE_RATIO * (1.0 + aspectRatio))
        return lines;
    // The flow of K lines on the section is in error by about 2·K·(λ/R)^(2·K) of the crossflow, λ/R of the map of
    // Joukowski: (λ/R)² = |1 − AR| / (1 + AR).
    const double squaredRate = difference / (1.0 + aspectRatio);
    const auto errorOf = [squaredRate](std::size_t count)
    {
        return 2.0 * static_cast<double>(count) * std::pow(squaredRate, static_cast<double>(count));
    };
    while (lines.count < MOST_SECTION_LINES && errorOf(lines.count) > SECTION_TOLERANCE)
        ++lines.count;
    lines.isAlongZ = aspectRatio > 1.0;
    const double focalHalfLength = halfWidth * std::sqrt(std::abs(1.0 - aspectRatio * aspectRatio));
    const double step = PI / static_cast<double>(lines.count + 1);
    for (std::size_t k = 0; k < lines.count; ++k)
    {
        const double angle = step * static_cast<double>(k + 1);
        lines.places[k] = focalHalfLength * std::cos(angle);
        lines.shares[k] = 2.0 * std::sin(angle) * std::sin(angle) / static_cast<double>(lines.count + 1);
    }
    return lines;
}

double SlenderBodyTheory::doubletStrength(const AeroBodies& bodies, const SlenderDof& dof)
{
    const AeroBody& body = bodies.bodyOf(dof);
    return sectionStrength(body.halfWidthOf(dof.element), body.aspectRatio, dof.isAlongY);
}

double SlenderBodyTheory::sectionStrength(double halfWidth, double aspectRatio, bool isAlongY)
{
    return PI * (isAlongY ? aspectRatio : 1.0) * (1.0 + aspectRatio) * halfWidth * halfWidth;
}

base::Vec3 SlenderBodyTheory::inducedVelocity(const AeroBodies& bodies, const SlenderDof& dof, base::Vec3 point,
                                              double beta, SymmetryKeys keys)
{
    const AeroBody& body = bodies.bodyOf(dof);
    return lineVelocity(body, body.halfWidthOf(dof.element), body.stations[dof.element],
                        body.stations[dof.element + 1], dof.isAlongY, point, beta, keys);
}

base::Vec3 SlenderBodyTheory::lineVelocity(const AeroBody& body, double halfWidth, double x1, double x2,
                                           bool isAlongY, base::Vec3 point, double beta, SymmetryKeys keys,
                                           bool withBodyItself)
{
    const double onAxis = ON_AXIS_RATIO * (x2 - x1);
    const SectionLines lines = sectionLines(halfWidth, body.aspectRatio);
    // The lines of the body, or of its copy in a mirror: the axis, the places of the lines and the axis of the
    // doublets mirrored, times the factor of the mirror. In the xz plane the doublets along z keep their sense in a
    // symmetric flow and those along y turn over; in the xy plane the reverse.
    const auto from = [&](const PlaneMirror& mirror) -> base::Vec3
    {
        const base::Vec3 axis = mirror.of(body.nose);
        const double fromAxisY = point.y() - axis.y();
        const double fromAxisZ = point.z() - axis.z();
        if (fromAxisY * fromAxisY + fromAxisZ * fromAxisZ <= onAxis * onAxis)
            return {};
        const base::Vec3 doublet = mirror.factor * mirror.of(isAlongY ? base::Vec3{0.0, 1.0, 0.0}
                                                                     : base::Vec3{0.0, 0.0, 1.0});
        base::Vec3 velocity;
        for (std::size_t k = 0; k < lines.count; ++k)
        {
            const base::Vec3 onSection =
                lines.isAlongZ ? base::Vec3{0.0, 0.0, lines.places[k]} : base::Vec3{0.0, lines.places[k], 0.0};
            const base::Vec3 place = mirror.of(onSection);
            const double y0 = fromAxisY - place.y();
            const double z0 = fromAxisZ - place.z();
            if (y0 * y0 + z0 * z0 <= onAxis * onAxis)
                continue;
            velocity = velocity + segmentVelocity(point.x() - x1, point.x() - x2, y0, z0, beta,
                                                  lines.shares[k] * doublet.y(), lines.shares[k] * doublet.z());
        }
        return velocity;
    };
    base::Vec3 velocity = withBodyItself ? from(PlaneMirror{}) : base::Vec3{};
    for (const PlaneMirror& mirror : mirrorsOf(body, keys))
        velocity = velocity + from(mirror);
    return velocity;
}

base::Vec3 SlenderBodyTheory::trailingLineVelocity(base::Vec3 start, double alongY, double alongZ, base::Vec3 point,
                                                   double beta)
{
    const double y0 = point.y() - start.y();
    const double z0 = point.z() - start.z();
    if (y0 == 0.0 && z0 == 0.0)
        return {};
    return segmentVelocity(point.x() - start.x(), -WITHOUT_END, y0, z0, beta, alongY, alongZ);
}

bool SlenderBodyTheory::liesOnPlaneOf(const AeroBody& body, const PlaneMirror& mirror)
{
    const double onPlane = ON_AXIS_RATIO * (body.stations.back() - body.stations.front());
    return (mirror.inXz && std::abs(body.nose.y()) <= onPlane) || (mirror.inXy && std::abs(body.nose.z()) <= onPlane);
}

std::vector<PlaneMirror> SlenderBodyTheory::mirrorsOf(const AeroBody& body, SymmetryKeys keys)
{
    // A mirror in a plane the body lies on gives the body itself, or the copy of the mirror in the other plane.
    std::vector<PlaneMirror> mirrors = planeMirrorsOf(keys);
    std::erase_if(mirrors, [&body](const PlaneMirror& mirror) { return liesOnPlaneOf(body, mirror); });
    return mirrors;
}

AeroBody SlenderBodyTheory::mirroredBody(const AeroBody& body, const PlaneMirror& mirror)
{
    AeroBody copy = body;
    copy.nose = mirror.of(body.nose);
    return copy;
}

double SlenderBodyTheory::loadShareOf(const AeroBody& body, SymmetryKeys keys)
{
    double share = 1.0;
    if (keys.xz != 0 && liesOnPlaneOf(body, PlaneMirror{true, false}))
        share *= HALF_MODEL_SHARE;
    if (keys.xy != 0 && liesOnPlaneOf(body, PlaneMirror{false, true}))
        share *= HALF_MODEL_SHARE;
    return share;
}

std::vector<WeightTerm> SlenderBodyTheory::forceTerms(const AeroBoxes& boxes, SymmetryKeys keys)
{
    std::vector<WeightTerm> terms;
    // The lifting boxes: their force and their moment as they are.
    for (std::size_t box = 0; box < boxes.liftingCount(); ++box)
    {
        terms.push_back({2 * box, 2 * box, 1.0});
        terms.push_back({2 * box + 1, 2 * box + 1, 1.0});
    }
    const AeroBodies& bodies = boxes.bodies();
    const std::vector<SlenderDof>& dofs = bodies.dofs();
    for (std::size_t d = 0; d < dofs.size(); ++d)
    {
        const AeroBody& body = bodies.bodyOf(dofs[d]);
        const std::size_t element = dofs[d].element;
        const std::size_t last = body.elementCount() - 1;
        const double ratio = dofs[d].isAlongY ? body.aspectRatio * body.aspectRatio : 1.0;
        const std::size_t row = 2 * (boxes.liftingCount() + d);
        // The force 2π·[(a²·ε)_aft − (a²·ε)_fore] with ε = −w: −2π·a²·w at the aft end, +2π·a²·w at the fore end, w at
        // an end the mean of the two elements it joins.
        const auto addEnd = [&](std::size_t station, double sign, std::size_t before, std::size_t after)
        {
            const double a = body.halfWidths[station];
            const double coefficient = sign * 2.0 * PI * ratio * a * a * loadShareOf(body, keys);
            for (const std::size_t source : {before, after})
                terms.push_back({row, 2 * (boxes.liftingCount() + bodies.indexOf(dofs[d], source)),
                                 0.5 * coefficient});
        };
        addEnd(element + 1, -1.0, element, element == last ? element : element + 1);
        addEnd(element, 1.0, element == 0 ? element : element - 1, element);
    }
    return terms;
}

} // namespace oos::aero
