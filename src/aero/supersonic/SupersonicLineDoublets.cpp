#include "oos/aero/supersonic/SupersonicLineDoublets.hpp"

#include "oos/aero/dlm/SlenderBodyTheory.hpp"

#include <cmath>
#include <numbers>

namespace oos::aero
{

namespace
{

constexpr double TWO_PI = 2.0 * std::numbers::pi;
// A point nearer to a line than this share of the length of its knots is on the line (SlenderBodyTheory).
constexpr double ON_LINE_RATIO = 1.0e-9;
// The share of a chord over which each of the two corners of a rise is rounded (riseOver).
constexpr double RISE_ROUNDED_SHARE = 0.125;

// The velocity across the stream, at the offset (y0, z0) from the line and x0 behind the knot, of a unit jump of the
// second derivative of the strength along (alongY, alongZ): the class comment. Nothing outside the cone of the knot.
base::Vec3 knotVelocity(double x0, double y0, double z0, double alongY, double alongZ, double beta)
{
    const double r2 = y0 * y0 + z0 * z0;
    const double reach = beta * std::sqrt(r2); // B·r
    if (!(x0 > reach))
        return {};
    const double angle = std::acosh(x0 / reach);
    const double p = 0.5 * (x0 * std::sqrt(x0 * x0 - reach * reach) - reach * reach * angle);
    const double along = alongY * y0 + alongZ * z0;
    // (∂P/∂r) / r − 2·P / r².
    const double radial = -(beta * beta * angle + 2.0 * p / r2);
    const double factor = 1.0 / (TWO_PI * r2);
    return {0.0, factor * (alongY * p + along * y0 * radial), factor * (alongZ * p + along * z0 * radial)};
}

} // namespace

SupersonicLineDoublets::ElementSpline SupersonicLineDoublets::elementSpline(std::span<const double> stations,
                                                                            std::size_t element)
{
    const std::size_t last = stations.size() - 1; // the last station
    // The four knots, with the one added beyond the nose or the tail at the length of the end element.
    const std::array<double, 4> t{element == 0 ? 2.0 * stations[0] - stations[1] : stations[element - 1],
                                  stations[element], stations[element + 1],
                                  element + 1 == last ? 2.0 * stations[last] - stations[last - 1]
                                                      : stations[element + 2]};
    ElementSpline spline;
    for (std::size_t k = 0; k < t.size(); ++k)
    {
        double product = 1.0;
        for (std::size_t m = 0; m < t.size(); ++m)
            if (m != k)
                product *= t[k] - t[m];
        spline[k] = {t[k], -2.0 * (t[3] - t[0]) / product};
    }
    return spline;
}

SupersonicLineDoublets::Rise SupersonicLineDoublets::riseOver(double start, double end)
{
    const double length = end - start;
    const double rounded = RISE_ROUNDED_SHARE * length;
    // f'' is +jump over the first rounded length and −jump over the last, so that f' is jump·rounded in between and
    // f rises by jump·rounded·(length − rounded).
    const double jump = 1.0 / (rounded * (length - rounded));
    return {Knot{start, jump}, Knot{start + rounded, -jump}, Knot{end - rounded, -jump}, Knot{end, jump}};
}

double SupersonicLineDoublets::strengthAt(std::span<const Knot> knots, double x)
{
    double strength = 0.0;
    for (const Knot& knot : knots)
        if (x > knot.x)
            strength += 0.5 * knot.jump * (x - knot.x) * (x - knot.x);
    return strength;
}

double SupersonicLineDoublets::integralOf(const ElementSpline& spline)
{
    return (spline.back().x - spline.front().x) / 3.0;
}

base::Vec3 SupersonicLineDoublets::lineVelocity(std::span<const Knot> knots, double y, double z, double alongY,
                                                double alongZ, base::Vec3 point, double beta)
{
    const double y0 = point.y() - y;
    const double z0 = point.z() - z;
    const double onLine = ON_LINE_RATIO * (knots.back().x - knots.front().x);
    if (y0 * y0 + z0 * z0 <= onLine * onLine)
        return {};
    base::Vec3 velocity;
    for (const Knot& knot : knots)
        velocity = velocity + knot.jump * knotVelocity(point.x() - knot.x, y0, z0, alongY, alongZ, beta);
    return velocity;
}

base::Vec3 SupersonicLineDoublets::sectionVelocity(const AeroBody& body, double halfWidth, std::span<const Knot> knots,
                                                   bool isAlongY, base::Vec3 point, double beta, int mirrorSign,
                                                   bool withBodyItself)
{
    const SlenderBodyTheory::SectionLines lines = SlenderBodyTheory::sectionLines(halfWidth, body.aspectRatio);
    // The lines of the body (side +1) or of its mirror in the xz plane (side −1), of the strength `strength`.
    const double onAxis = ON_LINE_RATIO * (knots.back().x - knots.front().x);
    const auto from = [&](double side, double strength) -> base::Vec3
    {
        // On the axis of the body its doublets add nothing: the flow about its own section is their strength itself.
        const double fromAxisY = point.y() - side * body.nose.y();
        const double fromAxisZ = point.z() - body.nose.z();
        if (fromAxisY * fromAxisY + fromAxisZ * fromAxisZ <= onAxis * onAxis)
            return {};
        base::Vec3 velocity;
        for (std::size_t k = 0; k < lines.count; ++k)
        {
            const double y = side * (body.nose.y() + (lines.isAlongZ ? 0.0 : lines.places[k]));
            const double z = body.nose.z() + (lines.isAlongZ ? lines.places[k] : 0.0);
            const double share = strength * lines.shares[k];
            velocity = velocity +
                       lineVelocity(knots, y, z, isAlongY ? share : 0.0, isAlongY ? 0.0 : share, point, beta);
        }
        return velocity;
    };
    base::Vec3 velocity = withBodyItself ? from(1.0, 1.0) : base::Vec3{};
    // The mirror of the body in the xz plane: its doublets along z keep their sense in a symmetric flow, those along
    // y turn over (SlenderBodyTheory::lineVelocity).
    if (mirrorSign != 0 && !SlenderBodyTheory::isOnSymmetryPlane(body, mirrorSign))
        velocity = velocity + from(-1.0, isAlongY ? -static_cast<double>(mirrorSign)
                                                  : static_cast<double>(mirrorSign));
    return velocity;
}

} // namespace oos::aero
