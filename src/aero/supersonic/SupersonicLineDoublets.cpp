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

// The potential of the same unit jump: (e·ρ) / (2π·r²)·P.
double knotPotential(double x0, double y0, double z0, double alongY, double alongZ, double beta)
{
    const double r2 = y0 * y0 + z0 * z0;
    const double reach = beta * std::sqrt(r2);
    if (!(x0 > reach))
        return 0.0;
    const double p = 0.5 * (x0 * std::sqrt(x0 * x0 - reach * reach) - reach * reach * std::acosh(x0 / reach));
    return (alongY * y0 + alongZ * z0) * p / (TWO_PI * r2);
}

// The lines of the doublets of a section of `body` (SlenderBodyTheory::sectionLines), with the copies in the mirrors
// of the body and without the body itself when `withBodyItself` is false: what `perLine` (place, doublet) gives for
// each, summed. A point on the axis of the body, or of a copy, takes nothing from it.
template <typename Value, typename PerLine>
Value sumOverSection(const AeroBody& body, double halfWidth, std::span<const SupersonicLineDoublets::Knot> knots,
                     bool isAlongY, base::Vec3 point, SymmetryKeys keys, bool withBodyItself, const PerLine& perLine)
{
    const SlenderBodyTheory::SectionLines lines = SlenderBodyTheory::sectionLines(halfWidth, body.aspectRatio);
    // The lines of the body, or of its copy in a mirror: the lines and the axis of their doublets mirrored, times the
    // factor of the mirror (SlenderBodyTheory::lineVelocity).
    const double onAxis = ON_LINE_RATIO * (knots.back().x - knots.front().x);
    const auto from = [&](const PlaneMirror& mirror) -> Value
    {
        // On the axis of the body its doublets add nothing: the flow about its own section is their strength itself.
        const base::Vec3 axis = mirror.of(body.nose);
        const double fromAxisY = point.y() - axis.y();
        const double fromAxisZ = point.z() - axis.z();
        if (fromAxisY * fromAxisY + fromAxisZ * fromAxisZ <= onAxis * onAxis)
            return Value{};
        const base::Vec3 doublet = mirror.factor * mirror.of(isAlongY ? base::Vec3{0.0, 1.0, 0.0}
                                                                     : base::Vec3{0.0, 0.0, 1.0});
        Value sum{};
        for (std::size_t k = 0; k < lines.count; ++k)
        {
            const base::Vec3 line = mirror.of(body.nose + (lines.isAlongZ ? base::Vec3{0.0, 0.0, lines.places[k]}
                                                                          : base::Vec3{0.0, lines.places[k], 0.0}));
            sum = sum + perLine(line, lines.shares[k] * doublet);
        }
        return sum;
    };
    Value sum = withBodyItself ? from(PlaneMirror{}) : Value{};
    for (const PlaneMirror& mirror : SlenderBodyTheory::mirrorsOf(body, keys))
        sum = sum + from(mirror);
    return sum;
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
                                                   bool isAlongY, base::Vec3 point, double beta, SymmetryKeys keys,
                                                   bool withBodyItself)
{
    return sumOverSection<base::Vec3>(body, halfWidth, knots, isAlongY, point, keys, withBodyItself,
                                      [&](base::Vec3 line, base::Vec3 doublet)
                                      {
                                          return lineVelocity(knots, line.y(), line.z(), doublet.y(), doublet.z(),
                                                              point, beta);
                                      });
}

double SupersonicLineDoublets::linePotential(std::span<const Knot> knots, double y, double z, double alongY,
                                             double alongZ, base::Vec3 point, double beta)
{
    const double y0 = point.y() - y;
    const double z0 = point.z() - z;
    const double onLine = ON_LINE_RATIO * (knots.back().x - knots.front().x);
    if (y0 * y0 + z0 * z0 <= onLine * onLine)
        return 0.0;
    double potential = 0.0;
    for (const Knot& knot : knots)
        potential += knot.jump * knotPotential(point.x() - knot.x, y0, z0, alongY, alongZ, beta);
    return potential;
}

double SupersonicLineDoublets::sectionPotential(const AeroBody& body, double halfWidth, std::span<const Knot> knots,
                                                bool isAlongY, base::Vec3 point, double beta, SymmetryKeys keys,
                                                bool withBodyItself)
{
    return sumOverSection<double>(body, halfWidth, knots, isAlongY, point, keys, withBodyItself,
                                  [&](base::Vec3 line, base::Vec3 doublet)
                                  {
                                      return linePotential(knots, line.y(), line.z(), doublet.y(), doublet.z(), point,
                                                           beta);
                                  });
}

} // namespace oos::aero
