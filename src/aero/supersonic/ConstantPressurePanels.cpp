#include "oos/aero/supersonic/ConstantPressurePanels.hpp"

#include "oos/aero/dlm/DoubletLatticeSteady.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace oos::aero
{

namespace
{

constexpr double FOUR_PI = 4.0 * std::numbers::pi;
const base::Vec3 FLOW{1.0, 0.0, 0.0};
// An edge whose slope t has |t² − B²| below this share of B² is sonic: I0 takes its limit form there (the forms of
// the two sides lose their digits as the edge comes to it).
constexpr double SONIC_EDGE_RATIO = 1.0e-12;
// The smallest number a logarithm is taken of: at a point on an edge itself the integrals are infinite, and the
// velocity there is left finite and without meaning (no control point is on an edge of its own panel).
constexpr double SMALLEST_LOG_ARGUMENT = std::numeric_limits<double>::min();

// The edge of a region seen from a point (the class comment of ConstantPressurePanels): along the edge, at u from its
// start, R² = a·u² + 2·b·u + c.
struct EdgeSight
{
    double x = 0.0; // the point from the start of the edge: along the stream,
    double s = 0.0; // along the span,
    double n = 0.0; // and along the normal (0 for a point in the plane of the panel)
    double slope = 0.0; // t
    double length = 0.0;
    double betaSquared = 0.0; // B²
    double a = 0.0;
    double b = 0.0;
    double c = 0.0;
    double xLine = 0.0; // X' = X − t·S: the point from the line of the edge, along the stream
    double core = 0.0; // the distance below which the point is in the plane, or on a line

    [[nodiscard]] double squaredR(double u) const { return (a * u + 2.0 * b) * u + c; }
    [[nodiscard]] double r(double u) const { return std::sqrt(std::max(0.0, squaredR(u))); }
};

EdgeSight sightOf(double x, double s, double n, double slope, double length, double beta)
{
    EdgeSight edge;
    edge.core = ConstantPressurePanels::ON_PLANE_RATIO * length;
    edge.x = x;
    edge.s = s;
    edge.n = std::abs(n) <= edge.core ? 0.0 : n;
    edge.slope = slope;
    edge.length = length;
    edge.betaSquared = beta * beta;
    edge.a = slope * slope - edge.betaSquared;
    edge.b = -(slope * x - edge.betaSquared * s);
    edge.c = x * x - edge.betaSquared * (s * s + edge.n * edge.n);
    edge.xLine = x - slope * s;
    return edge;
}

// A place along the edge with R there: 0 at a root of R², where the rounding of R² would leave its square root, some
// 1e-8 of the lengths, in the closed forms.
struct EdgePlace
{
    double u = 0.0;
    double r = 0.0;
};

// The places along the edge between which R² keeps its sign: its start, the roots of R² inside it, its end.
struct EdgePieces
{
    std::array<EdgePlace, 4> ends{};
    std::size_t count = 0;
};

EdgePieces piecesOf(const EdgeSight& edge)
{
    EdgePieces pieces;
    pieces.ends[pieces.count++] = {0.0, edge.r(0.0)};
    const double discriminant = edge.b * edge.b - edge.a * edge.c;
    if (discriminant > 0.0)
    {
        // The roots q / a and c / q of a·u² + 2·b·u + c, q = −(b ± √(b² − a·c)) with the sign of b: the form that
        // keeps its digits for a small a (a sonic edge has the second root alone).
        const double q = -(edge.b + std::copysign(std::sqrt(discriminant), edge.b));
        std::array<double, 2> roots{-1.0, -1.0}; // −1: no root (outside the edge)
        if (q != 0.0 && edge.a != 0.0)
            roots[0] = q / edge.a;
        if (q != 0.0)
            roots[1] = edge.c / q;
        if (roots[0] > roots[1])
            std::swap(roots[0], roots[1]);
        for (const double root : roots)
            if (root > 0.0 && root < edge.length)
                pieces.ends[pieces.count++] = {root, 0.0};
    }
    pieces.ends[pieces.count++] = {edge.length, edge.r(edge.length)};
    return pieces;
}

// I0 = ∫ du / R from `lo` to `hi`, a piece of the edge inside the forecone. With y = a·u + b, y² − a·R² is the
// discriminant b² − a·c at any u:
//   a < 0 (supersonic edge): the primitive is −asin(y / √(b² − a·c)) / √(−a); the difference of the two angles is
//     taken by its sine and cosine, which keeps its digits near a sonic edge and between two roots (π);
//   a > 0 (subsonic edge): ln|y + √a·R| / √a, the argument written (b² − a·c) / (y − √a·R) where y < 0;
//   a = 0 (sonic edge): R / b, written 2·(hi − lo) / (R_hi + R_lo).
double inverseRIntegral(const EdgeSight& edge, EdgePlace lo, EdgePlace hi)
{
    const double rLo = lo.r;
    const double rHi = hi.r;
    if (std::abs(edge.a) <= SONIC_EDGE_RATIO * edge.betaSquared)
        return rHi + rLo > 0.0 ? 2.0 * (hi.u - lo.u) / (rHi + rLo) : 0.0;
    const double yLo = edge.a * lo.u + edge.b;
    const double yHi = edge.a * hi.u + edge.b;
    if (edge.a < 0.0)
    {
        const double root = std::sqrt(-edge.a);
        return std::abs(std::atan2(root * (yHi * rLo - yLo * rHi), -edge.a * rHi * rLo + yHi * yLo)) / root;
    }
    const double root = std::sqrt(edge.a);
    const double discriminant = edge.b * edge.b - edge.a * edge.c;
    const auto argumentAt = [&](double y, double r)
    { return std::max(std::abs(y >= 0.0 ? y + root * r : discriminant / (y - root * r)), SMALLEST_LOG_ARGUMENT); };
    return std::log(argumentAt(yHi, rHi) / argumentAt(yLo, rLo)) / root;
}

// J from `lo` to `hi` for a point in the plane of the panel, away from the line of the edge (X' ≠ 0). With
// g = |X'| + sign(X')·t·s0, (g + R)·(g − R) = B²·s0², and
//     J(hi) − J(lo) = ln|((g + R) / s0 at hi) / ((g + R) / s0 at lo)| / |X'|.
// At an end of the edge on whose side line the point is (s0 = 0) the term (g + R) / s0 is infinite; it is taken with
// |X'| in place of s0. The panel that shares the side has the same term with the other sign, so that the two leave
// the principal value, whatever is put there.
double inPlaneIntegral(const EdgeSight& edge, EdgePlace lo, EdgePlace hi)
{
    const double reach = std::abs(edge.xLine);
    const double sense = edge.xLine < 0.0 ? -1.0 : 1.0;
    const auto termAt = [&](EdgePlace place)
    {
        const double s0 = edge.s - place.u;
        const double g = reach + sense * edge.slope * s0;
        const double r = place.r;
        const double sum = g >= 0.0 ? g + r : edge.betaSquared * s0 * s0 / (g - r);
        const double distance = std::abs(s0) <= edge.core ? reach : std::abs(s0);
        return std::max(std::abs(sum) / distance, SMALLEST_LOG_ARGUMENT);
    };
    return std::log(termAt(hi) / termAt(lo)) / reach;
}

// K = ∫ du / ((s0 − i·N)·R) from `lo` to `hi` for a point off the plane: I1 = Im(K) / N and I2 = Re(K). The
// primitive in s0 is −ln(Z) / w (class comment); the imaginary part of ln(Z) changes in one sense along the edge, by
// π at most, which gives the argument of the ratio of the two Z its sign.
std::complex<double> offPlaneIntegral(const EdgeSight& edge, EdgePlace lo, EdgePlace hi)
{
    const double t = edge.slope;
    const std::complex<double> w(edge.xLine, t * edge.n);
    const auto zAt = [&](EdgePlace place)
    {
        const double s0 = edge.s - place.u;
        const double r = place.r;
        const std::complex<double> numerator(
            edge.xLine * edge.xLine + t * edge.xLine * s0 - edge.betaSquared * edge.n * edge.n + edge.xLine * r,
            edge.n * (edge.a * s0 + t * edge.xLine + t * r));
        return numerator / std::complex<double>(s0, -edge.n);
    };
    const std::complex<double> zLo = zAt(lo);
    const std::complex<double> zHi = zAt(hi);
    // On the envelope of the Mach cones of a supersonic edge the piece shrinks to a point where Z = 0.
    if (!(std::abs(zLo) > 0.0) || !(std::abs(zHi) > 0.0))
        return {};
    const std::complex<double> ratio = zLo / zHi;
    const std::complex<double> logarithm(std::log(std::abs(ratio)), -std::copysign(std::abs(std::arg(ratio)), edge.n));
    return -logarithm / w;
}

// The velocity, times 2π/γ0, of the sheet behind the piece of the edge from `lo` to `hi`.
ConstantPressurePanels::RegionVelocity sheetVelocity(const EdgeSight& edge, EdgePlace lo, EdgePlace hi)
{
    const double t = edge.slope;
    const double i0 = inverseRIntegral(edge, lo, hi);
    ConstantPressurePanels::RegionVelocity velocity;
    velocity.alongNormal = -(edge.betaSquared - t * t) * i0;
    // An unswept edge leaves I0 alone, in the plane or off it; so does a point of the plane on the line of the edge.
    if (t == 0.0)
        return velocity;
    if (edge.n == 0.0)
    {
        if (std::abs(edge.xLine) > edge.core)
            velocity.alongNormal += t * edge.xLine * inPlaneIntegral(edge, lo, hi);
        return velocity;
    }
    const std::complex<double> k = offPlaneIntegral(edge, lo, hi);
    const double i1 = k.imag() / edge.n;
    const double i2 = k.real();
    velocity.alongNormal -= t * t * edge.n * edge.n * i1 - t * edge.xLine * i2;
    velocity.alongSpan = -(t * edge.n * edge.xLine * i1 + t * t * edge.n * i2);
    return velocity;
}

// The velocity, times 2π/γ0, of the vortex of unit growth along the side from an end of the edge, at the point
// (x, s, n) from that end: R_C·(−n, s) / (s² + n²) inside the cone of the end, nothing outside, nor on the line.
ConstantPressurePanels::RegionVelocity sideVortexVelocity(double x, double s, double n, const EdgeSight& edge)
{
    const double squaredDistance = s * s + n * n;
    const double squaredR = x * x - edge.betaSquared * squaredDistance;
    if (x <= 0.0 || squaredR <= 0.0 || squaredDistance <= edge.core * edge.core)
        return {};
    const double factor = std::sqrt(squaredR) / squaredDistance;
    return {-factor * n, factor * s};
}

// A panel mirrored in the xz plane, in the xy plane or in both, with its normal.
AeroBox mirroredPanel(const AeroBox& box, bool inXz, bool inXy)
{
    const auto mirrored = [&](base::Vec3 v)
    { return base::Vec3{v.x(), inXz ? -v.y() : v.y(), inXy ? -v.z() : v.z()}; };
    AeroBox image = box;
    image.leadingStart = mirrored(box.leadingStart);
    image.leadingEnd = mirrored(box.leadingEnd);
    image.trailingStart = mirrored(box.trailingStart);
    image.trailingEnd = mirrored(box.trailingEnd);
    image.normal = mirrored(box.normal);
    return image;
}

// A panel that acts at the control points with the factor its pressure has: the panel of a box, or one of its images.
struct ActingPanel
{
    AeroBox panel;
    double factor = 1.0;
};

// The panel of a box and its images in the planes of symmetry: s·Δcp on the mirrored normal in each plane,
// sXZ·sXY·Δcp in both.
std::vector<ActingPanel> withImages(const AeroBox& box, std::int32_t symmetryXz, std::int32_t symmetryXy)
{
    std::vector<ActingPanel> panels{{box, 1.0}}; // four at most
    if (symmetryXz != 0)
        panels.push_back({mirroredPanel(box, true, false), static_cast<double>(symmetryXz)});
    if (symmetryXy != 0)
        panels.push_back({mirroredPanel(box, false, true), static_cast<double>(symmetryXy)});
    if (symmetryXz != 0 && symmetryXy != 0)
        panels.push_back({mirroredPanel(box, true, true), static_cast<double>(symmetryXz * symmetryXy)});
    return panels;
}

} // namespace

ConstantPressurePanels::RegionVelocity ConstantPressurePanels::regionVelocity(double x, double s, double n,
                                                                              double slope, double length, double beta)
{
    const EdgeSight edge = sightOf(x, s, n, slope, length, beta);
    RegionVelocity velocity;
    // The sheet, over the pieces of the edge inside the forecone of the point: upstream of it, with R² > 0.
    const EdgePieces pieces = piecesOf(edge);
    for (std::size_t p = 0; p + 1 < pieces.count; ++p)
    {
        const EdgePlace lo = pieces.ends[p];
        const EdgePlace hi = pieces.ends[p + 1];
        const double middle = 0.5 * (lo.u + hi.u);
        if (!(hi.u > lo.u) || edge.x - slope * middle <= 0.0 || edge.squaredR(middle) <= 0.0)
            continue;
        const RegionVelocity ofPiece = sheetVelocity(edge, lo, hi);
        velocity.alongSpan += ofPiece.alongSpan;
        velocity.alongNormal += ofPiece.alongNormal;
    }
    // The vortices of the two sides: + from the end of the edge, − from its start.
    const RegionVelocity fromEnd = sideVortexVelocity(edge.x - slope * length, edge.s - length, edge.n, edge);
    const RegionVelocity fromStart = sideVortexVelocity(edge.x, edge.s, edge.n, edge);
    velocity.alongSpan += fromEnd.alongSpan - fromStart.alongSpan;
    velocity.alongNormal += fromEnd.alongNormal - fromStart.alongNormal;
    return velocity;
}

base::Vec3 ConstantPressurePanels::panelVelocity(const AeroBox& box, base::Vec3 point, double beta)
{
    // The frame of the panel: s across the stream from one side to the other, n = x × s. The pressure of the box is
    // along its own normal, which is n or its opposite.
    const base::Vec3 across = box.leadingEnd - box.leadingStart;
    const base::Vec3 span{0.0, across.y(), across.z()};
    const double length = base::norm(span);
    if (!(length > 0.0))
        return {};
    const base::Vec3 s = span / length;
    const base::Vec3 n = base::cross(FLOW, s);
    const auto regionBehind = [&](base::Vec3 start, base::Vec3 end)
    {
        const base::Vec3 offset = point - start;
        return regionVelocity(offset.x(), base::dot(offset, s), base::dot(offset, n), (end.x() - start.x()) / length,
                              length, beta);
    };
    const RegionVelocity leading = regionBehind(box.leadingStart, box.leadingEnd);
    const RegionVelocity trailing = regionBehind(box.trailingStart, box.trailingEnd);
    // γ0 / 2π = Δcp / 4π over U.
    const double factor = (base::dot(n, box.normal) < 0.0 ? -1.0 : 1.0) / FOUR_PI;
    return factor * ((leading.alongSpan - trailing.alongSpan) * s + (leading.alongNormal - trailing.alongNormal) * n);
}

linalg::DenseMatrix ConstantPressurePanels::normalwashFactors(const AeroBoxes& boxes, double mach,
                                                              std::int32_t symmetryXz, std::int32_t symmetryXy,
                                                              base::MemoryBudget& budget)
{
    if (!(mach > 1.0))
        throw std::invalid_argument(base::concatenate(
            {"ConstantPressurePanels: expected a supersonic Mach number (above 1), found ", std::to_string(mach)}));
    for (const std::int32_t key : {symmetryXz, symmetryXy})
        if (key < -1 || key > 1)
            throw std::invalid_argument(base::concatenate(
                {"ConstantPressurePanels: expected symmetry keys of -1, 0 or 1, found ", std::to_string(key)}));
    if (boxes.regime() != FlowRegime::Supersonic || boxes.hasBodies())
        throw std::invalid_argument("ConstantPressurePanels: expected boxes laid out for the supersonic flow "
                                    "(FlowRegime::Supersonic), without bodies");
    const double beta = std::sqrt(mach * mach - 1.0);
    const std::size_t n = boxes.size();
    linalg::DenseMatrix d(budget, n, n, "constant-pressure panel normalwash factors");
    for (std::size_t j = 0; j < n; ++j)
    {
        const std::vector<ActingPanel> panels = withImages(boxes[j], symmetryXz, symmetryXy);
        for (std::size_t i = 0; i < n; ++i)
        {
            const AeroBox& receiver = boxes[i];
            // Boxes of different interference groups do not act on each other.
            if (receiver.groupId != boxes[j].groupId)
                continue;
            base::Vec3 velocity;
            for (const ActingPanel& acting : panels)
                velocity = velocity + acting.factor * panelVelocity(acting.panel, receiver.controlPoint, beta);
            d(i, j) = base::dot(receiver.normal, velocity);
        }
    }
    return d;
}

linalg::DenseMatrix steadyNormalwashFactors(const AeroBoxes& boxes, double mach, std::int32_t symmetryXz,
                                            std::int32_t symmetryXy, base::MemoryBudget& budget)
{
    if (mach == 1.0)
        throw base::SolverError("the steady aerodynamics are those of the linearised flow, which has no solution at "
                                "Mach 1; give a Mach number below 1 (the doublet-lattice method) or above 1 (the "
                                "panels of constant pressure)");
    const FlowRegime regime = flowRegimeOf(mach);
    if (regime != boxes.regime())
        throw base::SolverError(base::concatenate(
            {"the aerodynamic boxes are laid out for the ",
             boxes.regime() == FlowRegime::Supersonic ? "supersonic" : "subsonic", " flow, and Mach ",
             std::to_string(mach), " is ", regime == FlowRegime::Supersonic ? "supersonic" : "subsonic",
             ": the two methods place the control points of the boxes differently; solve the subsonic and the "
             "supersonic subcases in separate runs"}));
    if (regime == FlowRegime::Supersonic)
        return ConstantPressurePanels::normalwashFactors(boxes, mach, symmetryXz, symmetryXy, budget);
    return DoubletLatticeSteady::normalwashFactors(boxes, mach, symmetryXz, symmetryXy, budget);
}

} // namespace oos::aero
