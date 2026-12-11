#include "oos/aero/supersonic/ConstantPressurePanels.hpp"

#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/dlm/DoubletLatticeSteady.hpp"
#include "oos/aero/supersonic/SupersonicBodies.hpp"
#include "oos/aero/supersonic/SupersonicLineDoublets.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <map>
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

// The potential, times 2π/γ0, of the layer of doublets behind the piece of the edge from `lo` to `hi`, for a point off
// the plane of the panel: N·[(t² − B²)·I0 + 2t·X'·I2] + (X'² − t²·N²)·N·I1, with N·I1 = Im(K) (class comment).
double sheetPotential(const EdgeSight& edge, EdgePlace lo, EdgePlace hi)
{
    const double t = edge.slope;
    const double i0 = inverseRIntegral(edge, lo, hi);
    // An unswept edge: N·I1 = ∫ N ds0 / ((s0² + N²)·R) = [atan(s0·X / (N·R)) / X], s0 = S − u, without the complex
    // logarithm (X' = X there).
    if (t == 0.0)
    {
        const auto angleAt = [&](EdgePlace place)
        { return std::atan2((edge.s - place.u) * edge.x, std::abs(edge.n) * place.r); };
        const double nI1 = std::copysign(1.0, edge.n) * (angleAt(lo) - angleAt(hi)) / edge.x;
        return -edge.betaSquared * edge.n * i0 + edge.x * edge.x * nI1;
    }
    const std::complex<double> k = offPlaneIntegral(edge, lo, hi);
    return edge.n * ((t * t - edge.betaSquared) * i0 + 2.0 * t * edge.xLine * k.real()) +
           (edge.xLine * edge.xLine - t * t * edge.n * edge.n) * k.imag();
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

base::Vec3 acrossFlow(base::Vec3 v)
{
    return {0.0, v.y(), v.z()};
}

// The panel of a box, and the sense of its pressure along the normal x × s of that panel: that of the box, or its
// opposite.
PressurePanel panelOf(const AeroBox& box)
{
    return {box.leadingStart, box.trailingStart, box.leadingEnd, box.trailingEnd};
}

double senseOf(const AeroBox& box)
{
    const base::Vec3 frameNormal = base::cross(FLOW, acrossFlow(box.leadingEnd - box.leadingStart));
    return base::dot(frameNormal, box.normal) < 0.0 ? -1.0 : 1.0;
}

// A panel mirrored in the xz plane, in the xy plane or in both. One mirror turns the sense of x × s over: the two
// sides are then exchanged, so that the normal of the mirrored panel is the mirror of the normal.
PressurePanel mirroredPanel(const PressurePanel& panel, bool inXz, bool inXy)
{
    const auto mirrored = [&](base::Vec3 v)
    { return base::Vec3{v.x(), inXz ? -v.y() : v.y(), inXy ? -v.z() : v.z()}; };
    if (inXz != inXy)
        return {mirrored(panel.leadingEnd), mirrored(panel.trailingEnd), mirrored(panel.leadingStart),
                mirrored(panel.trailingStart)};
    return {mirrored(panel.leadingStart), mirrored(panel.trailingStart), mirrored(panel.leadingEnd),
            mirrored(panel.trailingEnd)};
}

// A panel that acts at a point with the factor its pressure has: the panel of a box, one of its images in the tube of
// a body, or the mirror of one of these in a plane of symmetry.
struct ActingPanel
{
    PressurePanel panel;
    double factor = 1.0;
};

// What acts for a unit pressure of a box: its panel and its images in the tubes of the bodies of its group (panels
// and, in the tubes that are not circles, lines of doublets: SupersonicBodies), with the mirrors of all of them in
// the planes of symmetry: s·Δcp on the mirrored normal in each plane, sXZ·sXY·Δcp in both.
struct ActingBox
{
    std::vector<ActingPanel> panels; // the panel and its images, times four at most
    std::vector<ImageLine> lines;    // the lines of its images, times two at most
};

ActingBox actingOf(const AeroBoxes& boxes, std::size_t box, std::int32_t symmetryXz, std::int32_t symmetryXy)
{
    ActingBox acting;
    acting.panels.push_back({panelOf(boxes[box]), senseOf(boxes[box])});
    if (boxes.hasBodies())
    {
        SupersonicImages images = SupersonicBodies::imagesOf(boxes, box, {symmetryXz, symmetryXy});
        for (const ImagePanel& image : images.panels)
            acting.panels.push_back({image.panel, image.factor});
        acting.lines = std::move(images.lines);
    }
    const std::size_t panelCount = acting.panels.size();
    const auto addMirrors = [&](bool inXz, bool inXy, double factor)
    {
        for (std::size_t p = 0; p < panelCount; ++p)
            acting.panels.push_back(
                {mirroredPanel(acting.panels[p].panel, inXz, inXy), factor * acting.panels[p].factor});
    };
    if (symmetryXz != 0)
        addMirrors(true, false, static_cast<double>(symmetryXz));
    if (symmetryXy != 0)
        addMirrors(false, true, static_cast<double>(symmetryXy));
    if (symmetryXz != 0 && symmetryXy != 0)
        addMirrors(true, true, static_cast<double>(symmetryXz * symmetryXy));
    // The mirrors of a line of doublets: the line and the axis of its doublets mirrored, times the factor of the mirror
    // (DoubletLatticeSteady).
    const std::size_t lineCount = acting.lines.size();
    for (const PlaneMirror& mirror : planeMirrorsOf({symmetryXz, symmetryXy}))
        for (std::size_t l = 0; l < lineCount; ++l)
        {
            ImageLine copy = acting.lines[l];
            const base::Vec3 place = mirror.of(base::Vec3{0.0, copy.y, copy.z});
            const base::Vec3 doublet = mirror.factor * mirror.of(base::Vec3{0.0, copy.alongY, copy.alongZ});
            copy.y = place.y();
            copy.z = place.z();
            copy.alongY = doublet.y();
            copy.alongZ = doublet.z();
            acting.lines.push_back(copy);
        }
    return acting;
}

// The velocity over U at `point` of what acts for a unit pressure of a box.
base::Vec3 velocityOf(const ActingBox& acting, base::Vec3 point, double beta)
{
    base::Vec3 velocity;
    for (const ActingPanel& panel : acting.panels)
        velocity = velocity + panel.factor * ConstantPressurePanels::panelVelocity(panel.panel, point, beta);
    for (const ImageLine& line : acting.lines)
        velocity = velocity + SupersonicLineDoublets::lineVelocity(line.rise, line.y, line.z, line.alongY,
                                                                   line.alongZ, point, beta);
    return velocity;
}

// An edge of a panel that acts, in the frame of its panel (s across the stream from its start to its end): the
// regions behind the shared edges of neighbouring panels are read once (potentialSums).
struct SharedEdge
{
    base::Vec3 start;
    base::Vec3 end;
    base::Vec3 s;
    double length = 0.0;
};

// The order of the edges, coordinate by coordinate: two edges with the same corners and frame are the same edge.
struct EdgeOrder
{
    bool operator()(const SharedEdge& a, const SharedEdge& b) const
    {
        const std::array<double, 10> left{a.start.x(), a.start.y(), a.start.z(), a.end.x(), a.end.y(),
                                          a.end.z(),   a.s.x(),     a.s.y(),     a.s.z(),   a.length};
        const std::array<double, 10> right{b.start.x(), b.start.y(), b.start.z(), b.end.x(), b.end.y(),
                                           b.end.z(),   b.s.x(),     b.s.y(),     b.s.z(),   b.length};
        return left < right;
    }
};

// A panel that acts for a unit pressure of the box `box`: its two edges among the shared ones, and its factor.
struct PanelOfBox
{
    std::size_t box = 0;
    std::size_t leading = 0;
    std::size_t trailing = 0;
    double factor = 1.0;
};

// Throws std::invalid_argument for a Mach number not above 1, a key outside {−1, 0, 1} or boxes laid out for the
// subsonic flow (normalwashFactors).
void requireSupersonic(const AeroBoxes& boxes, double mach, std::int32_t symmetryXz, std::int32_t symmetryXy)
{
    if (!(mach > 1.0))
        throw std::invalid_argument(base::concatenate(
            {"ConstantPressurePanels: expected a supersonic Mach number (above 1), found ", std::to_string(mach)}));
    for (const std::int32_t key : {symmetryXz, symmetryXy})
        if (key < -1 || key > 1)
            throw std::invalid_argument(base::concatenate(
                {"ConstantPressurePanels: expected symmetry keys of -1, 0 or 1, found ", std::to_string(key)}));
    if (boxes.regime() != FlowRegime::Supersonic)
        throw std::invalid_argument("ConstantPressurePanels: expected boxes laid out for the supersonic flow "
                                    "(FlowRegime::Supersonic)");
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

base::Vec3 ConstantPressurePanels::panelVelocity(const PressurePanel& panel, base::Vec3 point, double beta)
{
    // The frame of the panel: s across the stream from one side to the other, n = x × s.
    const base::Vec3 span = acrossFlow(panel.leadingEnd - panel.leadingStart);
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
    const RegionVelocity leading = regionBehind(panel.leadingStart, panel.leadingEnd);
    const RegionVelocity trailing = regionBehind(panel.trailingStart, panel.trailingEnd);
    // γ0 / 2π = Δcp / 4π over U.
    return (1.0 / FOUR_PI) *
           ((leading.alongSpan - trailing.alongSpan) * s + (leading.alongNormal - trailing.alongNormal) * n);
}

base::Vec3 ConstantPressurePanels::panelVelocity(const AeroBox& box, base::Vec3 point, double beta)
{
    // The pressure of the box is along its own normal, which is the normal of its panel or its opposite.
    return senseOf(box) * panelVelocity(panelOf(box), point, beta);
}

double ConstantPressurePanels::regionPotential(double x, double s, double n, double slope, double length, double beta)
{
    const EdgeSight edge = sightOf(x, s, n, slope, length, beta);
    // In the plane of the panel: the mean of the two sides of the layer.
    if (edge.n == 0.0)
        return 0.0;
    double potential = 0.0;
    const EdgePieces pieces = piecesOf(edge);
    for (std::size_t p = 0; p + 1 < pieces.count; ++p)
    {
        const EdgePlace lo = pieces.ends[p];
        const EdgePlace hi = pieces.ends[p + 1];
        const double middle = 0.5 * (lo.u + hi.u);
        if (!(hi.u > lo.u) || edge.x - slope * middle <= 0.0 || edge.squaredR(middle) <= 0.0)
            continue;
        potential += sheetPotential(edge, lo, hi);
    }
    return potential;
}

double ConstantPressurePanels::panelPotential(const PressurePanel& panel, base::Vec3 point, double beta)
{
    const base::Vec3 span = acrossFlow(panel.leadingEnd - panel.leadingStart);
    const double length = base::norm(span);
    if (!(length > 0.0))
        return 0.0;
    const base::Vec3 s = span / length;
    const base::Vec3 n = base::cross(FLOW, s);
    const auto regionBehind = [&](base::Vec3 start, base::Vec3 end)
    {
        const base::Vec3 offset = point - start;
        return regionPotential(offset.x(), base::dot(offset, s), base::dot(offset, n), (end.x() - start.x()) / length,
                               length, beta);
    };
    // γ0 / 2π = Δcp / 4π over U.
    return (regionBehind(panel.leadingStart, panel.leadingEnd) - regionBehind(panel.trailingStart, panel.trailingEnd)) /
           FOUR_PI;
}

linalg::DenseMatrix ConstantPressurePanels::potentialSums(const AeroBoxes& boxes,
                                                          std::span<const PotentialSample> samples,
                                                          std::size_t sumCount, double mach, std::int32_t symmetryXz,
                                                          std::int32_t symmetryXy, base::MemoryBudget& budget)
{
    requireSupersonic(boxes, mach, symmetryXz, symmetryXy);
    const double beta = std::sqrt(mach * mach - 1.0);
    const std::size_t lifting = boxes.liftingCount();
    // The edges of the panels that act, each once: the trailing edge of a box is the leading edge of the box behind
    // it, and so are those of their images and of their mirrors.
    std::vector<SharedEdge> edges;                    // bounded by twice the panels that act
    std::map<SharedEdge, std::size_t, EdgeOrder> placeOf; // the same
    const auto edgeOf = [&](base::Vec3 start, base::Vec3 end, base::Vec3 s, double length)
    {
        const SharedEdge edge{start, end, s, length};
        const auto [found, isNew] = placeOf.emplace(edge, edges.size());
        if (isNew)
            edges.push_back(edge);
        return found->second;
    };
    std::vector<PanelOfBox> panels; // bounded by the panels that act
    std::vector<std::pair<std::size_t, ImageLine>> lines; // bounded by the lines that act, with their box
    for (std::size_t j = 0; j < lifting; ++j)
    {
        const ActingBox acting = actingOf(boxes, j, symmetryXz, symmetryXy);
        for (const ActingPanel& panel : acting.panels)
        {
            const base::Vec3 span = acrossFlow(panel.panel.leadingEnd - panel.panel.leadingStart);
            const double length = base::norm(span);
            if (!(length > 0.0))
                continue;
            const base::Vec3 s = span / length;
            panels.push_back({j, edgeOf(panel.panel.leadingStart, panel.panel.leadingEnd, s, length),
                              edgeOf(panel.panel.trailingStart, panel.panel.trailingEnd, s, length), panel.factor});
        }
        for (const ImageLine& line : acting.lines)
            lines.emplace_back(j, line);
    }
    linalg::DenseMatrix sums(budget, sumCount, lifting, "potential sums of the boxes");
    std::vector<double> potentials(edges.size(), 0.0); // of each edge at a sample, bounded as the edges
    for (const PotentialSample& sample : samples)
    {
        if (sample.weight == 0.0)
            continue;
        for (std::size_t e = 0; e < edges.size(); ++e)
        {
            const SharedEdge& edge = edges[e];
            const base::Vec3 offset = sample.point - edge.start;
            const base::Vec3 n = base::cross(FLOW, edge.s);
            potentials[e] = regionPotential(offset.x(), base::dot(offset, edge.s), base::dot(offset, n),
                                            (edge.end.x() - edge.start.x()) / edge.length, edge.length, beta);
        }
        // γ0 / 2π = Δcp / 4π over U.
        for (const PanelOfBox& panel : panels)
            if (boxes[panel.box].groupId == sample.groupId)
                sums(sample.sum, panel.box) +=
                    sample.weight * panel.factor * (potentials[panel.leading] - potentials[panel.trailing]) / FOUR_PI;
        for (const auto& [box, line] : lines)
            if (boxes[box].groupId == sample.groupId)
                sums(sample.sum, box) += sample.weight * SupersonicLineDoublets::linePotential(
                                                             line.rise, line.y, line.z, line.alongY, line.alongZ,
                                                             sample.point, beta);
    }
    return sums;
}

linalg::DenseMatrix ConstantPressurePanels::normalwashFactors(const AeroBoxes& boxes, double mach,
                                                              std::int32_t symmetryXz, std::int32_t symmetryXy,
                                                              base::MemoryBudget& budget)
{
    requireSupersonic(boxes, mach, symmetryXz, symmetryXy);
    const double beta = std::sqrt(mach * mach - 1.0);
    // The lifting boxes, then the slender degrees of freedom of the bodies, then their interference elements
    // (AeroBoxes). Boxes and bodies of different interference groups do not act on each other.
    const std::size_t lifting = boxes.liftingCount();
    const std::size_t firstTube = boxes.firstInterferenceBox();
    const std::size_t n = boxes.size();
    linalg::DenseMatrix d(budget, n, n, "constant-pressure panel normalwash factors");
    // The points of the equations of the interference elements (none without bodies).
    std::vector<std::vector<TubePoint>> tubePoints;
    if (boxes.hasBodies())
        tubePoints = SupersonicBodies::tubePoints(boxes);
    for (std::size_t j = 0; j < lifting; ++j)
    {
        const ActingBox acting = actingOf(boxes, j, symmetryXz, symmetryXy);
        for (std::size_t i = 0; i < lifting; ++i)
        {
            const AeroBox& receiver = boxes[i];
            if (receiver.groupId == boxes[j].groupId)
                d(i, j) = base::dot(receiver.normal, velocityOf(acting, receiver.controlPoint, beta));
        }
        // The equation of an interference element: minus the mean crossflow through its tube (SupersonicBodies).
        for (std::size_t t = 0; t < tubePoints.size(); ++t)
        {
            if (boxes[firstTube + t].groupId != boxes[j].groupId)
                continue;
            double mean = 0.0;
            for (const TubePoint& point : tubePoints[t])
                mean += point.weight * base::dot(point.normal, velocityOf(acting, point.point, beta));
            d(firstTube + t, j) = -mean;
        }
    }
    if (boxes.hasBodies())
        SupersonicBodies::fillBodyTerms(boxes, tubePoints, beta, {symmetryXz, symmetryXy}, d, budget);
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
             ": the two methods place the control points of the boxes differently; lay the boxes out for the "
             "regime of the Mach number"}));
    if (regime == FlowRegime::Supersonic)
        return ConstantPressurePanels::normalwashFactors(boxes, mach, symmetryXz, symmetryXy, budget);
    return DoubletLatticeSteady::normalwashFactors(boxes, mach, symmetryXz, symmetryXy, budget);
}

} // namespace oos::aero
