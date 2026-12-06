// The checks of the supersonic panels of constant pressure (aero::ConstantPressurePanels): the closed forms of the
// region behind an edge against a quadrature of the integrals they come from, the plane wave behind a swept supersonic
// edge, the principal value on a side two panels share, and the normalwash factors of an endless unswept panel
// (Ackeret) and of a panel with its image.

#include "CheckRunner.hpp"
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/supersonic/ConstantPressurePanels.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <span>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using oos::aero::AeroBox;
using oos::aero::AeroBoxes;
using oos::aero::ConstantPressurePanels;
using oos::aero::FlowRegime;
using oos::base::Vec3;
using RegionVelocity = oos::aero::ConstantPressurePanels::RegionVelocity;

namespace
{

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 24;
constexpr double PI = std::numbers::pi;

// A small number written with its exponent.
std::string scientific(double value)
{
    std::ostringstream text;
    text << std::scientific << value;
    return text.str();
}

// The velocity of the region behind an edge by the midpoint rule on the integrals along the edge (the class comment
// of ConstantPressurePanels), for a point off the plane:
//     v_n = −∫ [B²·r² − t·s0·x0] / (r²·R) du,    v_s = −∫ t·N·x0 / (r²·R) du,
// over the pieces of the edge inside the forecone, with u = middle + half·sin θ on each piece (R is a square root of
// the distance to an end where the cone leaves the edge: the change of variable removes it), then the vortices of the
// two sides.
RegionVelocity byQuadrature(double x, double s, double n, double t, double length, double beta)
{
    constexpr int STEPS = 20000;
    const double b2 = beta * beta;
    const double a = t * t - b2;
    const double b = -(t * x - b2 * s);
    const double c = x * x - b2 * (s * s + n * n);
    const auto squaredR = [&](double u) { return (a * u + 2.0 * b) * u + c; };
    std::vector<double> ends{0.0, length};
    const double discriminant = b * b - a * c;
    if (discriminant > 0.0 && a != 0.0)
        for (const double sign : {-1.0, 1.0})
            ends.push_back((-b + sign * std::sqrt(discriminant)) / a);
    if (a == 0.0 && b != 0.0)
        ends.push_back(-c / (2.0 * b));
    std::sort(ends.begin(), ends.end());
    RegionVelocity velocity;
    for (std::size_t p = 0; p + 1 < ends.size(); ++p)
    {
        const double lo = ends[p];
        const double hi = ends[p + 1];
        const double middle = 0.5 * (lo + hi);
        const double half = 0.5 * (hi - lo);
        if (lo < 0.0 || hi > length || half <= 0.0 || x - t * middle <= 0.0 || squaredR(middle) <= 0.0)
            continue;
        for (int k = 0; k < STEPS; ++k)
        {
            const double theta = -0.5 * PI + PI * (k + 0.5) / STEPS;
            const double u = middle + half * std::sin(theta);
            const double x0 = x - t * u;
            const double s0 = s - u;
            const double r2 = s0 * s0 + n * n;
            const double weight = half * std::cos(theta) * (PI / STEPS) / (r2 * std::sqrt(squaredR(u)));
            velocity.alongNormal -= (b2 * r2 - t * s0 * x0) * weight;
            velocity.alongSpan -= t * n * x0 * weight;
        }
    }
    const auto addSide = [&](double xc, double sc, double sign)
    {
        const double r2 = sc * sc + n * n;
        const double h2 = xc * xc - b2 * r2;
        if (xc <= 0.0 || h2 <= 0.0)
            return;
        velocity.alongSpan += sign * (-std::sqrt(h2) * n / r2);
        velocity.alongNormal += sign * (std::sqrt(h2) * sc / r2);
    };
    addSide(x - t * length, s - length, 1.0);
    addSide(x, s, -1.0);
    return velocity;
}

// A fixed sequence of numbers in [0, 1[ (a linear congruential generator, Numerical Recipes' constants).
struct Sequence
{
    std::uint32_t state = 12345u;
    double next()
    {
        state = 1664525u * state + 1013904223u;
        return static_cast<double>(state) / 4294967296.0;
    }
};

// A flat panel in the plane z = `height`, between the spans y1 and y2, whose leading edge is at x = sweep·y and whose
// chord is `chord`, with the normal +z and its control point at 95 % of the chord at mid span.
AeroBox panelOf(double y1, double y2, double sweep, double chord, double height = 0.0)
{
    AeroBox box;
    box.id = 1;
    box.leadingStart = {sweep * y1, y1, height};
    box.leadingEnd = {sweep * y2, y2, height};
    box.trailingStart = {sweep * y1 + chord, y1, height};
    box.trailingEnd = {sweep * y2 + chord, y2, height};
    box.normal = {0.0, 0.0, 1.0};
    box.center = 0.25 * (box.leadingStart + box.leadingEnd + box.trailingStart + box.trailingEnd);
    box.controlPoint = box.center + Vec3{0.45 * chord, 0.0, 0.0};
    box.forcePoint = box.center;
    box.area = chord * (y2 - y1);
    box.chord = chord;
    return box;
}

} // namespace

CHECK_CASE("constant-pressure panels: the closed forms of the region behind an edge are the integrals along the edge")
{
    constexpr double LENGTH = 1.0;
    constexpr double BETA = 1.2;
    Sequence sequence;
    // A supersonic edge, a sonic one, a subsonic one, an unswept one and one swept forward.
    for (const double slope : {0.5, 1.2, 2.5, 0.0, -0.8})
    {
        double largestError = 0.0;
        double largestValue = 0.0;
        int reached = 0;
        for (int k = 0; k < 60; ++k)
        {
            const double x = -1.0 + 6.0 * sequence.next();
            const double s = -1.5 + 4.0 * sequence.next();
            const double n = (sequence.next() < 0.5 ? -1.0 : 1.0) * (0.1 + 1.5 * sequence.next());
            const RegionVelocity closed = ConstantPressurePanels::regionVelocity(x, s, n, slope, LENGTH, BETA);
            const RegionVelocity summed = byQuadrature(x, s, n, slope, LENGTH, BETA);
            largestError = std::max({largestError, std::abs(closed.alongNormal - summed.alongNormal),
                                     std::abs(closed.alongSpan - summed.alongSpan)});
            largestValue = std::max({largestValue, std::abs(summed.alongNormal), std::abs(summed.alongSpan)});
            reached += (summed.alongNormal != 0.0 || summed.alongSpan != 0.0) ? 1 : 0;
        }
        const std::string edge = "slope " + std::to_string(slope);
        runner.expect(reached >= 10, edge + ": the points reached by the region: " + std::to_string(reached));
        runner.expect(largestError < 1.0e-6 * largestValue,
                      edge + ": closed form against quadrature, error " + scientific(largestError / largestValue));
    }
    // A point that comes to the plane of the panel tends to the value in the plane.
    for (const double slope : {0.5, 2.5})
    {
        const RegionVelocity inPlane = ConstantPressurePanels::regionVelocity(2.3, 0.4, 0.0, slope, LENGTH, BETA);
        const RegionVelocity near = ConstantPressurePanels::regionVelocity(2.3, 0.4, 1.0e-6, slope, LENGTH, BETA);
        runner.expectNear(near.alongNormal, inPlane.alongNormal, 1.0e-4, "continuity to the plane, along the normal");
    }
}

CHECK_CASE("constant-pressure panels: behind a swept supersonic edge the flow is the plane wave of the swept wing")
{
    // A long edge of slope t < B, seen from points whose forecone meets it far from its ends: behind the Mach wave of
    // the edge the velocity is that of the endless swept wing, v_n = −π·√(B² − t²) and v_s = ∓π·t above and below
    // (times γ0 / 2π: w / U = −√(B² − t²)·Δcp / 4), and ahead of the wave there is none.
    constexpr double LENGTH = 2000.0;
    constexpr double BETA = 1.5;
    constexpr double SLOPE = 0.6;
    const double wave = std::sqrt(BETA * BETA - SLOPE * SLOPE);
    const auto at = [&](double behindEdge, double n)
    {
        // The point at the middle of the edge, `behindEdge` downstream of it.
        return ConstantPressurePanels::regionVelocity(SLOPE * 0.5 * LENGTH + behindEdge, 0.5 * LENGTH, n, SLOPE,
                                                      LENGTH, BETA);
    };
    const RegionVelocity inPlane = at(3.0, 0.0);
    runner.expectNear(inPlane.alongNormal, -PI * wave, 1.0e-12, "in the plane behind the edge");
    const RegionVelocity above = at(3.0, 1.0);
    runner.expectNear(above.alongNormal, -PI * wave, 1.0e-10, "above the sheet, along the normal");
    runner.expectNear(above.alongSpan, -PI * SLOPE, 1.0e-10, "above the sheet, along the span");
    const RegionVelocity below = at(3.0, -1.0);
    runner.expectNear(below.alongNormal, -PI * wave, 1.0e-10, "below the sheet, along the normal");
    runner.expectNear(below.alongSpan, PI * SLOPE, 1.0e-10, "below the sheet, along the span");
    // The wave from the edge passes the height n at n·√(B² − t²) behind the edge.
    const RegionVelocity ahead = at(0.9 * wave, 1.0);
    runner.expect(ahead.alongNormal == 0.0 && ahead.alongSpan == 0.0, "nothing ahead of the Mach wave of the edge");
}

CHECK_CASE("constant-pressure panels: two panels that share a side are the one panel they make")
{
    constexpr double BETA = 1.0;
    constexpr double SWEEP = 1.7; // a subsonic leading edge
    constexpr double CHORD = 0.8;
    const AeroBox whole = panelOf(0.0, 2.0, SWEEP, CHORD);
    const AeroBox inner = panelOf(0.0, 0.75, SWEEP, CHORD);
    const AeroBox outer = panelOf(0.75, 2.0, SWEEP, CHORD);
    // Points off the plane, in the plane away from the shared side, and in the plane on the line of the shared side
    // (y = 0.75) behind the panels, where each of the two has a vortex and takes the principal value.
    const std::array<Vec3, 4> points{Vec3{4.0, 0.6, 0.5}, Vec3{3.5, 1.1, 0.0}, Vec3{3.0, 0.75, 0.0},
                                     Vec3{1.6, 0.75, 0.0}};
    for (const Vec3 point : points)
    {
        const Vec3 ofWhole = ConstantPressurePanels::panelVelocity(whole, point, BETA);
        const Vec3 ofParts = ConstantPressurePanels::panelVelocity(inner, point, BETA) +
                             ConstantPressurePanels::panelVelocity(outer, point, BETA);
        runner.expect(oos::base::norm(ofWhole) > 1.0e-3, "the point is reached by the panel");
        runner.expect(oos::base::norm(ofWhole - ofParts) < 1.0e-10 * oos::base::norm(ofWhole),
                      "the two parts give the whole at y = " + std::to_string(point.y()) + ", z = " +
                          std::to_string(point.z()) + ": " +
                          scientific(oos::base::norm(ofWhole - ofParts) / oos::base::norm(ofWhole)));
    }
    // The corners given from the other side: the same panel.
    AeroBox turned = whole;
    std::swap(turned.leadingStart, turned.leadingEnd);
    std::swap(turned.trailingStart, turned.trailingEnd);
    const Vec3 point{4.0, 0.6, 0.5};
    runner.expect(oos::base::norm(ConstantPressurePanels::panelVelocity(turned, point, BETA) -
                                  ConstantPressurePanels::panelVelocity(whole, point, BETA)) < 1.0e-12,
                  "a panel read from its other side gives the same velocity");
}

CHECK_CASE("constant-pressure panels: an endless unswept panel gives the pressure of Ackeret, an image its share")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    constexpr double MACH = 2.0;
    const double beta = std::sqrt(MACH * MACH - 1.0);
    // One panel so wide that its sides are outside the forecone of its control point: w / U = −(B / 4)·Δcp.
    const std::array<AeroBox, 1> wide{panelOf(-500.0, 500.0, 0.0, 1.0)};
    const AeroBoxes wideBoxes(wide, budget, FlowRegime::Supersonic);
    const oos::linalg::DenseMatrix d = ConstantPressurePanels::normalwashFactors(wideBoxes, MACH, 0, 0, budget);
    runner.expectNear(d(0, 0), -0.25 * beta, 1.0e-13, "the normalwash factor of a two-dimensional panel");

    // A half wing with the symmetry key +1 is the wing with its other half carrying the same pressure, and with the
    // key −1 the opposite pressure.
    const std::array<AeroBox, 2> both{panelOf(0.0, 1.0, 0.4, 1.5), panelOf(-1.0, 0.0, -0.4, 1.5)};
    const AeroBoxes bothBoxes(both, budget, FlowRegime::Supersonic);
    const oos::linalg::DenseMatrix whole = ConstantPressurePanels::normalwashFactors(bothBoxes, MACH, 0, 0, budget);
    const AeroBoxes halfBoxes(std::span<const AeroBox>(both.data(), 1), budget, FlowRegime::Supersonic);
    const oos::linalg::DenseMatrix even = ConstantPressurePanels::normalwashFactors(halfBoxes, MACH, 1, 0, budget);
    const oos::linalg::DenseMatrix odd = ConstantPressurePanels::normalwashFactors(halfBoxes, MACH, -1, 0, budget);
    runner.expect(std::abs(whole(0, 1)) > 1.0e-3, "the other half reaches the control point");
    runner.expectNear(even(0, 0), whole(0, 0) + whole(0, 1), 1.0e-14, "symmetric image");
    runner.expectNear(odd(0, 0), whole(0, 0) - whole(0, 1), 1.0e-14, "antisymmetric image");

    // The lattice of a regime does not take the Mach numbers of the other, and Mach 1 has no method.
    const auto isRefused = [&](const AeroBoxes& boxes, double mach)
    {
        try
        {
            (void)oos::aero::steadyNormalwashFactors(boxes, mach, 0, 0, budget);
        }
        catch (const oos::base::SolverError&)
        {
            return true;
        }
        return false;
    };
    runner.expect(isRefused(wideBoxes, 0.8), "supersonic boxes at a subsonic Mach number are refused");
    runner.expect(isRefused(wideBoxes, 1.0), "Mach 1 is refused");
    const AeroBoxes subsonicBoxes(wide, budget);
    runner.expect(isRefused(subsonicBoxes, 1.3), "subsonic boxes at a supersonic Mach number are refused");
    runner.expect(!isRefused(wideBoxes, 1.3), "supersonic boxes at a supersonic Mach number are taken");
}
