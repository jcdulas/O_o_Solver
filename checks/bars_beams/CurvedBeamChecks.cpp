// The checks of the arc of the curved beam (elements/bars_beams/curvedBeam2/CurvedBeam2Arc): the arcs of the four
// geometry options, the flexibility of a quarter circle against Castigliano's closed forms in and out of its plane, the
// rigid motions of the stiffness, the forces of the ends of a cantilever and the stresses of Winkler and Bach.

#include "CheckRunner.hpp"
#include "oos/elements/bars_beams/curvedBeam2/CurvedBeam2Arc.hpp"

#include <array>
#include <cmath>
#include <numbers>
#include <string>

using oos::base::Vec3;
using oos::elements::CurvedBeamArc;
using oos::elements::CurvedBeamSection;

namespace
{

constexpr double PI = std::numbers::pi;
constexpr double RADIUS = 20.0;
constexpr double YOUNG = 70000.0;
constexpr double SHEAR = 26000.0;

CurvedBeamSection section()
{
    CurvedBeamSection s;
    s.area = 0.2;
    s.inertia1 = 0.02;
    s.inertia2 = 0.03;
    s.torsion = 0.04;
    s.youngModulus = YOUNG;
    s.shearModulus = SHEAR;
    s.neutralAxisOffset = s.inertia1 / (s.area * RADIUS);
    s.stressPoints = {0.5, 0.0, 0.0, 0.5, -0.5, 0.0, 0.0, -0.5};
    return s;
}

// The quarter circle of radius 20 about the origin from A = (0, 20, 0) to B = (20, 0, 0), as GEOM 3 gives it.
CurvedBeamArc quarterCircle()
{
    const auto resolved =
        oos::elements::curvedBeamArc({0.0, RADIUS, 0.0}, {RADIUS, 0.0, 0.0}, {1.0, 0.0, 0.0}, 3, RADIUS, std::nullopt);
    return *resolved.arc;
}

} // namespace

CHECK_CASE("curved beam: the four geometry options give the quarter circle about the origin")
{
    const Vec3 a{0.0, RADIUS, 0.0};
    const Vec3 b{RADIUS, 0.0, 0.0};
    // 1: the centre along v from A; 2: the tangent at A along v; 3: the radius; 4: the angle.
    const std::array<oos::elements::ArcResolution, 4> arcs{
        oos::elements::curvedBeamArc(a, b, {0.0, -1.0, 0.0}, 1, std::nullopt, std::nullopt),
        oos::elements::curvedBeamArc(a, b, {1.0, 0.0, 0.0}, 2, std::nullopt, std::nullopt),
        oos::elements::curvedBeamArc(a, b, {1.0, 1.0, 0.0}, 3, RADIUS, std::nullopt),
        oos::elements::curvedBeamArc(a, b, {1.0, 1.0, 0.0}, 4, std::nullopt, 90.0)};
    for (std::size_t k = 0; k < arcs.size(); ++k)
    {
        const std::string what = "GEOM " + std::to_string(k + 1);
        runner.expect(arcs[k].arc.has_value(), what + ": no arc");
        if (!arcs[k].arc)
            continue;
        runner.expectNear(arcs[k].arc->radius, RADIUS, 1e-12, what + ": the radius");
        runner.expectNear(arcs[k].arc->angle, PI / 2.0, 1e-12, what + ": the angle");
        runner.expectNear(oos::base::norm(arcs[k].arc->centre), 0.0, 1e-12, what + ": the centre");
    }
    // the longer way round: three quarters of a circle
    const auto longer = oos::elements::curvedBeamArc(a, b, {-1.0, -1.0, 0.0}, 4, std::nullopt, 270.0);
    runner.expectNear(longer.arc->angle, 1.5 * PI, 1e-12, "GEOM 4 of 270 degrees");
    runner.expect(oos::elements::curvedBeamArc(a, b, {1.0, -1.0, 0.0}, 3, RADIUS, std::nullopt).problem ==
                      oos::elements::ArcProblem::NoPlane,
                  "an orientation along the chord accepted");
    runner.expect(oos::elements::curvedBeamArc(a, b, {1.0, 1.0, 0.0}, 3, 1.0, std::nullopt).problem ==
                      oos::elements::ArcProblem::RadiusTooSmall,
                  "a radius below half the chord accepted");
}

CHECK_CASE("curved beam: the flexibility of a quarter circle is Castigliano's, in and out of its plane")
{
    const CurvedBeamArc arc = quarterCircle();
    CurvedBeamSection s = section();
    const auto flexibility = oos::elements::arcFlexibility(arc, s);
    // A force along x at B (radial there), no shear flexibility: with the strain energy of a curved bar,
    // M^2 / (2 E I1) + N^2 / (2 E A) - M N / (E A R) per unit length, and M = R sin, N = sin over the quarter circle,
    // (pi/4) R (R^2 / EI1 + 1 / EA - 2 / EA); the end turns by R^2 / EI1 - 1 / EA.
    const double inPlane = PI / 4.0 * RADIUS * (RADIUS * RADIUS / (YOUNG * s.inertia1) - 1.0 / (YOUNG * s.area));
    runner.expectNear(flexibility(0, 0) / inPlane, 1.0, 1e-12, "the radial deflection under a radial force");
    const double turn = RADIUS * RADIUS / (YOUNG * s.inertia1) - 1.0 / (YOUNG * s.area);
    runner.expectNear(std::abs(flexibility(5, 0)) / turn, 1.0, 1e-12, "the rotation of the end under a radial force");
    // A force along z at B: R^3 (pi / (4 E I2) + (3 pi / 4 - 2) / (G J)).
    const double outOfPlane =
        RADIUS * RADIUS * RADIUS * (PI / (4.0 * YOUNG * s.inertia2) + (0.75 * PI - 2.0) / (SHEAR * s.torsion));
    runner.expectNear(flexibility(2, 2) / outOfPlane, 1.0, 1e-12, "the normal deflection under a normal force");
    // The shear flexibility adds (pi/4) R / (K G A) under the radial force.
    s.shearFactor1 = 0.8;
    const auto withShear = oos::elements::arcFlexibility(arc, s);
    runner.expectNear((withShear(0, 0) - flexibility(0, 0)) / (PI / 4.0 * RADIUS / (0.8 * SHEAR * s.area)), 1.0, 1e-12,
                      "the shear flexibility");
}

CHECK_CASE("curved beam: the rigid motions of the arc carry no force")
{
    const CurvedBeamArc arc = quarterCircle();
    const auto k = oos::elements::arcStiffness(arc, section());
    double scale = 0.0;
    for (const double value : k.values)
        scale = std::fmax(scale, std::fabs(value));
    // three translations and three rotations about the origin of every point of the arc
    for (std::size_t mode = 0; mode < 6; ++mode)
    {
        std::array<double, 12> d{};
        for (std::size_t end = 0; end < 2; ++end)
        {
            const Vec3 p = end == 0 ? arc.positionA : arc.positionB;
            Vec3 u{0.0, 0.0, 0.0};
            Vec3 theta{0.0, 0.0, 0.0};
            if (mode < 3)
                u[mode] = 1.0;
            else
            {
                theta[mode - 3] = 1.0;
                u = oos::base::cross(theta, p);
            }
            for (std::size_t c = 0; c < 3; ++c)
            {
                d[6 * end + c] = u[c];
                d[6 * end + 3 + c] = theta[c];
            }
        }
        double largest = 0.0;
        for (std::size_t r = 0; r < 12; ++r)
        {
            double f = 0.0;
            for (std::size_t c = 0; c < 12; ++c)
                f += k(r, c) * d[c];
            largest = std::fmax(largest, std::fabs(f));
        }
        runner.expect(largest <= 1e-9 * scale * RADIUS, "a rigid motion has forces: mode " + std::to_string(mode));
    }
}

CHECK_CASE("curved beam: the forces of the ends of a cantilever and the stresses of Winkler and Bach")
{
    const CurvedBeamArc arc = quarterCircle();
    const CurvedBeamSection s = section();
    // 100 along x at B: at A an axial force of 100 and a moment of 100 R in the plane; at B a radial shear of 100.
    const std::array<double, 6> load{100.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const auto atA = oos::elements::arcSectionForces(arc, load, 0.0);
    const auto atB = oos::elements::arcSectionForces(arc, load, arc.angle);
    runner.expectNear(atA.axial, 100.0, 1e-12, "the axial force at A");
    runner.expectNear(atA.moment1, 100.0 * RADIUS, 1e-12, "the moment at A");
    runner.expectNear(atB.shear1, 100.0, 1e-12, "the radial shear at B");
    runner.expectNear(atB.moment1, 0.0, 1e-9, "the moment at B");
    const auto stresses = oos::elements::arcPointStresses(arc, s, atA);
    const double e = s.neutralAxisOffset;
    const double m = atA.moment1;
    runner.expectNear(stresses[0], 100.0 / s.area - m * (0.5 + e) / (s.area * e * (RADIUS + 0.5)), 1e-9,
                      "the stress outside (C)");
    runner.expectNear(stresses[2], 100.0 / s.area - m * (-0.5 + e) / (s.area * e * (RADIUS - 0.5)), 1e-9,
                      "the stress inside (E)");
    runner.expectNear(stresses[1], 100.0 / s.area, 1e-12, "the stress on the centroidal line (D)");
    // an out-of-plane moment bends D and F: -M2 z / I2
    oos::elements::ArcSectionForces twisted;
    twisted.moment2 = 6.0;
    const auto bent = oos::elements::arcPointStresses(arc, s, twisted);
    runner.expectNear(bent[1], -6.0 * 0.5 / s.inertia2, 1e-12, "the stress of D under M2");
    runner.expectNear(bent[3], 6.0 * 0.5 / s.inertia2, 1e-12, "the stress of F under M2");
}
