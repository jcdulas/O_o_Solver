#pragma once

#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/PlaneMirrors.hpp"
#include "oos/base/math/Vec3.hpp"

#include <array>
#include <cstddef>
#include <span>

namespace oos::aero
{

// Lines of doublets along the stream in a supersonic flow: the doublets of the slender bodies above Mach 1 (their
// slender elements, and the lines of the images of the boxes in an elliptic tube; their interference elements are
// sheets of sources on the wall of the tube: InterferenceSheet).
// Bodies of revolution in a supersonic flow are lines of sources and of doublets on their axis since von Kármán and
// Moore ("Resistance of slender bodies moving with supersonic velocities", Trans. ASME 54, 1932) and Tsien
// ("Supersonic flow over an inclined body of revolution", J. Aeronaut. Sci. 5, 1938); Woodward (NASA CR-2228, 1973)
// joins them to the panels of constant pressure. The closed forms below are derived here.
//
// The potential. With B² = M² − 1 and R_h = √(x0² − B²·r²) (x0 downstream of a point of the line, r from the line
// across the stream), a line of sources of strength σ(ξ) has the potential −(1/2π)·∫ σ(ξ) dξ / R_h over its part
// inside the forecone, x0 ≥ B·r. Its derivative across the stream is a line of doublets: for a strength f(ξ) along
// the unit vector e, at the offset ρ = (y0, z0) from the line,
//     φ = (e·ρ) / (2π·r²)·∫ f'(ξ)·x0 / R_h dξ = (e·ρ) / (2π·r²)·∫ f''(ξ)·R_h dξ,
// which far behind any change of f is f·(e·ρ) / (2π·r²), the plane doublet of SlenderBodyTheory.
//
// Why a strength of degree 2. Where f jumps, the velocity is infinite all along the Mach cone of the jump as the
// power −3/2 of the distance to it; where f has a corner, as the power −1/2. A control point, or a point of a tube,
// near such a cone would read anything. With f and f' continuous and f'' constant between knots, a jump c of f'' at
// the knot ξ adds
//     φ = c·(e·ρ) / (2π·r²)·P(x − ξ, r),    P(x0, r) = ∫ R_h dx0 = (x0·R_h − B²·r²·acosh(x0 / (B·r))) / 2,
// inside the cone of the knot and nothing outside, with ∂P/∂r = −B²·r·acosh(x0 / (B·r)): the velocity
//     v = c / (2π·r²)·[e·P − ρ·(e·ρ)·(B²·acosh(x0 / (B·r)) + 2·P / r²)]
// is finite and continuous everywhere off the line. (The staircase of the subsonic elements, a strength constant
// along each one, is the case of the jumps of f.)
//
// The strength of the elements of a body (elementSpline). The element j of a body cut at the stations x_0 … x_n
// carries its strength μ_j as the B-spline of degree 2 on the knots x_{j−1}, x_j, x_{j+1}, x_{j+2}: the strength of
// the body is Σ μ_j·N_j(x), which is μ where μ is the same for all, follows a μ that grows evenly, and never
// oscillates between the μ_j (Schoenberg's spline, "On spline functions", 1967). One knot is added beyond each end of
// the body, at the length of its end element: the strength rises from nothing over the element before the nose and
// falls to nothing over the element behind the tail. The jumps of f'' at the four knots t_0 … t_3 are
// c_k = −2·(t_3 − t_0) / Π_{m≠k} (t_k − t_m), and the integral of N_j is (t_3 − t_0) / 3.
//
// The rise over a chord (riseOver): from 0 to 1 between two stations with f' continuous. It stands for the
// circulation of the trailing vortex of a side of a panel of constant pressure, which grows evenly along the chord
// of the side: a line between two arcs of parabola that round its two corners, each over an eighth of the chord and
// inside it, so that nothing acts ahead of the Mach cone of the start. With r the rounded length and c the chord,
// the jumps of f'' are +j at the start, −j at r behind it, −j at r ahead of the end and +j at the end,
// j = 1 / (r·(c − r)). The rise is within r·(c − r) / (2c²) of the even one: 0.055. A rise of two arcs that meet at
// the middle of the chord (r = c/2, within 0.125) was used first: beside a tube half as high as wide, with boxes as
// large as the radius of curvature of the section where the wing meets it (8 × 8 a wing), the lift of the wings
// moved by 5 % with the length of the interference elements (an eighth to a half of the half-width), and moves by
// 0.8 % with this one.
//
// Accuracy, measured against the linearised supersonic flow about a cylinder whose crossflow angle rises along it
// (the wave equation in the plane across the stream, marched along it, outside this repository): far behind the
// rise the velocity beside the cylinder agrees within 0.3 %; during the rise it is that of doublets on the axis, which
// reach a point at the distance r a length B·r behind the section, when the flow of the body leaves its surface and
// reaches it B·(r − a) behind: for a rise over 4 radii at Mach √2 the two differ by up to a tenth of the crossflow
// angle at a quarter of a radius from the surface, and by more for a faster rise. It is the approximation of the
// slender body theory, as below Mach 1.
//
// Thread-safety: stateless.
class SupersonicLineDoublets
{
public:
    // A knot of the strength of a line: downstream of the station x, its second derivative gains `jump`.
    struct Knot
    {
        double x = 0.0;
        double jump = 0.0;
    };
    using ElementSpline = std::array<Knot, 4>;
    using Rise = std::array<Knot, 4>;

    // The strength N_j of a unit strength of the element `element` of the elements between `stations` (two stations
    // at least, increasing).
    [[nodiscard]] static ElementSpline elementSpline(std::span<const double> stations, std::size_t element);
    // The rise from 0 at `start` to 1 at `end` and beyond (`end` behind `start`).
    [[nodiscard]] static Rise riseOver(double start, double end);
    // The strength of the knots at the station x.
    [[nodiscard]] static double strengthAt(std::span<const Knot> knots, double x);
    // The integral of the strength of an element along the stream.
    [[nodiscard]] static double integralOf(const ElementSpline& spline);

    // The velocity over U at `point` (aerodynamic frame; the component along the stream is not computed) of the line
    // along the stream through (y, z), whose strength per unit length over U is that of the knots, times `alongY`
    // along y and `alongZ` along z, with beta = √(M² − 1). Zero on the line itself.
    [[nodiscard]] static base::Vec3 lineVelocity(std::span<const Knot> knots, double y, double z, double alongY,
                                                 double alongZ, base::Vec3 point, double beta);
    // The same for the doublets, along z or y, of a section of `body` of half-width `halfWidth` (the lines of the
    // section of SlenderBodyTheory), whose strength along the stream is that of the knots, with the copies of the
    // lines in the mirrors of the body (SlenderBodyTheory::mirrorsOf); `withBodyItself` false leaves the lines out and
    // keeps their mirrors.
    [[nodiscard]] static base::Vec3 sectionVelocity(const AeroBody& body, double halfWidth, std::span<const Knot> knots,
                                                    bool isAlongY, base::Vec3 point, double beta, SymmetryKeys keys,
                                                    bool withBodyItself = true);

    // The potential over U (a length) at `point` of the line of lineVelocity: c·(e·ρ) / (2π·r²)·P for each knot.
    [[nodiscard]] static double linePotential(std::span<const Knot> knots, double y, double z, double alongY,
                                              double alongZ, base::Vec3 point, double beta);
    // The potential of the doublets of sectionVelocity, with the same mirrors.
    [[nodiscard]] static double sectionPotential(const AeroBody& body, double halfWidth, std::span<const Knot> knots,
                                                 bool isAlongY, base::Vec3 point, double beta, SymmetryKeys keys,
                                                 bool withBodyItself = true);
};

} // namespace oos::aero
