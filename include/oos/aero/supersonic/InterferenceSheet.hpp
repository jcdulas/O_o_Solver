#pragma once

#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/PlaneMirrors.hpp"
#include "oos/aero/supersonic/SupersonicLineDoublets.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <span>
#include <vector>

namespace oos::aero
{

// The answer of an interference element to the flow through its tube above Mach 1 (SupersonicBodies): a sheet of
// sources on the wall of the tube, whose strength along the stream is the spline of the element
// (SupersonicLineDoublets::elementSpline) and whose shape across it is that of the plane flow about the section.
//
// Why on the wall. Doublets on the axis reach the wall a length B·a behind their station: to cancel at the wall a flow
// that changes along the tube they would have to come before it, and an equation that asks them to (Volterra) grew
// without bound on an elliptic tube. A sheet on the wall acts on the wall where it is: its normal velocity jumps by its
// density σ through it, σ/2 outward, and that jump is what answers the flow, at once; the rest of the sheet reaches a
// point of the wall as the waves cross the section. The equation of an element is then of the second kind, and its
// answer is causal. Checked outside this repository against the wave equation of the plane across the stream (x / B
// its time) for a tube whose crossflow comes on at once, at Mach √2: the lift up to x by the potential on the wall
// agreed within 3 % from a radius behind the start of the crossflow on (7 % before it), for a circle and for ellipses
// of aspect ratio 0.5 and 2, with 24 points of the section.
//
// The sheet. The section is read at the points of the element (BodyInterference::tubePointsOf), each standing for an
// arc ds of the wall: a line of sources along the stream at each point, of strength σ·ds. The densities are those of
// the plane flow of the section in a crossflow along the direction of the element (z or y): at each point
//     σ_i·(1/2 + ds_i·κ_i / 4π) + Σ_(l≠i) σ_l·ds_l·(ρ_il·n_i) / (2π·ρ_il²) = −e·n_i,
// with ρ_il from the line l to the point i, κ_i the curvature of the section there (the strip of the point itself is
// curved: for a circle, without that term, the densities of N points come out N / (N − 1) too large). The densities
// are those of a unit doublet strength of the element (the plane doublet of SlenderBodyTheory): of the crossflow
// 1 / sectionStrength.
//
// A line of sources of strength f(ξ) per unit length has the potential −(1/2π)·∫ f(ξ) dξ / R_h; for a jump c of f'' at
// the knot ξ,
//     φ = −(c / 2π)·Q(x − ξ, r),   Q(x0, r) = ½·[A·(x0² + c_r² / 2) − (3/2)·x0·R],
//     ∂Q/∂r = ½·B·(c_r·A − x0·R / c_r),
// with c_r = B·r, A = acosh(x0 / c_r), R = √(x0² − c_r²), inside the cone of the knot. Far behind, ∂φ/∂r is
// f / (2π·r), the plane source. At the line itself, the potential of its own strip is that of a strip of width ds
// (ln r averaged over it: ln(ds / 2) − 1), r = ds / (2e).
//
// Thread-safety: stateless.
class InterferenceSheet
{
public:
    // A line of sources at (y, z) (aerodynamic frame) for a unit doublet strength of its element: its strength per
    // unit length σ·ds, its arc ds, and the normal velocity the sheet has at the line itself, σ·(1/2 + ds·κ / 4π).
    struct Line
    {
        double y = 0.0;
        double z = 0.0;
        double strength = 0.0;
        double arc = 0.0;
        double local = 0.0;
    };

    // The lines of the element of `dof`, at its points (BodyInterference::tubePointsOf, the same order). Throws
    // SolverError when the plane flow of its points cannot be solved, and what tubePointsOf throws.
    [[nodiscard]] static std::vector<Line> linesOf(const AeroBody& body, const InterferenceDof& dof,
                                                   base::MemoryBudget& budget);

    // The velocity over U at `point` (across the stream) of the lines of `body`, whose strength along the stream is
    // that of the knots, with their copies in the mirrors of the body (SlenderBodyTheory::mirrorsOf). With `isOnWall`
    // the point is on the wall of the body: a line of the body itself that passes nearer to it than a quarter of its
    // arc is left out, the point being on its strip (the sheet acts there by its jump: Line::local). Without
    // `withBodyItself`, the copies in the mirrors alone.
    [[nodiscard]] static base::Vec3 velocity(const AeroBody& body, std::span<const Line> lines,
                                             std::span<const SupersonicLineDoublets::Knot> knots, base::Vec3 point,
                                             double beta, SymmetryKeys keys, bool isOnWall,
                                             bool withBodyItself = true);
    // The potential over U (a length) of the same lines; a line of the body itself near the point takes its own strip
    // (the class comment).
    [[nodiscard]] static double potential(const AeroBody& body, std::span<const Line> lines,
                                          std::span<const SupersonicLineDoublets::Knot> knots, base::Vec3 point,
                                          double beta, SymmetryKeys keys);
};

} // namespace oos::aero
