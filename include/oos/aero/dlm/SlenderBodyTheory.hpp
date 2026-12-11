#pragma once

#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/geometry/PlaneMirrors.hpp"
#include "oos/aero/trim/ForceWeighting.hpp"
#include "oos/base/math/Vec3.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace oos::aero
{

// The steady aerodynamics of slender bodies beside lifting surfaces, after Giesing, Kalman and Rodden, "Subsonic
// unsteady aerodynamics for general configurations", AFFDL-TR-71-5, part II volume I (1971), sections 2.4 and 2.6,
// and the NASTRAN Theoretical Manual (NASA SP-221), section 17.5.2, at zero frequency. The formulas below are derived
// here from the potential of a doublet, and agree with those reports.
//
// A slender body in a crossflow of angle ε (the flow across its axis over the speed U) carries, section by section,
// the plane flow about its section (Munk, "The aerodynamic forces on airship hulls", NACA Report 184, 1924): for a
// circle of radius a, a doublet of strength 2π·a²·U·ε per unit length, along the crossflow. Each slender element is a
// line of such doublets of constant strength on the axis, known from the crossflow at its middle, not solved for:
// ε = −w with w the normalwash of the element (the convention of the boxes: minus the onset flow along the normal). An
// elliptic section of half-width a and half-height AR·a has π·(1 + AR)·a² along z and π·AR·(1 + AR)·a² along y in place
// of 2π·a². Its plane flow is that strength over the ζ of the map of Joukowski (EllipseImage), which is, seen from the
// plane of the section, doublets along the segment between the foci, of half-length c = a·√|1 − AR²| (along y for a
// flat section, along z for a tall one), with the density √(c² − t²). The body carries them on the lines of the
// quadrature of Gauss and Chebyshev of that density: K lines at t_k = c·cos(k·π / (K + 1)) with the shares
// 2·sin²(k·π / (K + 1)) / (K + 1) of the strength (the two lines of half the strength at ±c/2 of the reports are the
// rule of two nodes). K brings the error of the flow on the section, about 2·K·(|1 − AR| / (1 + AR))^K of the
// crossflow, under SECTION_TOLERANCE: one line for a circle, 12 for an aspect ratio of 0.5 or 2.
//
// The potential of a segment x1..x2 of doublets of strength m along z, with the compressibility of Prandtl and
// Glauert (β² = 1 − M²), is at the offsets (y0, z0) from the axis
//     φ = m·z0 / (4π·r²)·F,   F = x01/R1 − x02/R2,   R = √(x0² + β²·r²),   r² = y0² + z0²,   x0 = x − x1 or x − x2,
// which is m·z0 / (2π·r²), the plane doublet, for an endless line; its gradient is the velocity v the body adds at a
// box. A box sees this velocity as more onset flow: what its lattice must induce is w − n·v / U.
//
// The force of an element is the change of the crossflow momentum along it (Munk; AFFDL-TR-71-5 eq. 2.6-6):
//     F_z / q = 2π·[(a²·ε)_aft − (a²·ε)_fore],   F_y / q = 2π·[(AR²·a²·ε)_aft − (AR²·a²·ε)_fore],
// with ε at an end of the element the mean of the two elements it joins (that of the element itself at the nose and
// the tail). A body alone at an incidence α so lifts by 2π·q·α·a_base², and not at all when it closes.
//
// The effect of the lifting surfaces on the bodies (the images of the boxes in the tube of the body and its
// interference elements, with the lift a wing carries over to its body) is BodyInterference's.
//
// Half and quarter models (AeroStaticParams, PlaneMirrors): the model is the configuration seen through its mirrors in
// the planes of symmetry, each with the flow of the model mirrored and times its key. A body beside a plane has its
// mirror there, a copy of its own (mirroredBody). A body on a plane is whole in the model and is its own mirror in it:
// its doublets act once, with their whole strength, and the model carries half of its loads, a quarter on the two
// planes (loadShareOf).
//
// Thread-safety: stateless.
class SlenderBodyTheory
{
public:
    static constexpr double SECTION_TOLERANCE = 1.0e-4;
    static constexpr std::size_t MOST_SECTION_LINES = 32;

    // The lines of doublets of a section (the class comment): their places along the segment between the foci, from
    // the axis, and their shares of the strength.
    struct SectionLines
    {
        std::size_t count = 1;
        bool isAlongZ = false; // the foci of a tall section are on the z axis
        std::array<double, MOST_SECTION_LINES> places{};
        std::array<double, MOST_SECTION_LINES> shares{1.0};
    };
    // The lines of a section of half-width `halfWidth` and of aspect ratio `aspectRatio`: one on the axis for a
    // circle.
    [[nodiscard]] static SectionLines sectionLines(double halfWidth, double aspectRatio);

    // The doublet strength per unit length, over U, of the element of `dof` for a unit crossflow angle.
    [[nodiscard]] static double doubletStrength(const AeroBodies& bodies, const SlenderDof& dof);
    // The same for a section of half-width `halfWidth` and of aspect ratio `aspectRatio`, along z or y.
    [[nodiscard]] static double sectionStrength(double halfWidth, double aspectRatio, bool isAlongY);
    // The velocity over U at `point` (aerodynamic frame) of the element of `dof` carrying a unit doublet strength
    // (per unit length, over U), at the Mach number of `beta` = √(1 − M²), with the copies of the element in the
    // mirrors of the body (mirrorsOf). Zero on the axis itself.
    [[nodiscard]] static base::Vec3 inducedVelocity(const AeroBodies& bodies, const SlenderDof& dof, base::Vec3 point,
                                                    double beta, SymmetryKeys keys);
    // The same for the doublets of unit strength, along z or y, of a section of `body` of half-width `halfWidth` from
    // x1 to x2 (a slender element, or an interference element): the lines of the section. `withBodyItself` false
    // leaves them out and keeps their mirrors.
    [[nodiscard]] static base::Vec3 lineVelocity(const AeroBody& body, double halfWidth, double x1, double x2,
                                                 bool isAlongY, base::Vec3 point, double beta, SymmetryKeys keys,
                                                 bool withBodyItself = true);
    // The velocity over U at `point` of a line of doublets along the flow from `start` downstream without end, of the
    // strengths `alongY` and `alongZ` per unit length, over U: the gradient of
    // (alongY·y0 + alongZ·z0)·(1 + x0/R) / (4π·r²). Zero on the line itself.
    [[nodiscard]] static base::Vec3 trailingLineVelocity(base::Vec3 start, double alongY, double alongZ,
                                                         base::Vec3 point, double beta);
    // Whether the body lies on a plane of the mirror (the xz plane: its axis at y = 0; the xy plane: at z = 0), so that
    // the mirror gives no copy of its own: the body is its own mirror in that plane.
    [[nodiscard]] static bool liesOnPlaneOf(const AeroBody& body, const PlaneMirror& mirror);
    // The mirrors of the keys that give the body copies of its own, distinct from it and from each other: those in no
    // plane the body lies on.
    [[nodiscard]] static std::vector<PlaneMirror> mirrorsOf(const AeroBody& body, SymmetryKeys keys);
    // The copy of the body in the mirror: its axis mirrored, the rest unchanged (its sections are symmetric).
    [[nodiscard]] static AeroBody mirroredBody(const AeroBody& body, const PlaneMirror& mirror);
    // The share of the loads of the body the model carries: a half for each plane of symmetry the body lies on.
    [[nodiscard]] static double loadShareOf(const AeroBody& body, SymmetryKeys keys);
    // The loads of the boxes and of the bodies from their "forces" q·A·Δcp (a slender degree of freedom has the area
    // 1 and its normalwash in place of Δcp), as the terms of a weighting of the k set (aero::ForceWeighting): the
    // identity for the lifting boxes, the force of Munk for the slender elements (BodyInterference::forceTerms adds
    // what the lifting surfaces give the bodies).
    [[nodiscard]] static std::vector<WeightTerm> forceTerms(const AeroBoxes& boxes, SymmetryKeys keys);
};

} // namespace oos::aero
