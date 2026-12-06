#pragma once

#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/trim/ForceWeighting.hpp"
#include "oos/base/math/Vec3.hpp"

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
// of 2π·a², on one line (the refinement of the reports for flat sections, two lines or a vortex, is not made).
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
// Half models: a body on the plane of symmetry is whole in the model, which carries half of the configuration: its
// doublets act with their whole strength, and half of its loads are those of the model (loadShareOf).
//
// Thread-safety: stateless.
class SlenderBodyTheory
{
public:
    // The doublet strength per unit length, over U, of the element of `dof` for a unit crossflow angle.
    [[nodiscard]] static double doubletStrength(const AeroBodies& bodies, const SlenderDof& dof);
    // The velocity over U at `point` (aerodynamic frame) of the element of `dof` carrying a unit doublet strength
    // (per unit length, over U), at the Mach number of `beta` = √(1 − M²); `mirrorSign` not zero adds that many times
    // the element mirrored in the xz plane (a body on that plane has no mirror). Zero on the axis itself.
    [[nodiscard]] static base::Vec3 inducedVelocity(const AeroBodies& bodies, const SlenderDof& dof, base::Vec3 point,
                                                    double beta, int mirrorSign);
    // The same for a line of doublets of unit strength on the axis of `body` from x1 to x2, along z or y (a slender
    // element, or an interference element); `withBodyItself` false leaves the line out and keeps its mirror.
    [[nodiscard]] static base::Vec3 lineVelocity(const AeroBody& body, double x1, double x2, bool isAlongY,
                                                 base::Vec3 point, double beta, int mirrorSign,
                                                 bool withBodyItself = true);
    // Whether the body is on the plane of symmetry of a half model (`symmetryXz` not zero): it has no mirror.
    [[nodiscard]] static bool isOnSymmetryPlane(const AeroBody& body, int symmetryXz);
    // The share of the loads of the body the model carries: a half on the plane of symmetry of a half model.
    [[nodiscard]] static double loadShareOf(const AeroBody& body, int symmetryXz);
    // The loads of the boxes and of the bodies from their "forces" q·A·Δcp (a slender degree of freedom has the area
    // 1 and its normalwash in place of Δcp), as the terms of a weighting of the k set (aero::ForceWeighting): the
    // identity for the lifting boxes, the force of Munk for the slender elements (BodyInterference::forceTerms adds
    // what the lifting surfaces give the bodies).
    [[nodiscard]] static std::vector<WeightTerm> forceTerms(const AeroBoxes& boxes, int symmetryXz);
};

} // namespace oos::aero
