#pragma once

#include "oos/aero/splines/BeamSpline.hpp"
#include "oos/aero/splines/SurfaceSpline.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <array>
#include <span>

namespace oos::aero
{

// The radial interpolation of a beam spline (AeroBeamSplineBoxList, method RigidSurfaceSpline): the motion of the beam
// spline, a deflection w(y) and a twist θ(y) along the y axis of the spline, a box at (x, y) moving by
// h = w(y) − x·θ(y) (BeamSpline), but each interpolated by the Wendland function of the card, of the distance along
// the axis over its core radius R, Φ(d) = φ(|d| / R) (SurfaceSpline::Kernel), in place of the Green functions of a
// beam:
//     w(y) = a0 + a1·y + Σ F_i Φ(y − y_i) − Σ M_i Φ'(y − y_i),
//     θ(y) = b0 + Σ T_i Φ(y − y_i).
// The terms in M_i are those of the symmetric Hermite interpolation, which takes the slopes w'(y_i) as data beside the
// deflections (Wendland, "Scattered Data Approximation", Cambridge University Press, 2005, chapter 16: the generalized
// interpolation). The conditions Σ F_i = 0, Σ F_i·y_i + Σ M_i = 0 and Σ T_i = 0 leave the polynomial part (a0 + a1·y,
// b0) to carry the rigid motions, exactly and whatever the radius; the attachment flexibilities of the card are added
// to the diagonal as in the beam spline: w(y_j) + DZ·F_j = u_j, w'(y_j) + DTHX·M_j = θx_j, θ(y_j) + DTHY·T_j = θy_j.
// The functions of a structural point then act within R of it only.
//
// The slopes are attached (DTHX ≥ 0) with WendlandFunction2 only: WendlandFunction0 has a kink at the point itself (Φ'
// jumps there), so that its Hermite interpolation is not defined, and with it the slopes come from the deflections, as
// when DTHX < 0. Without attached twists (DTHY < 0) the boxes do not twist. DTOR, a ratio of the stiffnesses of a beam,
// has no part in it. These are choices of this solver.
//
// Thread-safety: stateless.
class RadialBeamSpline
{
public:
    // The deflection and its slopes at each target (x, y) for a unit value of each structural unknown, in the layout of
    // BeamSpline::Interpolation (three unknowns a station: u_z, θx, θy; a column is zero for an unknown that is not
    // attached). Throws SolverError for fewer than two distinct stations and for a singular system (stations repeated
    // without an attachment flexibility); std::invalid_argument for a kernel that is not a Wendland function of
    // positive radius.
    [[nodiscard]] static BeamSpline::Interpolation interpolate(std::span<const double> stations,
                                                               const BeamSpline::Flexibility& flexibility,
                                                               const SurfaceSpline::Kernel& kernel,
                                                               std::span<const std::array<double, 2>> targets,
                                                               base::MemoryBudget& budget);
};

} // namespace oos::aero
