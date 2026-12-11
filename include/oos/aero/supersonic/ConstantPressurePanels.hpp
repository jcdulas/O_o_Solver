#pragma once

#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace oos::aero
{

// A panel of constant pressure by its four corners: the leading and the trailing edge on one side (`Start`), then on
// the other (`End`); the two sides are along the flow. A positive pressure lifts it along x × s, with s across the
// flow from the `Start` side to the `End` side.
struct PressurePanel
{
    base::Vec3 leadingStart;
    base::Vec3 trailingStart;
    base::Vec3 leadingEnd;
    base::Vec3 trailingEnd;
};

// The steady aerodynamics of lifting surfaces in a supersonic flow, by panels of constant pressure: each box carries
// a constant pressure coefficient Δcp over its area, and the normalwash is met at one control point a box. The method
// is that of the constant-pressure panels of Carmichael and Woodward ("An integrated approach to the analysis and
// design of wings and wing-body combinations in supersonic flow", NASA TN D-3685, 1966) and Woodward ("An improved
// method for the aerodynamic analysis of wing-body-tail configurations in subsonic and supersonic flow", NASA CR-2228,
// 1973), who build a panel from the regions behind its corners. The closed forms below are derived here, from the
// velocity of a vortex in the linearised supersonic flow.
//
// The flow. With B² = M² − 1 the perturbation potential satisfies B²·φ_xx − φ_yy − φ_zz = 0: a point is reached only
// by what lies in its forecone, x0 ≥ B·r (x0 its distance downstream of the source, r its distance from it across
// the stream). A vortex of circulation Γ along dl induces, across the stream,
//     v = −(Γ·B² / 2π)·∫ dl × R / R_h³,    R_h = √(x0² − B²·r²),
// over its part inside the forecone, in the sense of the finite part of Hadamard (the terms that become infinite
// where R_h = 0 are left out): the Biot-Savart law with the Prandtl-Glauert factor β² = 1 − M² turned negative, and
// 1/2π in place of 1/4π since the whole of a disturbance stays inside its cone. A vortex along the stream from a
// point so induces Γ / (2π·r)·x0 / R_h around it inside the cone of the point, and nothing outside.
//
// A panel of constant pressure. A pressure jump Δcp is a sheet of vorticity γ0 = U·Δcp / 2 across the stream. A box
// with two sides along the stream and swept leading and trailing edges is the region behind its leading edge less
// the region behind its trailing edge, each going on to infinity between the lines of the two sides. In the region
// behind an edge, the vortex lines are parallel to the edge (none starts on it), and where they meet a side they turn
// downstream: a vortex along each side whose circulation grows as the distance from the end of the edge.
//
// The region behind an edge from A to B, in the frame of the panel (x the stream, s the span in its plane, n its
// normal x × s), with the slope t = dx/ds of the edge, at the point (X, S, N) from A. With u the place along the edge
// (0 at A, L at B), x0 = X − t·u, s0 = S − u, r² = s0² + N², R² = x0² − B²·r² and X' = X − t·S, integrating the sheet
// along the stream first leaves integrals along the edge, over its part inside the forecone:
//     v_n·2π/γ0 = −∫ [B²·r² − t·s0·x0] / (r²·R) du = −[(B² − t²)·I0 + t²·N²·I1 − t·X'·I2],
//     v_s·2π/γ0 = −∫ t·N·x0 / (r²·R) du           = −[t·N·X'·I1 + t²·N·I2],
//     I0 = ∫ du / R,    I1 = ∫ du / (r²·R),    I2 = ∫ s0·du / (r²·R).
// R² = a·u² + 2b·u + c with a = t² − B²: I0 is an arcsine for a supersonic edge (a < 0), a logarithm for a subsonic
// one (a > 0), R / b for a sonic one. With Q(s0) = R² written in s0, Q(i·N) is the square of w = X' + i·t·N, so that
// K = ∫ ds0 / ((s0 − i·N)·√Q) = −ln(Z) / w has the closed form
//     Z = 2·[X'² + t·X'·s0 − B²·N² + X'·√Q + i·N·(a·s0 + t·X' + t·√Q)] / (s0 − i·N),
// and I1 = Im(K) / N, I2 = Re(K) between the ends. The imaginary part of ln(Z) changes in one sense along the edge,
// by π at most: that fixes the branch of the logarithm. In the plane of the panel (N = 0) the same integrals are
//     v_n·2π/γ0 = −[(B² − t²)·I0 − t·X'·J],    J = ln|(2X'² + 2t·X'·s0 + 2|X'|·√Q) / s0| / |X'|,
// a principal value where the point is behind the edge. The vortices of the two sides add, for an end C of the edge
// with the point at (X_C, S_C, N) from it and R_C its R_h (0 outside the cone of C),
//     (v_s, v_n)·2π/γ0 = ±(−R_C·N, R_C·S_C) / (S_C² + N²),    + at B, − at A.
// An endless unswept panel gives w / U = −(B / 4)·Δcp at any point of it: Δcp = 4α / B, the result of Ackeret.
//
// The potential (the lift of a body by the pressure on its tube: SupersonicBodies). Behind an edge the potential jumps
// across the sheet by γ0·(ξ − t·u) at the station ξ behind the point u of the edge: the region is a layer of doublets
// of that strength, whose edges along the sides are its two vortices. The doublets of a layer along n give
// φ = (N / 2π)·∫∫ μ·B² / R_h³ dξ du in the sense of the finite part, and along the stream ∫ (x0e − X)·B² / R_h³ dX
// is R_e / r², R_e the R_h of the point u of the edge itself. What is left along the edge is written with the integrals
// of the velocity, since R_e² / r² = (t² − B²) + (2t·X'·s0 + X'² − t²·N²) / r²:
//     φ·2π/γ0 = N·∫ R_e / r² du = N·[(t² − B²)·I0 + 2t·X'·I2 + (X'² − t²·N²)·I1].
// It is positive above a panel that lifts, where the pressure is low. In the plane of the panel the potential jumps by
// γ0·(ξ − t·u) across it: the mean of its two sides, 0, is taken there.
//
// Control and force points. The pressure of a box is constant, so its force acts at the middle of its chord at mid
// span, and its normalwash is met at 95 % of that chord (AeroBoxes, FlowRegime::Supersonic). The place was chosen on
// the lift-curve slope of a rectangular wing of aspect ratio 2 at Mach √2, whose exact value is 3 (Jones and Cohen,
// High Speed Wing Theory, 1960): with 12 × 12 boxes on the half wing, a control point at 50 % of the chord gives
// 3.083, at 75 % 3.056, at 95 % 3.035 and at 100 % 3.029; at 100 % the point is on the trailing edge of its box.
//
// Symmetry (AeroStaticParams): the image of a panel in a plane carries s·Δcp on the mirrored normal.
// Interference groups: boxes of different groups do not act on each other.
//
// Slender bodies (SupersonicBodies): each box acts with its images in the interference tubes of the bodies of its
// group, and the bodies add their rows and their columns, as in the doublet lattice.
//
// Accuracy, measured on the half wing with the mirror (Mach √2): the rectangular wing above, 3.099 with 4 × 4 boxes,
// 3.051 with 8 × 8, its centre of pressure at 0.4465 chord with 8 × 8 for 0.4444; a delta wing with supersonic
// leading edges (B·tan ε = 2, exact 4 / B), 4.068 with 8 × 8 and 4.034 with 16 × 16; a delta wing with subsonic
// leading edges (B·tan ε = 0.5, exact 2.594), 2.874 with 8 × 8, 2.726 with 16 × 16 and 2.680 with 24 × 24: the
// pressure is infinite along a subsonic leading edge, and boxes of constant pressure come to it slowly.
//
// A point on the line of a side of a panel, in its plane, takes the principal value there: nothing from the vortex of
// that side, and the term of J that is infinite there with |X'| in place of s0. Two panels that share the side leave
// the same terms with opposite signs: together they give the velocity of the one panel they make.
//
// Thread-safety: stateless.
class ConstantPressurePanels
{
public:
    // A point nearer to the plane of a panel than this share of the span of the panel is in the plane; nearer to the
    // line of a side, or of an edge, than this share is on it.
    static constexpr double ON_PLANE_RATIO = 1.0e-9;

    // The velocity across the stream, times 2π/γ0, of the region behind an edge (see the class comment).
    struct RegionVelocity
    {
        double alongSpan = 0.0;
        double alongNormal = 0.0;
    };
    // The region behind the edge from A to B = A + (slope·length, length), at the point (x, s, n) from A, with
    // beta = √(M² − 1), the B of the class comment.
    [[nodiscard]] static RegionVelocity regionVelocity(double x, double s, double n, double slope, double length,
                                                       double beta);

    // The velocity over U at `point` (aerodynamic frame; the component along the stream is not computed) of the panel
    // carrying a unit Δcp along its normal x × s. Zero for a panel without span.
    [[nodiscard]] static base::Vec3 panelVelocity(const PressurePanel& panel, base::Vec3 point, double beta);
    // The same for the box carrying a unit Δcp along its own normal, between its four corners.
    [[nodiscard]] static base::Vec3 panelVelocity(const AeroBox& box, base::Vec3 point, double beta);

    // The potential, times 2π/γ0, of the region behind the edge of regionVelocity at the same point (class comment).
    [[nodiscard]] static double regionPotential(double x, double s, double n, double slope, double length,
                                                double beta);
    // The potential over U (a length) at `point` of the panel carrying a unit Δcp along its normal x × s; 0 in its
    // plane (the mean of its two sides) and for a panel without span.
    [[nodiscard]] static double panelPotential(const PressurePanel& panel, base::Vec3 point, double beta);

    // A point where the potential of the boxes is read: the sum it goes into, with its weight, and the interference
    // group whose boxes act on it.
    struct PotentialSample
    {
        base::Vec3 point;
        std::size_t sum = 0;
        double weight = 0.0;
        std::int32_t groupId = 0;
    };
    // P (sumCount × lifting boxes) with P_sj = Σ weight·φ_j over the samples of the sum s, φ_j the potential over U of
    // the lifting box j for a unit Δcp with what acts for it in normalwashFactors (its images in the tubes of the
    // bodies of its group, the mirrors of all of them in the planes of symmetry). Throws what normalwashFactors throws.
    [[nodiscard]] static linalg::DenseMatrix potentialSums(const AeroBoxes& boxes,
                                                           std::span<const PotentialSample> samples,
                                                           std::size_t sumCount, double mach, std::int32_t symmetryXz,
                                                           std::int32_t symmetryXy, base::MemoryBudget& budget);

    // D (n × n) with w_i / U = Σ_j D_ij·Δcp_j for boxes laid out for the supersonic flow, at the Mach number `mach`
    // (> 1) with the symmetry keys (+1, −1 or 0). With slender bodies among the boxes, the matrix has their rows and
    // their columns as that of DoubletLatticeSteady has (SupersonicBodies). Throws std::invalid_argument for a Mach
    // number not above 1, a key outside {−1, 0, 1} or boxes laid out for the subsonic flow, and what BodyInterference
    // throws.
    [[nodiscard]] static linalg::DenseMatrix normalwashFactors(const AeroBoxes& boxes, double mach,
                                                               std::int32_t symmetryXz, std::int32_t symmetryXy,
                                                               base::MemoryBudget& budget);
};

// The normalwash factors of the boxes at a Mach number, by the method of its regime: the doublet lattice
// (DoubletLatticeSteady) below Mach 1, the panels of constant pressure above. Throws SolverError when the boxes are
// laid out for the other regime (AeroBoxes::regime) or at Mach 1.
[[nodiscard]] linalg::DenseMatrix steadyNormalwashFactors(const AeroBoxes& boxes, double mach, std::int32_t symmetryXz,
                                                          std::int32_t symmetryXy, base::MemoryBudget& budget);

} // namespace oos::aero
