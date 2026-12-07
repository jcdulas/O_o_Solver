#pragma once

#include <array>
#include <complex>
#include <cstddef>
#include <optional>
#include <vector>

namespace oos::aero
{

// The image, in an ellipse, of the two legs of a horseshoe vortex: the plane flow far behind a box beside the
// interference tube of a body (BodyInterference). Derived here from the circle theorem of Milne-Thomson and the map
// of Joukowski.
//
// The plane of the section is that of Z = y + i·z counted from the axis of the body; the ellipse has the half-width a
// along y and the half-height b along z. The map
//     Z = ζ + λ²/ζ,   λ² = (a² − b²) / 4,
// takes the outside of the circle |ζ| = R = (a + b) / 2 to the outside of the ellipse, and the circle |ζ| = |λ| to the
// segment between its foci. In the plane of ζ no flow crosses the circle when a vortex of strength s at ζ0 has the
// image −s at ζ' = R²/conj(ζ0) (the vortex at the center that goes with it is the same for the two legs of a
// horseshoe, with opposite signs, and drops out).
//
// Seen from the plane of Z, a vortex at ζ' is not a vortex at a point: the map has two sheets. With a contour
// |ζ| = ρ between |λ| and R, and q0 = λ²/ζ0, q' = λ²/ζ':
// - an image outside the contour is the vortex −s at the point Z' = ζ' + λ²/ζ' of the section, and the rest
//       h(ζ) = (−i·s / 2π)·[ln(1 − q'/ζ) − ln(1 − q0/ζ)];
// - an image inside it is the vortex −s spread evenly over the nodes of the contour (the vortex at ζ = 0), and
//       h(ζ) = (−i·s / 2π)·[−ln(1 − q0/ζ) − ln(1 − ζ'/ζ)].
// h is analytic outside the contour and vanishes far away: the integral of Cauchy over the contour, with N nodes ζ_k
// at even angles, makes it the doublets
//     h(Z) = Σ D_k / (Z − Z_k),   D_k = h(ζ_k)·(ζ_k − λ²/ζ_k) / N,   Z_k = ζ_k + λ²/ζ_k.
// A doublet D stands for the potential (Re D·y0 + Im D·z0) / r² at the offsets (y0, z0) from its node. On the circle
// |ζ| = |λ| the contour is the segment between the foci, and its nodes go by two at the same point.
//
// The error falls as rate^N, with the rate the largest of ρ/R (the ellipse seen from the contour) and |p|/ρ for the
// singularities p of h. The contour is the one of smallest rate among CANDIDATE_RADII radii, and N the count that
// brings rate^N under TOLERANCE, at most MOST_NODES. The tolerance is small because the flow left through the tube
// far behind a box does not die out: the interference elements answer it all along the tube, which gives the body a
// force at the end of its tube. Measured on strips 0.05·a to 3·a wide around ellipses of b/a from 0.5 to 2: the flow
// left through the ellipse is under 5·10⁻⁸ of Γ/a, with 24 to 36 singularities a horseshoe on average; a section of
// b/a = 0.3 reaches MOST_NODES for the legs nearest to its foci, which leave 2·10⁻⁵ of Γ/a.
//
// Far away the image is the doublet Σ D + (vortices) whose 1/Z coefficient is (−i·s / 2π)·(ζ' + q0): the force of
// Kutta and Joukowski on the image is that on a bound vortex between the points ζ' + λ²/ζ0 of the two legs
// (forcePoint), which are the images themselves for a circle.
//
// Thread-safety: immutable. Ownership: owns its nodes and doublets (bounded by MOST_NODES).
class EllipseImage
{
public:
    using Complex = std::complex<double>;

    static constexpr double TOLERANCE = 1.0e-8;
    static constexpr std::size_t MOST_NODES = 128;
    static constexpr std::size_t CANDIDATE_RADII = 24;

    // One leg of the horseshoe, for a unit circulation of the horseshoe.
    struct Leg
    {
        // The place of its image vortex when it is a point of the section; without one, the image vortex is spread
        // evenly over the nodes.
        std::optional<Complex> point;
        // The point ζ' + λ²/ζ0 of the force on the image.
        Complex forcePoint;
        // The doublets of the rest of its image at the nodes (empty for a circle).
        std::vector<Complex> doublets;
    };

    // The image of the horseshoe from `start` to `end` (y + i·z from the axis) in the ellipse of half-width
    // `halfWidth` along y and half-height `halfHeight` along z: its legs have the strengths −1 at `start` and +1 at
    // `end`, and their image vortices the opposite. Both ends must be outside the ellipse, or on it.
    EllipseImage(double halfWidth, double halfHeight, Complex start, Complex end);

    // The leg at `start` (0) and at `end` (1).
    [[nodiscard]] const std::array<Leg, 2>& legs() const noexcept { return m_legs; }
    // The nodes of the doublets (empty for a circle).
    [[nodiscard]] const std::vector<Complex>& nodes() const noexcept { return m_nodes; }

    // How far a point is from the axis in units of the ellipse: 1 on it, less inside.
    [[nodiscard]] static double levelOf(double halfWidth, double halfHeight, Complex point);

private:
    std::array<Leg, 2> m_legs;
    std::vector<Complex> m_nodes;
};

} // namespace oos::aero
