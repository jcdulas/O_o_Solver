#pragma once

#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/supersonic/ConstantPressurePanels.hpp"
#include "oos/aero/supersonic/SupersonicLineDoublets.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <cstddef>
#include <vector>

namespace oos::aero
{

// A panel of the image of a box in the interference tube of a body: `factor` times the pressure of the box, along
// the normal x × s of the panel.
struct ImagePanel
{
    PressurePanel panel;
    double factor = 0.0;
};

// A line of doublets of the image of a box in an elliptic tube: along the stream through (y, z), of the strengths
// `alongY` and `alongZ` per unit length for a unit pressure of the box once risen (SupersonicLineDoublets::riseOver).
struct ImageLine
{
    double y = 0.0;
    double z = 0.0;
    SupersonicLineDoublets::Rise rise;
    double alongY = 0.0;
    double alongZ = 0.0;
};

// The image of a box in the tubes of the bodies of its interference group.
struct SupersonicImages
{
    std::vector<ImagePanel> panels; // bounded as the horseshoes of BoxImage, a body
    std::vector<ImageLine> lines;   // bounded as its lines of doublets
};

// The slender bodies beside the panels of constant pressure, above Mach 1: what BodyInterference and
// SlenderBodyTheory are to the doublet lattice, with the same elements and the same unknowns. The method is not that
// of a report: it joins the images of the subsonic method to the lines of doublets of the supersonic flow, and was
// checked against the linearised flow itself (below).
//
// What stays as below Mach 1. The forces of the slender body theory do not depend on the Mach number (Munk; Ward,
// "Supersonic flow past slender pointed bodies", Q. J. Mech. Appl. Math. 2, 1949): the forces of the slender
// elements, the lift a wing carries over to its body through its images and the couples of the interference elements
// are those of SlenderBodyTheory::forceTerms and BodyInterference::forceTerms. So is the plane image of a box in the
// section of the tube (EllipseImage), which is the flow far behind it at any Mach number.
//
// Images. The image of a panel of constant pressure in a tube is the panel between the image points of its two
// sides, at the stations of its own corners, with the pressure of the box times the circulation of the image
// (−1 for a circle: the image carries the lift the wing gives its body); in an ellipse, the panels of the horseshoes
// of BoxImage, and for each of its lines of doublets a line whose strength rises along the chord of the side as its
// trailing vortex does (SupersonicLineDoublets::riseOver).
//
// Doublets. A slender element, or an interference element, carries its strength as a spline of degree 2 along the
// stream (SupersonicLineDoublets::elementSpline) on the lines of its section; the strength of a slender element is
// known from its crossflow, as below Mach 1.
//
// The equation of an interference element is that of below Mach 1 (BodyInterference): the strength of its doublets
// at the middle of the element is the strength of the section times the mean crossflow through the tube there, of
// the boxes of the group with their images, of the other bodies and of the mirror of its own body; the doublets of
// the body itself are left out of the mean. Only the flows are those of above Mach 1. Another equation was tried and
// left: asking the doublets of the tube to cancel the mean crossflow with their own supersonic flow (an equation of
// Volterra along the tube). On a circular tube it gave the same lifts within 1 %; on an elliptic tube its doublets
// along the larger axis grew without bound along the tube.
//
// Checked against the linearised supersonic flow about a circular cylinder of radius a with two wings, computed
// outside this repository by marching the wave equation of the plane across the stream (x / B is its time). Wings
// and cylinder at the same incidence, rectangular wings of chord 2a and span 2a, 24 × 24 boxes a wing, interference
// elements a / 4 long. Lift over the dynamic pressure and the incidence, for a = 1, and its error:
//     Mach    wings alone     wings from the tube: wings, body    wings from 1.5a: wings, body
//     1.118   13.81 (+8.8 %)  32.76 (−4.8 %), 12.98 (−2.0 %)      16.04 (+2.5 %), 3.03 (+4.3 %)
//     1.414   16.31 (+1.9 %)  31.27 (+2.6 %), 11.81 (+0.9 %)      19.49 (+2.8 %), 3.63 (+3.8 %)
//     2.236   12.23 (+1.9 %)  19.12 (+3.1 %),  7.32 (+4.0 %)      14.47 (+2.3 %), 2.70 (+3.0 %)
// The wings alone show what the panels miss by themselves. At Mach 1.118 the wings from the tube keep 5 % too little
// lift with finer boxes (32.67 with 40 × 40).
//
// Limits.
// - The lift of the body is put at the stations of the images and of the couples: it comes up to a length B·a
//   earlier along the body than in the reference, where it comes with the waves; its sum agrees as above.
// - A tapered box sheds vorticity between its sides, whose image lies on a curve and not on the straight image
//   panel: an error of the second order in the span of the box (1.4 % of the flow of the box through the tube for
//   a box as wide as the radius whose chord loses a sixth).
// - Beside an elliptic tube the boxes must be smaller than its radius of curvature where they meet it: with a tube
//   half as high as wide and wings from its side, the lift of the wings moves by 3 % with the length of the
//   interference elements for boxes of a quarter of the half-width (that radius), by 0.1 % for boxes of an eighth.
// - The slender elements keep the strength of the slender body theory (SupersonicLineDoublets).
//
// Thread-safety: stateless.
class SupersonicBodies
{
public:
    // Adds to `images` the image of a box in the tube of a body (nothing when BodyInterference::imageOf gives none).
    // Throws what BodyInterference::imageOf throws.
    static void addImage(const AeroBox& box, const AeroBody& body, SupersonicImages& images);
    // The image of the lifting box `box` in the tubes of the bodies of the boxes.
    [[nodiscard]] static SupersonicImages imagesOf(const AeroBoxes& boxes, std::size_t box);
    // The points of the tube where the equation of each interference element reads the flow, with their weights
    // (BodyInterference::tubePointsOf), in the order of AeroBodies::interferenceDofs().
    [[nodiscard]] static std::vector<std::vector<TubePoint>> tubePoints(const AeroBoxes& boxes);
    // Fills the rows and the columns of the bodies in the normalwash factors `d` of the boxes: the columns of the
    // slender and of the interference elements in the rows of the lifting boxes and of the interference elements, and
    // the rows of the slender elements (their own normalwash). The columns of the lifting boxes are
    // ConstantPressurePanels'.
    static void fillBodyTerms(const AeroBoxes& boxes, const std::vector<std::vector<TubePoint>>& tubePoints,
                              double beta, int symmetryXz, linalg::DenseMatrix& d);
};

} // namespace oos::aero
