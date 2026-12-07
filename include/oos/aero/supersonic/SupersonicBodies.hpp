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
// of BoxImage, and for each of its lines of doublets a line whose strength rises along the chord as the trailing
// vortices of the box do (SupersonicLineDoublets::riseOver).
// - A box whose two sides do not rise together (swept, or tapered). The lines of a side are the image of its
//   trailing vortex with the opposite vortex at the centre of the section: the centre carries nothing only where the
//   two sides carry the same circulation. What they do not share at a station is shed between them along the span,
//   and half of it is taken at each side: the lines of both sides carry the mean of the circulations of the two
//   sides at each station.
// - A tapered box (two chords) sheds that sheet down to far behind. It is cut along its span into strips no wider
//   than a tenth of their distance from the axis of the body (16 at most), each with its image, and doublets on the
//   lines of the section of the body, rising along the box, cancel what is left of the mean flow through the tube
//   far behind: every interference element down the tube would answer it otherwise. Measured far behind a box whose
//   chord loses a sixth, of its flow through the tube: 0.03 % left beside a circular tube (seven strips), 0.02 to
//   0.09 % beside elliptic tubes for a box near the tube, 0.3 to 0.4 % for a distant one (one strip).
//
// Doublets. A slender element, or an interference element, carries its strength as a spline of degree 2 along the
// stream (SupersonicLineDoublets::elementSpline) on the lines of its section; the strength of a slender element is
// known from its crossflow, as below Mach 1.
//
// The equation of an interference element is that of below Mach 1 (BodyInterference): the strength of the element
// is the strength of the section times the mean crossflow through the tube at its middle, of the boxes of the group
// with their images, of the other bodies and of the mirror of its own body; the doublets of the body itself are
// left out of the mean. Only the flows are those of above Mach 1.
// - The strength is that of the element, the coefficient of its spline, and not the value of the whole spline at
//   its middle, which mixes it with its two neighbours (an eighth of each): a spline whose coefficients are the
//   values at the middles follows a smooth strength to the second order of the length of the elements (Schoenberg,
//   as SupersonicLineDoublets), and an element that sees no flow, ahead of the Mach cones of the lifting surfaces,
//   carries nothing. Asked of the whole spline, the elements ahead took strengths of alternating signs, each 5.8
//   times smaller than the one behind it, in a flow where nothing acts ahead.
// - Another equation was tried and left: asking the doublets of the tube to cancel the mean crossflow with their
//   own supersonic flow (an equation of Volterra along the tube). On a circular tube it gave the same lifts within
//   1 %; on an elliptic tube its doublets along the larger axis grew without bound along the tube.
// - The flow of a box with its image, summed along the stream, is a plane flow whose image is exact: the mean
//   crossflow through the tube sums to nothing along the tube, and so do the couples of the interference elements
//   of a body, but for the error of reading the flow at one station an element. They move the lift along the body.
//
// Checked against the linearised supersonic flow about a cylinder with two wings, computed outside this repository
// by marching the wave equation of the plane across the stream (x / B is its time): on a polar grid about a circular
// section, in the elliptic coordinates of an elliptic one. Wings and cylinder at the same incidence, rectangular
// wings of chord 2a and span 2a from the side of the tube or from 1.5a, 24 × 24 boxes a wing, interference elements
// a / 4 long read at 24 angles. Lift over the dynamic pressure and the incidence, for a = 1, and its error.
// Circular section:
//     Mach    wings alone     wings from the tube: wings, body    wings from 1.5a: wings, body
//     1.118   13.81 (+8.8 %)  33.03 (−4.0 %), 13.04 (−1.6 %)      16.10 (+2.9 %), 3.04 (+4.5 %)
//     1.414   16.31 (+1.9 %)  31.23 (+2.4 %), 11.79 (+0.7 %)      19.49 (+2.7 %), 3.63 (+3.7 %)
//     2.236   12.23 (+1.9 %)  19.12 (+3.1 %),  7.32 (+4.0 %)      14.47 (+2.3 %), 2.70 (+3.0 %)
// The wings alone show what the panels miss by themselves. At Mach 1.118 the wings from the tube keep 4 % too little
// lift with finer boxes (32.95 with 40 × 40).
// Elliptic section of half-width a and half-height b, Mach 1.414 but where said:
//     b / a           wings from the tube: wings, body    wings from 1.5a: wings, body
//     0.5             27.79 (−4.5 %), 11.80 (−7.0 %)      18.84 (+2.0 %), 3.00 (+2.5 %)
//     0.8             30.01 (−0.4 %), 11.73 (−3.6 %)
//     1.25            31.74 (+3.4 %), 11.37 (+3.2 %)
//     2               30.94 (+2.5 %),  9.12 (+2.0 %)      19.63 (+3.0 %), 3.76 (+3.6 %)
//     0.5, Mach 1.118 36.32 (+6.1 %), 16.37 (+4.5 %)
//     0.5, Mach 2.236 18.78 (+1.6 %),  8.12 (+0.3 %)
//     2, Mach 1.118   37.02 (−0.3 %), 10.77 (−1.1 %)
//     2, Mach 2.236   18.14 (+1.7 %),  5.24 (+1.6 %)
// Tapered wings (chord 2a at the root, a at the tip, whose leading edge is a behind that of the root), Mach 1.414:
//     b / a           wings from the tube: wings, body    wings from 1.5a: wings, body
//     1               27.95 (+3.3 %), 10.43 (+3.6 %)      18.05 (+2.2 %), 3.29 (+3.3 %)
//     0.5             25.50 (−3.1 %), 10.47 (−5.2 %)      17.57 (+2.2 %), 2.74 (+3.4 %)
//     2               26.86 (+1.5 %),  7.76 (+1.5 %)
//
// Limits.
// - Where the lift comes on the body. The lift a box carries over is put at the station of the box, and the couples
//   of the interference elements move it; in the flow it comes with the waves. For the rectangular wings from the
//   circular tube at Mach 1.414 (16 × 16 boxes, elements a / 2 long), the lift of the body up to the station x
//   behind the leading edge of the wings (its forces up to there and twice the strength of its doublets there) is
//       x          0.25  0.75  1.25  1.75  2.25  2.75   3.25   3.75   4.25   5.25   6.25   7.75
//       solver     1.37  2.20  0.54  2.98  7.38  11.44  14.90  15.52  14.91  13.55  12.75  12.31
//       reference  0.03  0.66  2.28  4.80  7.93  10.75  12.73  13.88  14.34  14.10  13.36  12.45
//   within 5 % from two chords behind the leading edge on, and off by up to a fifth of the lift carried before:
//   the doublets answer a flow that changes over a length B·a as if it were plane. Taking from the reference the
//   pressure of the boxes and of their images on the tube, that is about twice too much while the wave of the wing
//   goes round the body. The centre of the whole lift of the body agrees: 0.94 a behind the leading edge with the
//   couples (24 × 24 boxes), for 0.96 in the reference (the lift up to 40 a behind).
// - A flat section with wings from its side: the wings and the body keep too little lift (−4.5 % and −7.0 % for
//   b / a = 0.5 above, −0.4 % and −3.6 % for 0.8), and the lift of the wings moves by 1.4 % with the boxes (8 to 24
//   a wing) and the length of the interference elements (a / 8 to a / 2). Wings away from the section, and tall
//   sections, are as accurate as the circle.
// - Near Mach 1 the wings from the tube keep 4 % too little lift, as above.
// - The slender elements keep the strength of the slender body theory (SupersonicLineDoublets).
// - Beside an elliptic tube the couples of the interference elements depend on the angles where the tube is read:
//   for the wings from 1.5a beside the section twice as high as wide, the centre of the lift of the body with its
//   couples moved between 0.78 a and 1.13 a with the boxes (8 and 16 a wing) and the elements (a / 2 and a / 4)
//   for 24 angles, between 0.86 a and 0.97 a for 72; beside the circular tube, between 0.88 a and 0.91 a for 24.
// - The image in an elliptic tube is some sixty lines of doublets a side of a box, twice for a box that is swept or
//   tapered: the cases above took 13 to 47 s where those of the circular tube took 1 to 2 s.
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
