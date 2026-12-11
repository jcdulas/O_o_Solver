#pragma once

#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/supersonic/ConstantPressurePanels.hpp"
#include "oos/aero/supersonic/SupersonicLineDoublets.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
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
// of a report: it joins the images of the subsonic method to lines of doublets and sheets of sources of the
// supersonic flow, and was checked against the linearised flow itself (below).
//
// What stays as below Mach 1. The forces of the slender body theory do not depend on the Mach number (Munk; Ward,
// "Supersonic flow past slender pointed bodies", Q. J. Mech. Appl. Math. 2, 1949): the forces of the slender
// elements are those of SlenderBodyTheory::forceTerms. So is the plane image of a box in the section of the tube
// (EllipseImage), which is the flow far behind it at any Mach number, and the lift a wing carries over to its body
// there.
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
// Slender elements. A slender element carries its strength as a spline of degree 2 along the stream
// (SupersonicLineDoublets::elementSpline) on the lines of its section; its strength is known from its crossflow, as
// below Mach 1.
//
// Interference elements. An interference element answers the flow through its tube by a sheet of sources on the wall
// of the tube (InterferenceSheet), whose strength along the stream is its spline and whose shape across it is that of
// the plane flow about the section; its unknown is still the doublet strength of that plane flow. Its equation: the
// mean flow through the tube at its middle (BodyInterference::tubePointsOf), of the boxes of the group with their
// images, of the other bodies, of the mirrors of its own body and of its own sheet, is nothing; the doublets of the
// slender elements of its own body are left out, as below Mach 1.
// - The sheet acts on the points of its own wall by its jump there, at once, for the strength of the element itself
//   (the coefficient of its spline, not the value of the whole spline at its middle, which mixes it with its two
//   neighbours: a spline whose coefficients are the values at the middles follows a smooth strength to the second
//   order of the length of the elements, Schoenberg, as SupersonicLineDoublets), and by its lines elsewhere. The
//   elements of its own sheet behind the element are left out of its equation, their copies in the mirrors are not:
//   an element that sees no flow, ahead of the Mach cones of the lifting surfaces, carries nothing.
// - Doublets on the axis were used first, with the strength of the plane answer to the mean flow at the middle of
//   each element. They reach the wall a length B·a behind their station: they answered a flow that changes along the
//   tube as if it were plane, about twice too strongly while the wave of a wing goes round the body. Asked to cancel
//   the mean flow with their own supersonic flow (an equation of Volterra along the tube), they gave the right lifts
//   on a circle, and grew without bound along an elliptic tube: to cancel the flow at the wall they had to come
//   before it.
//
// Loads (forceTerms). The lift of a body up to the station x is 2·q·∮ (φ / U)·(e·n) ds over its section, the
// linearised pressure −2·q·φ_x / U summed along it, read at the points of the middle of each interference element
// from the potential of the boxes with their images (ConstantPressurePanels::potentialSums), of the sheets of the
// tubes and of the slender elements of the other bodies (the doublets of its own slender elements are left out, as
// from its equation: the slender body theory gives their forces). It is nothing at the start of the tube and linear
// between the middles of its elements; each slender element takes the lift that comes along its length, with its
// moment about its middle. A body that goes on behind its tube takes, at the end of the tube, what the images still
// carry over far behind less what has come (BodyInterference::carriedForces); a body that ends with its tube does
// not: what has not reached it goes by. (Put at the end of a long tube, that remainder is mostly the error of reading
// the tube at its angles, about 1 % with 24, and it moved the centre of the lift of the body by half a radius.)
// Below Mach 1 the lift a box gives its body is put at the station of the box and the interference elements take
// couples; above Mach 1 that put the lift of a wing on its body by up to a fifth too early, and the loads depend on
// the Mach number: the trim builds an aerodynamic model for each Mach number above 1 when a body has a tube
// (trim::SideTable).
//
// Checked against the linearised supersonic flow about a cylinder with two wings, computed outside this repository
// by marching the wave equation of the plane across the stream (x / B is its time): on a polar grid about a circular
// section, in the elliptic coordinates of an elliptic one. Wings and cylinder at the same incidence, rectangular
// wings of chord 2a and span 2a from the side of the tube or from 1.5a, 24 × 24 boxes a wing, interference elements
// a / 4 long read at 24 angles. Lift over the dynamic pressure and the incidence, for a = 1, and its error.
// Circular section:
//     Mach    wings alone     wings from the tube: wings, body    wings from 1.5a: wings, body
//     1.118   13.81 (+8.8 %)  34.15 (−0.7 %), 13.25 (+0.1 %)      16.44 (+5.1 %), 3.08 (+6.2 %)
//     1.414   16.31 (+1.9 %)  30.94 (+1.5 %), 11.77 (+0.6 %)      19.42 (+2.4 %), 3.61 (+3.1 %)
//     2.236   12.23 (+1.9 %)  19.08 (+2.9 %),  7.33 (+4.1 %)      14.47 (+2.3 %), 2.70 (+3.1 %)
// The wings alone show what the panels miss by themselves.
// Elliptic section of half-width a and half-height b, Mach 1.414 but where said:
//     b / a           wings from the tube: wings, body    wings from 1.5a: wings, body
//     0.5             28.89 (−0.7 %), 12.36 (−2.6 %)      18.91 (+2.4 %), 3.03 (+3.4 %)
//     0.8             30.37 (+0.8 %), 12.13 (−0.3 %)
//     1.25            31.47 (+2.5 %), 11.29 (+2.5 %)
//     2               30.98 (+2.6 %),  9.20 (+2.9 %)      19.61 (+2.9 %), 3.76 (+3.6 %)
//     0.5, Mach 1.118 34.96 (+2.1 %), 15.90 (+1.5 %)
//     0.5, Mach 2.236 18.93 (+2.4 %),  8.35 (+3.2 %)
//     2, Mach 1.118   36.54 (−1.6 %), 10.74 (−1.4 %)
//     2, Mach 2.236   18.14 (+1.7 %),  5.28 (+2.3 %)
// Tapered wings (chord 2a at the root, a at the tip, whose leading edge is a behind that of the root), Mach 1.414:
//     b / a           wings from the tube: wings, body    wings from 1.5a: wings, body
//     1               27.64 (+2.2 %), 10.32 (+2.5 %)      18.03 (+2.0 %), 3.28 (+3.1 %)
//     0.5             26.31 (0.0 %), 11.00 (−0.5 %)       17.59 (+2.3 %), 2.75 (+3.8 %)
//     2               26.92 (+1.8 %),  7.84 (+2.5 %)
// With doublets on the axis and the lift of a box at its station, the wings from the tube kept 4 % too little lift
// at Mach 1.118, and those from the side of the flat section 4.5 % (and 7 % on the body).
// Where the lift comes on the body, for the rectangular wings from the circular tube at Mach 1.414 (16 × 16 boxes,
// interference elements a / 2 long, slender elements a / 4 long): the lift of the body up to the station x behind
// the leading edge of the wings, the forces of its slender elements up to there,
//       x          0.25  0.75  1.25  1.75  2.25  2.75   3.25   3.75   4.25   5.25   6.25   7.75
//       solver     0.04  0.67  2.56  5.22  8.18  10.88  12.86  13.89  14.33  14.14  13.43  12.53
//       reference  0.03  0.66  2.28  4.80  7.93  10.75  12.73  13.88  14.34  14.10  13.36  12.45
// within 3 % of the most the body carries (it was 1.37, 2.20, 0.54 and 2.98 up to 1.75 with the old method). The
// centre of the lift up to 40 a behind: 0.98 a behind the leading edge, for 0.96 a.
//
// Limits.
// - The densities of a sheet ring behind a change of the flow, with a period of about B·2a: the waves of the sheet
//   cross the inside of the section, where its flow means nothing; the flow outside does not ring. An element longer
//   than about B·a / 2 holds one value of that ringing, and the lift read on it is off: for a tube whose crossflow
//   comes on at once at Mach 2.24 (outside this repository), by 15 % on an element ten times longer than the one before
//   it, by up to 6 % on elements that grow by half from one to the next. The ringing does not depend on the number of
//   points of the section (24 to 96), and grows with shorter elements (far behind, the strengths spread by 11, 17
//   and 22 % about their mean for elements of a / 2, a / 4 and a / 8): it is that of the single layer itself. The
//   known cure is a layer of sources and doublets together (Burton and Miller, "The application of integral equation
//   methods to the numerical solution of some exterior boundary-value problems", Proc. R. Soc. A 323, 1971); not
//   done.
// - Near Mach 1 the wings away from the tube take 5 % too much lift, as the panels alone do.
// - The slender elements keep the strength of the slender body theory (SupersonicLineDoublets).
// - The image in an elliptic tube is some sixty lines of doublets a side of a box, twice for a box that is swept or
//   tapered: the cases above took 24 to 86 s where those of the circular tube took 2.4 to 3.7 s.
//
// Thread-safety: stateless.
class SupersonicBodies
{
public:
    // Adds to `images` the image of a box in the tube of a body (nothing when BodyInterference::imageOf gives none).
    // Throws what BodyInterference::imageOf throws.
    static void addImage(const AeroBox& box, const AeroBody& body, SupersonicImages& images);
    // The image of the lifting box `box` in the tubes of the bodies of the boxes and of their copies in the mirrors of
    // the keys (SlenderBodyTheory::mirrorsOf).
    [[nodiscard]] static SupersonicImages imagesOf(const AeroBoxes& boxes, std::size_t box, SymmetryKeys keys);
    // The points of the tube where the equation of each interference element reads the flow, with their weights
    // (BodyInterference::tubePointsOf), in the order of AeroBodies::interferenceDofs().
    [[nodiscard]] static std::vector<std::vector<TubePoint>> tubePoints(const AeroBoxes& boxes);
    // Fills the rows and the columns of the bodies in the normalwash factors `d` of the boxes: the columns of the
    // slender and of the interference elements in the rows of the lifting boxes and of the interference elements, and
    // the rows of the slender elements (their own normalwash). The columns of the lifting boxes are
    // ConstantPressurePanels'. Throws what InterferenceSheet::linesOf throws.
    static void fillBodyTerms(const AeroBoxes& boxes, const std::vector<std::vector<TubePoint>>& tubePoints,
                              double beta, SymmetryKeys keys, linalg::DenseMatrix& d, base::MemoryBudget& budget);
    // The loads the bodies take from the lifting surfaces at the Mach number `mach` (> 1), by the pressure on their
    // tubes (the class comment), as terms of the force map of SlenderBodyTheory::forceTerms, which they complete: in
    // place of BodyInterference::forceTerms above Mach 1. Throws what fillBodyTerms throws.
    [[nodiscard]] static std::vector<WeightTerm> forceTerms(const AeroBoxes& boxes, double mach, SymmetryKeys keys,
                                                            base::MemoryBudget& budget);
};

} // namespace oos::aero
