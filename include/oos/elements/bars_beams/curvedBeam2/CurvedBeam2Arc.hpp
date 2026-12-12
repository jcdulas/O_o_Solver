#pragma once

// The circular arc of a CurvedBeam2 and its formulation (docs/curved-beam.md):
//
// - the arc from the grid points A and B, the orientation vector v and the geometry option GEOM of the card: 1 the
//   centre of curvature on the line from A along v; 2 the tangent at A along v; 3 the bend radius RB of the property,
//   v on the side of the chord AB opposite the centre; 4 the arc angle THETAB of the property, the same side rule;
// - the axes of a section at the angle φ from A: x along the arc (from A to B), y radial outward, z = x × y, normal to
//   the plane of the arc;
// - the flexibility of the arc as a cantilever clamped at A: ∫ sᵀ C s R dφ over the arc, s the section forces
//   (axial N, shears V1 radial and V2 normal, torque T, moments M1 about z and M2 about y) of a unit load at B, C the
//   compliances 1/EA, 1/(K1 G A), 1/(K2 G A), 1/GJ, 1/(E A e R), 1/EI2 (a shear factor K of 0: no shear flexibility)
//   with the coupling −1/(E A R) of N and M1: the strain energy of a bar with a circular axis (Timoshenko, Strength
//   of Materials, part I, chapter 12), e the offset of the neutral axis below, 1/(E A e R) = 1/EI1 with its default;
//   its inverse is the stiffness of B relative to A, carried to both ends by the rigid motion of the arc
//   (Przemieniecki, Theory of Matrix Structural Analysis, chapter 6, the flexibility method);
// - the section forces at the two ends from the load at B, and the normal stresses of the points C, D, E, F of the
//   section (y radial, z normal) by the curved-beam theory of Winkler and Bach: σ = N/A − M1 (y + e) / (A e (R + y))
//   − M2 z / I2, e the offset of the neutral axis towards the centre (DELTAN, or I1 / (A R) when blank), y + e the
//   distance of the point from it (Timoshenko, Strength of Materials, part I, chapter 12); a point with y = 0 takes no
//   bending in the plane, and the signs of M2 z and of the shear V2 are those the files of the format give.

#include "oos/base/math/MatN.hpp"
#include "oos/base/math/Vec3.hpp"

#include <array>
#include <optional>

namespace oos::elements
{

// The arc of an element: its centre, radius and angle, the unit vector u from the centre to A, the tangent w at A
// (towards B) and the normal k = w × u of its plane.
struct CurvedBeamArc
{
    base::Vec3 positionA;
    base::Vec3 positionB;
    base::Vec3 centre;
    double radius = 0.0;
    double angle = 0.0; // radians, 0 < angle < 2π
    base::Vec3 u;
    base::Vec3 w;
    base::Vec3 normal;

    [[nodiscard]] double length() const noexcept { return radius * angle; }
    // The point, the tangent (x), the radial outward direction (y) of the section at the angle φ from A.
    [[nodiscard]] base::Vec3 pointAt(double phi) const;
    [[nodiscard]] base::Vec3 tangentAt(double phi) const;
    [[nodiscard]] base::Vec3 radialAt(double phi) const;
};

// What the arc of a card needs, and why it can have none.
enum class ArcProblem : unsigned char
{
    None,
    UnknownOption,  // GEOM not 1 to 4
    NoPlane,        // v along the chord AB (or zero): no plane
    NoCentre,       // GEOM 1, 2: v that gives no centre equidistant from A and B
    MissingRadius,  // GEOM 3 without RB
    RadiusTooSmall, // RB below half the chord
    MissingAngle,   // GEOM 4 without THETAB
    InvalidAngle    // THETAB not in (0, 360)
};

struct ArcResolution
{
    std::optional<CurvedBeamArc> arc;
    ArcProblem problem = ArcProblem::None;
};

// The arc of the card: A, B and v in basic; `bendRadius` (RB) and `arcAngle` (THETAB, degrees) of the property when
// given.
[[nodiscard]] ArcResolution curvedBeamArc(base::Vec3 positionA, base::Vec3 positionB, base::Vec3 orientation,
                                          int geometryOption, std::optional<double> bendRadius,
                                          std::optional<double> arcAngle);

// The section of a curved beam: the constants of its PBEND and of the IsoMat.
struct CurvedBeamSection
{
    double area = 0.0;
    double inertia1 = 0.0; // in the plane of the arc (about z)
    double inertia2 = 0.0; // out of the plane (about y)
    double torsion = 0.0;
    double shearFactor1 = 0.0; // K1, K2: 0 for no shear flexibility
    double shearFactor2 = 0.0;
    double youngModulus = 0.0;
    double shearModulus = 0.0;
    double density = 0.0;
    double nonStructuralMass = 0.0; // per unit length
    double neutralAxisOffset = 0.0; // e: DELTAN, or I1 / (A R)
    double tensionLimit = 0.0;      // ST, SC of the IsoMat: the margins of safety
    double compressionLimit = 0.0;
    std::array<double, 8> stressPoints{}; // C1 C2 D1 D2 E1 E2 F1 F2: (y, z) of each point
};

// The flexibility (6 × 6) of B relative to A clamped, in basic: the displacement and rotation of B under a force and
// a moment at B.
[[nodiscard]] base::MatN<6> arcFlexibility(const CurvedBeamArc& arc, const CurvedBeamSection& section);

// The stiffness (12 × 12) in basic, on the DOFs (u_A, θ_A, u_B, θ_B).
[[nodiscard]] base::MatN<12> arcStiffness(const CurvedBeamArc& arc, const CurvedBeamSection& section);

// The load (force, moment; in basic, at B) the element takes at B under the displacements d (u_A, θ_A, u_B, θ_B in
// basic): D (d_B − G d_A), D the stiffness of B relative to A, G the rigid motion of the arc.
[[nodiscard]] std::array<double, 6> arcLoadAtB(const CurvedBeamArc& arc, const CurvedBeamSection& section,
                                               const std::array<double, 12>& displacements);

// The section forces at an angle φ under the load at B, in the axes of the section.
struct ArcSectionForces
{
    double moment1 = 0.0; // about z: in the plane of the arc
    double moment2 = 0.0; // about y: out of the plane
    double shear1 = 0.0;  // along y: radial
    double shear2 = 0.0;  // along −z: normal, with the sign the files of the format give it
    double axial = 0.0;
    double torque = 0.0;
};
[[nodiscard]] ArcSectionForces arcSectionForces(const CurvedBeamArc& arc, const std::array<double, 6>& loadAtB,
                                                double phi);

// The normal stresses of the points C, D, E, F of the section under its forces (Winkler and Bach).
[[nodiscard]] std::array<double, 4> arcPointStresses(const CurvedBeamArc& arc, const CurvedBeamSection& section,
                                                     const ArcSectionForces& forces);

} // namespace oos::elements
