#pragma once

#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/geometry/PlaneMirrors.hpp"
#include "oos/aero/trim/ForceWeighting.hpp"
#include "oos/base/math/Vec3.hpp"

#include <cstddef>
#include <optional>
#include <vector>

namespace oos::aero
{

// A horseshoe vortex of the image of a box in the interference tube of a body: from `start` to `end`, with
// `circulation` times the circulation of the box.
struct ImageVortex
{
    base::Vec3 start;
    base::Vec3 end;
    double circulation = 0.0;
};

// A line of doublets of the image of a box: along the flow from `start` downstream without end, of the strengths
// `alongY` and `alongZ` per unit length for a unit circulation of the box (SlenderBodyTheory::trailingLineVelocity).
// `leg` is the leg of the horseshoe it is the image of: 0 from the start of the bound vortex, 1 from its end (0 for
// the lines of the two legs summed).
struct ImageDoublets
{
    base::Vec3 start;
    double alongY = 0.0;
    double alongZ = 0.0;
    std::size_t leg = 0;
};

// The image of the horseshoe vortex of a box in the interference tube of a body.
struct BoxImage
{
    std::vector<ImageVortex> vortices;   // one for a circular tube; bounded by EllipseImage::MOST_NODES
    std::vector<ImageDoublets> doublets; // none for a circular tube; bounded by twice EllipseImage::MOST_NODES
    // The bound vortex that takes the force of the whole image, with the opposite of the circulation of the box.
    base::Vec3 forceStart;
    base::Vec3 forceEnd;
};

// One point of the mid section of an interference element where the flow through the tube is read: the outward
// normal of the tube there, and the weight of the flow along that normal in the mean crossflow of the element.
struct TubePoint
{
    base::Vec3 point;
    base::Vec3 normal;
    double weight = 0.0;
    double arc = 0.0;       // the length of the section the point stands for (half the way to its two neighbours)
    double curvature = 0.0; // of the section at the point
};

// The effect of the lifting surfaces on the bodies of their interference group, by the method of images, after
// Giesing, Kalman and Rodden, "Subsonic unsteady aerodynamics for general configurations", AFFDL-TR-71-5, part II
// volume I (1971), sections 2.5 and 2.6, and the NASTRAN Theoretical Manual (NASA SP-221), section 17.5.2, at zero
// frequency. What is written below is derived here from the vortices and the doublets themselves.
//
// The body is seen by the lifting surfaces as its interference tube, a cylinder about its axis whose section is a
// circle of radius a, or an ellipse of half-width a and half-height b = AR·a.
//
// Images in a circle. No flow crosses a circle when each vortex of strength Γ outside it, at the distance ρ from the
// center, has an image of strength −Γ inside at a²/ρ on the same radius (the circle theorem of Milne-Thomson; a third
// vortex at the center is the same for the two legs of a horseshoe, with opposite signs, and drops out). The image of
// the horseshoe of a box is so the horseshoe between the images of its two ends, at the same stations x, with the
// opposite circulation. Far behind the box the flow is plane, and the images alone close the tube. An end on the tube
// is its own image: the leg of the box and that of its image cancel, the surface ends on the body. An end inside the
// tube has no image: it is refused.
//
// Images in an ellipse (EllipseImage, which maps the ellipse to a circle). The image of a leg is a vortex at a point
// of the section when the leg is near the tube, with doublets on a contour around the foci for the rest of the plane
// flow; the image vortex of a leg far from the tube is not at a point, and is spread over the nodes of the contour.
// The image of a box is then
// - the horseshoe between the image points of its two legs when both have one; when one has none, the horseshoes from
//   the image point of the other to each node, which share the circulation; when none has one, no horseshoe (the two
//   spread vortices cancel);
// - a line of doublets from each node downstream, from the station of each leg (the lines of the two legs of a
//   bound vortex across the flow are the same, and are summed).
// Far behind the box the tube is closed as the plane image closes the ellipse.
//
// Interference elements. Near the bound vortices the flow is not plane, and the images leave a flow through the tube.
// Each interference element answers it as a slender element answers its own crossflow, by the doublets of its section
// (SlenderBodyTheory) with a strength μ that is an unknown of the lattice. The doublets a flow v_n through a section
// asks for are those of its moment ∮ v_n·z·ds along z (the potential of the section in a unit crossflow is
// proportional to z on it): read at the points (a·cos θ, b·sin θ) of the mid section of the element, at the angles θ
// of the AeroBodyProp2, where the arc is ds = √(a²·sin² θ + b²·cos² θ)·dθ and the outward normal is along
// (b·cos θ, a·sin θ),
//     ε = Σ v_n·sin θ·(ds/dθ)·Δθ / (a·Σ sin² θ·Δθ)   (cos θ and b in place of sin θ and a along y)
// is the crossflow angle a uniform crossflow would give at these points, and the equation of the element is
//     μ / (π·(1 + AR)·a²) − ε(boxes and their images, other bodies) = 0   (π·AR·(1 + AR)·a² along y).
// For a circle, ε = Σ v_n·sin θ·Δθ / Σ sin² θ·Δθ and μ = 2π·a²·ε.
// The doublets of the body itself are left out of its own mean, as in the reports: those of one section close the
// tube there, those of the next ones are the slender approximation.
//
// Forces on the body (the theorem of Lagally: the force on a body is that on the singularities inside it). The bound
// vortex of an image, of circulation −Γ along l', takes the force of Kutta and Joukowski ρ·U·(−Γ)·(x × l'): with the
// force F = ρ·U·Γ·A/c of the box (area A, chord c),
//     F_z = −(c/A)·l'_y·F,    F_y = +(c/A)·l'_z·F,
// at the station of the bound vortex. For a wing from y1 to y2 beside a body on the x axis the total is
// ρ·U·Γ·(a²/y1 − a²/y2): the lift a wing carries over to its body (Lennertz, "Beitrag zur theoretischen Behandlung
// des gegenseitigen Einflusses von Tragfläche und Rumpf", ZAMM 7, 1927). In an ellipse the force of the whole image,
// horseshoes and doublets, is that of the plane flow far behind (the pressure of the linearised flow summed along
// the tube): l' is the line between the force points of the two legs (EllipseImage), and a wing from y1 to y2 on the
// axis of the width of the section carries over ρ·U·Γ·(e(y1) − e(y2)) with e(y) = a·(a + b) / (y + √(y² − a² + b²)).
// A doublet in a stream takes no force but a moment: an interference element of length Δx takes the couple of the
// forces +2·q·μ at its leading end and −2·q·μ at its trailing end, the moment −2·q·μ·Δx on the slope. It is the force
// 2·q·dμ/dx per unit length of a cylinder at rest in a crossflow that changes along it, its added mass and the fluid
// it displaces (Taylor, "The forces on a body placed in a curved or converging stream of fluid", Proc. R. Soc. A 120,
// 1928); the doublets of a slender element, which answer the motion of the body itself, take half of it (Munk). The
// factor is the same for an ellipse: its added mass and the fluid it displaces are ρ·μ / ε along both axes.
// Above Mach 1 the loads of a body come instead by the pressure on its tube (SupersonicBodies::forceTerms), the
// forces of the images in the plane flow far behind closing them (carriedForces).
//
// Half and quarter models: the configuration is the model with its mirrors in the planes of symmetry (PlaneMirrors),
// and each box has an image in every body of it, the copies of the bodies in the mirrors included. The image of a box
// in a copy acts on the model with its own mirrors, which are the images of the mirrors of the box in the body; the
// body takes their forces. A body on a plane of symmetry is its own copy there: it is whole in the model, takes the
// images of the boxes and of their mirrors, and the model carries half of its loads (SlenderBodyTheory::loadShareOf).
//
// Not computed: the bodies without interference elements or without their angles. Such a body keeps its own forces
// and its effect on the lifting surfaces (AeroBody::hasInterference).
//
// Thread-safety: stateless.
class BodyInterference
{
public:
    // An end of a box inside the tube by less than this share of its section is on the tube.
    static constexpr double ON_TUBE_RATIO = 1.0e-6;

    // The image of the box in the tube of the body, or nothing when the body takes no image of it: another
    // interference group, a tube that is not computed, a bound vortex ahead of the tube or behind it. With
    // `legsApart` the lines of doublets of the two legs are never summed (SupersonicBodies, where the strength of a
    // line follows the chord of its side). Throws SolverError for an end of the bound vortex inside the tube.
    [[nodiscard]] static std::optional<BoxImage> imageOf(const AeroBox& box, const AeroBody& body,
                                                         bool legsApart = false);
    // The points of the mid section of the interference element of `dof` with their weights in its mean crossflow.
    // Throws SolverError when the angles of the element do not see the flow along the direction of `dof`.
    [[nodiscard]] static std::vector<TubePoint> tubePointsOf(const AeroBody& body, const InterferenceDof& dof);
    // The crossflow angle a unit doublet strength of the element answers: 1 / (2π·a²) for a circle.
    [[nodiscard]] static double crossflowOfUnitStrength(const AeroBody& body, const InterferenceDof& dof);
    // The force the images of a lifting box give a body (the bound vortex of each image, class comment), per unit
    // force of the box, at the station of the image: along y and along z, in the model, the images of the mirrors of
    // the box included and times the share of the loads of the body the model carries (SlenderBodyTheory::loadShareOf).
    struct CarriedForce
    {
        std::size_t body = 0;
        std::size_t box = 0;
        double x = 0.0;
        double alongY = 0.0;
        double alongZ = 0.0;
    };
    [[nodiscard]] static std::vector<CarriedForce> carriedForces(const AeroBoxes& boxes, SymmetryKeys keys);
    // The loads of the bodies below Mach 1 from the forces of the boxes (through their images) and from the doublet
    // strengths of the interference elements, as terms of the force map of SlenderBodyTheory::forceTerms, which they
    // complete (above Mach 1: SupersonicBodies::forceTerms).
    [[nodiscard]] static std::vector<WeightTerm> forceTerms(const AeroBoxes& boxes, SymmetryKeys keys);
};

} // namespace oos::aero
