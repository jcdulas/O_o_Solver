#pragma once

#include "oos/aero/geometry/AeroBodies.hpp"
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/trim/ForceWeighting.hpp"
#include "oos/base/math/Vec3.hpp"

#include <optional>
#include <vector>

namespace oos::aero
{

// The image of the horseshoe vortex of a box in the interference tube of a body: a horseshoe from `start` to `end`
// whose circulation is the opposite of the box's.
struct VortexImage
{
    base::Vec3 start;
    base::Vec3 end;
};

// One point of the mid section of an interference element where the flow through the tube is read: the outward
// normal of the tube there, and the weight of the flow along that normal in the mean crossflow of the element.
struct TubePoint
{
    base::Vec3 point;
    base::Vec3 normal;
    double weight = 0.0;
};

// The effect of the lifting surfaces on the bodies of their interference group, by the method of images, after
// Giesing, Kalman and Rodden, "Subsonic unsteady aerodynamics for general configurations", AFFDL-TR-71-5, part II
// volume I (1971), sections 2.5 and 2.6, and the NASTRAN Theoretical Manual (NASA SP-221), section 17.5.2, at zero
// frequency. What is written below is derived here from the vortices and the doublets themselves.
//
// The body is seen by the lifting surfaces as its interference tube, a circular cylinder of radius a about its axis.
//
// Images. No flow crosses a circle when each vortex of strength Γ outside it, at the distance ρ from the center, has
// an image of strength −Γ inside at a²/ρ on the same radius (the circle theorem of Milne-Thomson; a third vortex at
// the center is the same for the two legs of a horseshoe, with opposite signs, and drops out). The image of the
// horseshoe of a box is so the horseshoe between the images of its two ends, at the same stations x, with the
// opposite circulation. Far behind the box the flow is plane, and the images alone close the tube. An end on the tube
// is its own image: the leg of the box and that of its image cancel, the surface ends on the body. An end inside the
// tube has no image: it is refused.
//
// Interference elements. Near the bound vortices the flow is not plane, and the images leave a flow through the tube.
// Its mean along z, read at the points of the mid section of each interference element (at the angles θ of the
// AeroBodyProp2, with the outward normal (0, cos θ, sin θ)),
//     ε = Σ v_n·sin θ·Δθ / Σ sin² θ·Δθ   (cos θ in place of sin θ along y),
// is the crossflow angle a uniform crossflow would give at these points. The element answers it as a slender element
// answers its own crossflow, by a line of doublets of strength μ = 2π·a²·ε on the axis (SlenderBodyTheory), which is
// an unknown of the lattice with the equation
//     μ / (2π·a²) − ε(boxes and their images, other bodies) = 0.
// The doublets of the body itself are left out of its own mean, as in the reports: those of one section close the
// tube there, those of the next ones are the slender approximation.
//
// Forces on the body (the theorem of Lagally: the force on a body is that on the singularities inside it). The bound
// vortex of an image, of circulation −Γ along l', takes the force of Kutta and Joukowski ρ·U·(−Γ)·(x × l'): with the
// force F = ρ·U·Γ·A/c of the box (area A, chord c),
//     F_z = −(c/A)·l'_y·F,    F_y = +(c/A)·l'_z·F,
// at the station of the bound vortex. For a wing from y1 to y2 beside a body on the x axis the total is
// ρ·U·Γ·(a²/y1 − a²/y2): the lift a wing carries over to its body (Lennertz, "Beitrag zur theoretischen Behandlung
// des gegenseitigen Einflusses von Tragfläche und Rumpf", ZAMM 7, 1927).
// A doublet in a stream takes no force but a moment: an interference element of length Δx takes the couple of the
// forces +2·q·μ at its leading end and −2·q·μ at its trailing end, the moment −2·q·μ·Δx on the slope. It is the force
// 2·q·dμ/dx per unit length of a cylinder at rest in a crossflow that changes along it, its added mass and the fluid
// it displaces (Taylor, "The forces on a body placed in a curved or converging stream of fluid", Proc. R. Soc. A 120,
// 1928); the doublets of a slender element, which answer the motion of the body itself, take half of it (Munk).
//
// Half models: a body on the plane of symmetry is whole in the model, and takes the images of the boxes and of their
// mirrors; as the model carries half of the configuration, its loads are halved (SlenderBodyTheory::forceTerms).
//
// Not computed: the tubes whose section is not a circle (the images are those of a circle), and the bodies without
// interference elements or without their angles. Such a body keeps its own forces and its effect on the lifting
// surfaces (AeroBody::hasInterference).
//
// Thread-safety: stateless.
class BodyInterference
{
public:
    // An end of a box nearer to the axis than the radius by less than this share of it is on the tube.
    static constexpr double ON_TUBE_RATIO = 1.0e-6;

    // The image of the box in the tube of the body, or nothing when the body takes no image of it: another
    // interference group, a tube that is not computed, a bound vortex ahead of the tube or behind it. Throws
    // SolverError for an end of the bound vortex inside the tube.
    [[nodiscard]] static std::optional<VortexImage> imageOf(const AeroBox& box, const AeroBody& body);
    // The points of the mid section of the interference element of `dof` with their weights in its mean crossflow.
    // Throws SolverError when the angles of the element do not see the flow along the direction of `dof`.
    [[nodiscard]] static std::vector<TubePoint> tubePointsOf(const AeroBody& body, const InterferenceDof& dof);
    // The crossflow angle a unit doublet strength of the element answers: 1 / (2π·a²).
    [[nodiscard]] static double crossflowOfUnitStrength(const AeroBody& body, const InterferenceDof& dof);
    // The loads of the bodies from the forces of the boxes (through their images) and from the doublet strengths of
    // the interference elements, as terms of the force map of SlenderBodyTheory::forceTerms, which they complete.
    [[nodiscard]] static std::vector<WeightTerm> forceTerms(const AeroBoxes& boxes, int symmetryXz);
};

} // namespace oos::aero
