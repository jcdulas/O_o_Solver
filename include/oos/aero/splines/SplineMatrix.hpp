#pragma once
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/geometry/AeroReference.hpp"
#include "oos/aero/splines/BeamSpline.hpp"
#include "oos/aero/splines/FinitePlateSpline.hpp"
#include "oos/aero/splines/SurfaceSpline.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"

#include <cstdint>
#include <functional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace oos::aero
{

// The motion of a grid point: its translation and its rotation, in the basic system.
struct PointMotion
{
    base::Vec3 translation;
    base::Vec3 rotation;
};

// The plunge (along its normal) and slope (∂h/∂x, x the flow in the plane of the box) of each box at its aerodynamic
// grid point, the box center: the displacements of the aerodynamic k set (its T3 and −R2).
struct BoxMotion
{
    std::vector<double> plunge; // one per box
    std::vector<double> slope;  // one per box
};

// The interpolation between the structure and the boxes of a static aeroelastic model: the splines of the model
// (splinesTable, splineNodes, and the card tables of the splines and of the AeroBoxList), the matrix GKA.
// AeroSurfaceSpline and AeroSurfaceSplineBoxList work in the plane of their panel: the infinite plate spline (method
// InfinitePlateSpline or ThinPlateSpline: SurfaceSpline), the finite plate spline (FiniteSurfaceSpline:
// FinitePlateSpline) and, for an AeroSurfaceSplineBoxList, the radial interpolation (RigidSurfaceSpline, with its
// Wendland function: SurfaceSpline). AeroBeamSpline and AeroBeamSplineBoxList (BeamSpline) work along the y axis of
// their CID projected in that plane. Each spline moves its boxes (usage Displacement or Both) from the translation
// normal to the plane (and, for a beam, the rotations about the in-plane axes) of its structural points, and gives the
// aerodynamic loads of its boxes (usage Force or Both) to them by the transpose: a force F along the normal of a box
// at its force point is the load (F, F (x_f − x_c)) on its plunge and slope at its center, so that the virtual work of
// the box loads equals that of the structural loads. As the splines reproduce the rigid motions exactly, the
// structural loads have the resultant of the box loads.
//
// The elements of a slender body (AeroBoxes: a box per degree of freedom) are splined as boxes are: a beam spline on
// them runs along the body, whatever the system of its card, and a body that moves along z and y takes two splines
// from one card, one for each direction.
//
// Two cards write their structural degrees of freedom themselves. An AeroSplineEquation gives one component of one
// box, its plunge (component 3) or its rotation about its span (component 5, minus the slope), as a combination of
// components of grid points in their displacement systems; a box may have one equation for each. An AeroRigidSpline
// moves its boxes as the rigid body that six components of grid points hold.
//
// Refused (UnsupportedCardError): AeroFiniteSurfaceSpline, AeroFiniteBeamSpline, AeroUserSpline. A box moved by two
// splines, or loaded by two, is a SolverError (a box is splined once), as is a beam spline whose CID is a cylindrical
// or spherical system (its axis is the y axis of a rectangular one).
//
// Thread-safety: immutable. Ownership: owns its matrices (budgeted: each spline's boxes × its unknowns); borrows the
// boxes.
class SplineMatrix
{
public:
    // One spline: its boxes (indices into AeroBoxes) and its structural unknowns, each a grid point, a unit direction
    // in the aerodynamic frame and whether it is a translation or a rotation; `matrix` gives the plunge (row 2b) and
    // slope (row 2b + 1) of its b-th box for unit unknowns.
    struct Spline
    {
        std::int32_t elementId = 0;
        std::string card;
        bool movesBoxes = true;               // usage Displacement or Both
        bool loadsStructure = true;           // usage Force or Both
        std::vector<std::size_t> boxes;       // bounded by the boxes of the spline
        std::vector<std::int32_t> nodes;      // the grid point of each unknown
        std::vector<base::Vec3> directions;   // in the aerodynamic frame
        std::vector<std::uint8_t> isRotation; // per unknown
        std::unique_ptr<SurfaceSpline::Geometry> geometry;
        std::unique_ptr<BeamSpline::Geometry> beamGeometry;
        base::Vec3 xAxis, yAxis;
        double alongX = 1, alongY = 0;
        linalg::DenseMatrix matrix; // 2 · boxes × unknowns
    };

    // Throws SolverError for a spline without boxes or structural points, a point that is not a grid point, a box
    // splined twice; UnsupportedCardError for the methods and cards above.
    SplineMatrix(const input::ModelSnapshot& snapshot, const AeroReference& reference, const AeroBoxes& boxes,
                 base::MemoryBudget& budget, bool keepGeometry = false);
    using Velocity = std::function<base::Vec3(std::int32_t)>;
    [[nodiscard]] SplineMatrix derivative(const Velocity& velocity, base::MemoryBudget& budget) const;

    [[nodiscard]] const std::vector<Spline>& splines() const noexcept { return m_splines; }

    // The plunge and slope of every box for the motions of the grid points (`motionOf(nodeId)`; the boxes no spline
    // moves stay at 0).
    [[nodiscard]] BoxMotion boxMotion(const std::function<PointMotion(std::int32_t)>& motionOf) const;

    // The forces and moments at the grid points (basic system) of forces along the normals of the boxes at their force
    // points (`boxForces`: one per box), by the splines that load the structure; (grid point, force, moment) in the
    // order of the splines and their unknowns, a grid point repeated when several splines load it.
    struct PointLoad
    {
        std::int32_t nodeId = 0;
        base::Vec3 force;
        base::Vec3 moment;
    };
    [[nodiscard]] std::vector<PointLoad> structuralLoads(std::span<const double> boxForces) const;
    // The same for loads at the centers of the boxes (the k set: `centerForces` along the normals, `centerMoments`
    // working in the slopes, one of each per box), as a weighting of the theoretical forces gives them
    // (aero::ForceWeighting).
    [[nodiscard]] std::vector<PointLoad> structuralLoads(std::span<const double> centerForces,
                                                         std::span<const double> centerMoments) const;
    // The loads whose work on any motion of the grid points is Σ_j weights_j·slope_j, slope_j the slope boxMotion gives
    // box j: the transpose of the slope rows of the splines that move the boxes (one weight per box).
    [[nodiscard]] std::vector<PointLoad> slopeLoads(std::span<const double> weights) const;

private:
    SplineMatrix(const AeroBoxes& boxes, const AeroReference& reference) : m_boxes(&boxes), m_reference(reference) {}
    // The load `load` on the unknown `unknown` of a spline, as a force or a moment at its grid point (basic system).
    [[nodiscard]] PointLoad pointLoadOf(const Spline& spline, std::size_t unknown, double load) const;
    const AeroBoxes* m_boxes;
    AeroReference m_reference;
    std::vector<Spline> m_splines; // bounded by the SPLINE cards
};

} // namespace oos::aero
