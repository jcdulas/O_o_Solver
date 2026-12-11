#pragma once

#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/geometry/AeroReference.hpp"
#include "oos/aero/splines/SplineMatrix.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/math/Vec3.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace oos::output
{

// A MonitorDisplacement as O_o_Model gives it (aeroMonitorPointsTable, kind "displacement"): its component resolved
// to grid points or to boxes as for a MonitorIntegratedLoad1.
struct MonitorDisplacementDefinition
{
    static constexpr std::int32_t DEFAULT_SAMPLED_COMPONENTS = 123;

    std::string name;
    std::string label;
    std::string component;         // the AeroComponent or AeroComponentUnion
    std::int32_t axes = 123456;    // AXES: the components (1 to 6) the point reports
    bool isAerodynamic = false;    // boxes or grid points
    std::vector<std::int32_t> ids; // the box or grid point IDs of the component
    std::int32_t positionFrameId = 0;
    base::Vec3 pointInPositionFrame; // X, Y, Z
    std::int32_t displacementFrameId = 0;
    // INDDOF: the components (digits 1 to 6) of the grid points that the point follows. A box has two: 3, its plunge
    // along its normal, and 5, its rotation about its spanwise axis (minus its slope); the other digits take nothing
    // of a box.
    std::int32_t sampledComponents = DEFAULT_SAMPLED_COMPONENTS;
};

// The displacement of a MonitorDisplacement: the motion of a virtual point that follows its component as the reference
// point of a RigidInterpolation follows its legs. The rigid motion (t, θ) of the point is the weighted least-squares
// fit of the sampled components of the grid points (or of the boxes):
//
//   min Σ_i w_i·(s_i·(t, θ) − v_i)²,  s_i the row of sample i over the rigid motion (a translation along the unit
//   direction a at the arm r from the point: (a, r × a); a rotation about a: (0, a)), v_i its value,
//
// with the weights of the RigidInterpolation of this solver (assembly::RigidElementEquations): 1 on the translations
// and Lc² on the rotations, Lc the mean distance of the sampled points to the virtual point. A direction of the motion
// that the samples do not fix (one grid point, points on a line, boxes that only plunge) leaves the components of the
// output it reaches undetermined: they are NaN, and `isDetermined` says so. The motion is given along and about the
// axes of CD.
//
// The boxes move with the structure through the splines: their plunge at their aerodynamic grid point (the box center)
// and their slope (aero::BoxMotion), the elastic motion of the trimmed structure, without the rigid-body variables.
//
// Thread-safety: immutable. Ownership: owns its data.
class MonitorDisplacementPoint
{
public:
    // The point of `definition` in the frames of the snapshot. Throws SolverError for a CP or CD the snapshot does not
    // have, or that is not rectangular, and for an ID its component names that the model does not have.
    MonitorDisplacementPoint(const MonitorDisplacementDefinition& definition, const input::ModelSnapshot& snapshot,
                             const assembly::DofMap& dofMap, const aero::AeroReference& reference,
                             const aero::AeroBoxes& boxes);

    [[nodiscard]] const MonitorDisplacementDefinition& definition() const noexcept { return m_definition; }
    // Whether component c (0 to 5: T1, T2, T3, R1, R2, R3 of CD) is among AXES.
    [[nodiscard]] bool reports(std::size_t component) const noexcept { return m_isReported[component]; }
    // Whether the samples fix component c.
    [[nodiscard]] bool isDetermined(std::size_t component) const noexcept { return m_isDetermined[component]; }

    // The six displacements of g-set displacements (a structural component).
    [[nodiscard]] std::array<double, 6> displacementsOf(std::span<const double> displacementsG) const;
    // The six displacements of the motion of the boxes (an aerodynamic component).
    [[nodiscard]] std::array<double, 6> displacementsOf(const aero::BoxMotion& motion) const;

private:
    // What a sample reads: a DOF of the g set, the plunge of a box, or its rotation about its spanwise axis.
    enum class SampleSource
    {
        GridDof,
        BoxPlunge,
        BoxRotation
    };
    struct Sample
    {
        SampleSource source = SampleSource::GridDof;
        std::size_t index = 0;                // the g-set DOF or the box
        std::array<double, 6> coefficients{}; // its part in the six outputs
    };
    // Σ_i coefficients_i·valueOf(sample i), NaN on the components the samples do not fix.
    template <typename ValueOf>
    [[nodiscard]] std::array<double, 6> combine(ValueOf valueOf) const;

    MonitorDisplacementDefinition m_definition;
    std::array<bool, 6> m_isReported{};
    std::array<bool, 6> m_isDetermined{};
    std::vector<Sample> m_samples; // bounded by the sampled components of the component's points
};

} // namespace oos::output
