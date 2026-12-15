#pragma once

// The structure of a static aeroelastic trim in the space of the boxes, shared by TrimSolution (the trim) and
// TrimLinearisation (its design derivatives): the l-set map, the slopes and resultants of the boxes, the
// support modes, the full and condensed structures, the flexibility in the space of the boxes and the factors of the
// pressures. An internal header of solutions/sol144 (included by its sources only).

#include "oos/aero/dlm/DoubletLatticeSteady.hpp"
#include "oos/aero/geometry/AeroBoxes.hpp"
#include "oos/aero/geometry/AeroReference.hpp"
#include "oos/aero/outputs/HingeMoments.hpp"
#include "oos/aero/splines/SplineMatrix.hpp"
#include "oos/aero/trim/ForceWeighting.hpp"
#include "oos/aero/trim/ReferenceCoefficients.hpp"
#include "oos/aero/trim/TrimCorrections.hpp"
#include "oos/aero/trim/TrimSystem.hpp"
#include "oos/aero/trim/TrimVariables.hpp"
#include "oos/aero/trim/UserVectors.hpp"
#include "oos/assembly/assemble/MassAssembler.hpp"
#include "oos/assembly/assemble/NonStructuralMassShares.hpp"
#include "oos/assembly/assemble/ParamLookup.hpp"
#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/assembly/constraints/SpcSet.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/assembly/dofs/DofSets.hpp"
#include "oos/assembly/loads/LoadVectorBuilder.hpp"
#include "oos/assembly/relief/InertiaRelief.hpp"
#include "oos/assembly/relief/RigidBodyModes.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/OperationCancelledError.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/elements/core/SnapshotIndex.hpp"
#include "oos/linalg/dense/DenseKernels.hpp"
#include "oos/linalg/dense/DenseLu.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/output/arrays/ElementResultBuilder.hpp"
#include "oos/output/arrays/NodalResultBuilder.hpp"
#include "oos/output/arrays/OutputPlan.hpp"
#include "oos/output/arrays/StiffnessRecovery.hpp"
#include "oos/output/monitors/ChordStripCoefficients.hpp"
#include "oos/output/monitors/MonitorDisplacementPoint.hpp"
#include "oos/output/monitors/MonitorPoint1.hpp"
#include "oos/output/volume/OutputVolumeEstimate.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"
#include "oos/solutions/common/ConstrainedSystem.hpp"
#include "oos/solutions/common/FsetSolver.hpp"
#include "oos/solutions/common/RunCatalog.hpp"
#include "oos/solutions/common/RunChecks.hpp"
#include "oos/solutions/sol101/StaticSubcases.hpp"
#include "oos/solutions/sol144/TrimLinearisation.hpp"
#include "oos/solutions/sol144/TrimSolution.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace oos::solutions::trim
{

// The boxes whose structural solves are made together: the right-hand sides of one call of FsetSolver::solve (the
// l set × this many doubles, and as many g-set vectors).
constexpr std::size_t FLEXIBILITY_BLOCK = 32;
// The rigid-body variables of AeroRigidTrimVariable with an aerodynamic effect, and the accelerations (in the reference
// frame RCSID: three translations, then three rotations).
inline constexpr const auto& AERODYNAMIC_LABELS = aero::AERODYNAMIC_RIGID_BODY_LABELS;
inline constexpr const auto& ACCELERATION_LABELS = aero::RIGID_ACCELERATION_LABELS;
// The flow, the x axis of the aerodynamic frame.
const base::Vec3 FLOW_AXIS{1.0, 0.0, 0.0};

inline void boxResultants(const aero::AeroBoxes& boxes, std::span<const double> pressures, double q,
                          std::vector<double>& forces, std::vector<double>& moments)
{
    forces.resize(boxes.size());
    moments.resize(boxes.size());
    for (std::size_t j = 0; j < boxes.size(); ++j)
    {
        forces[j] = q * pressures[j] * boxes[j].area;
        moments[j] = forces[j] * base::dot(boxes[j].center - boxes[j].forcePoint, FLOW_AXIS);
    }
}
// Adds `factor` times the pressures given beside the lattice's (`given`, empty: none) to the pressures of a result,
// on the lifting boxes: a box of a body reports the normalwash of its element (aero::AeroBoxes), to which the
// force given on the element (Δcp_e·S, aero::TrimCorrections::scaleOnBodies) does not add.
inline void addGivenOnLiftingBoxes(const aero::AeroBoxes& boxes, std::span<double> pressures,
                                   std::span<const double> given, double factor = 1.0)
{
    const std::size_t count = std::min(given.size(), boxes.liftingCount());
    for (std::size_t j = 0; j < count; ++j)
        pressures[j] += factor * given[j];
}
// Σ_x values_x·columns(:, x): what is given per variable (pressures kept apart, loads at the centers of the boxes) at
// the values `values` of the variables; empty when `columns` is.
inline std::vector<double> combinedColumns(const linalg::DenseMatrix& columns, std::span<const double> values)
{
    std::vector<double> combined(columns.rows(), 0.0); // bounded by the boxes
    for (std::size_t x = 0; x < columns.columns() && x < values.size(); ++x)
        for (std::size_t i = 0; i < combined.size(); ++i)
            combined[i] += columns(i, x) * values[x];
    return combined;
}
// The loads at the centers of the boxes of `kSet`, two a box (the force, then the moment that works in the slope, as
// aero::UserVariableVectors::centerLoads), times `scale`; empty for an empty `kSet`.
inline aero::CenterLoads centerLoadsOf(std::span<const double> kSet, double scale)
{
    const std::size_t n = kSet.size() / 2;
    aero::CenterLoads loads{std::vector<double>(n, 0.0), std::vector<double>(n, 0.0)};
    for (std::size_t j = 0; j < n; ++j)
    {
        loads.forces[j] = scale * kSet[2 * j];
        loads.moments[j] = scale * kSet[2 * j + 1];
    }
    return loads;
}
// Adds the loads at the centers `loads` (empty: none) to the forces and moments of the boxes of a result, which give
// minus the moment that works in the slope (TrimSubcaseResult::boxMoments).
inline void addCenterLoadsToResults(const aero::CenterLoads& loads, std::vector<double>& forces,
                                    std::vector<double>& moments)
{
    for (std::size_t j = 0; j < loads.forces.size(); ++j)
    {
        forces[j] += loads.forces[j];
        moments[j] -= loads.moments[j];
    }
}
// The share of its own length below which a rigid-body direction, seen at the supports, is taken as dependent on
// those chosen before it (geometricSupportModes): the columns are normalised, and a rounding of their sums is near
// 1e-15. Two directions whose shares differ by less are a tie, which goes to the lower direction (TX before RX), not
// to the rounding of the normalisation.
constexpr double SUPPORT_INDEPENDENCE = 1.0e-8;
// The motion at the supports, in units of the supports' largest lever arm, below which a rigid-body direction is not
// seen by them at all (geometricSupportModes): the rounding of the grid coordinates, not a lever. A grid point
// on the plane of symmetry may lie 1e-13 off it after the changes of frame that placed it (on a half
// aircraft: 2.4e-13 mm at 8 m, 2e-17 of the lever arms); the coordinates and the frames round near 1e-15 of the
// model's size, and a support whose lever arm is 1e-10 of the others holds nothing either.
constexpr double SUPPORT_NEGLIGIBLE_MOTION = 1.0e-10;
// The share of the memory budget left at the start that the result tables may take when the caller gives no limit,
// as in the static solution: the other half for the factorisation and the solves.
constexpr double OUTPUT_BUDGET_FRACTION = 0.5;

class Stopwatch
{
public:
    double lap()
    {
        const auto now = std::chrono::steady_clock::now();
        const double seconds = std::chrono::duration<double>(now - m_start).count();
        m_start = now;
        return seconds;
    }

private:
    std::chrono::steady_clock::time_point m_start = std::chrono::steady_clock::now();
};

inline void checkCancelled(const base::CancellationToken* cancellation)
{
    if (cancellation != nullptr && cancellation->isCancelled())
        throw base::OperationCancelledError();
}

inline linalg::PivotPolicy pivotPolicyOf(const input::ParamTable* params, std::optional<std::int32_t> subcase,
                                         base::DiagnosticSink& sink)
{
    linalg::PivotPolicy policy;
    if (const std::optional<double> ratio = assembly::findRealParam(params, "MaxDiagonalRatio", subcase, sink))
    {
        if (*ratio > 0.0)
            policy.maxRatio = *ratio;
        else
            assembly::refuseParam(sink, "MaxDiagonalRatio", "a positive real number");
    }
    if (const std::optional<std::int32_t> bailout =
            assembly::findIntegerParam(params, "SingularityBailOut", subcase, sink))
        policy.bailout = *bailout;
    return policy;
}

inline base::Diagnostic subcaseProblem(base::EntityId subcase, base::Severity severity, std::string code,
                                       std::string message)
{
    base::Diagnostic diagnostic;
    diagnostic.severity = severity;
    diagnostic.code = std::move(code);
    diagnostic.message = base::concatenate({"subcase ", std::to_string(subcase), ": ", message});
    return diagnostic;
}

inline std::optional<std::size_t> indexIn(std::span<const std::string_view> labels, std::string_view label)
{
    for (std::size_t k = 0; k < labels.size(); ++k)
        if (labels[k] == label)
            return k;
    return std::nullopt;
}

// The supported trim variables of the case; the others reported to `sink`. A variable the user vectors name
// (aero::UserVectors) acts through them.
inline void checkVariables(const aero::TrimCase& trimCase, const aero::TrimVariables& variables,
                           const aero::UserVectors& userVectors, base::DiagnosticSink& sink)
{
    for (const aero::TrimSetting& setting : trimCase.settings)
    {
        bool isKnown = indexIn(AERODYNAMIC_LABELS, setting.label) || indexIn(ACCELERATION_LABELS, setting.label) ||
                       userVectors.names(setting.label);
        for (const aero::TrimVariables::ControlSurface& surface : variables.controlSurfaces())
            isKnown = isKnown || surface.label == setting.label;
        if (isKnown)
            continue;
        // An AeroController, another AeroRigidTrimVariable label or an undefined one acts only through the user
        // vectors (AeroDownwash, AeroForceVector, AeroPressureVector): without one, it has no aerodynamic nor
        // inertial effect.
        if (setting.state == aero::TrimVariableState::Free || setting.state == aero::TrimVariableState::Linked)
            sink.report(subcaseProblem(
                trimCase.subcase, base::Severity::Error, "trim-user-variable",
                base::concatenate({"the trim variable ", setting.label, " of AeroTrim ", std::to_string(trimCase.setId),
                                   " has no aerodynamic effect: no AeroDownwash, AeroPressureVector nor "
                                   "AeroForceVector of the model names it; add one, or fix it on the AeroTrim"})));
        else if (setting.state == aero::TrimVariableState::Fixed && setting.value != 0.0)
            sink.report(subcaseProblem(
                trimCase.subcase, base::Severity::Warning, "trim-variable-without-effect",
                base::concatenate({"the trim variable ", setting.label, " of AeroTrim ", std::to_string(trimCase.setId),
                                   " has no aerodynamic effect (no AeroDownwash, AeroPressureVector nor "
                                   "AeroForceVector names it): its value changes nothing"})));
    }
}

// The g-set loads of forces and moments at grid points (basic system), added to `loadsG` in the displacement
// systems.
inline void addPointLoads(const std::vector<aero::SplineMatrix::PointLoad>& loads, const assembly::DofMap& dofMap,
                          std::span<double> loadsG)
{
    for (const aero::SplineMatrix::PointLoad& load : loads)
    {
        const std::optional<std::int32_t> row = dofMap.points().findGrid(load.nodeId);
        if (!row)
            continue; // SplineMatrix checked that its points are grid points
        const base::Mat3 basicToCd = dofMap.cdToBasic(*row).transposed();
        const base::Vec3 force = basicToCd * load.force;
        const base::Vec3 moment = basicToCd * load.moment;
        for (int c = 0; c < 3; ++c)
        {
            loadsG[static_cast<std::size_t>(dofMap.gridDof(*row, 1 + c))] += force[static_cast<std::size_t>(c)];
            loadsG[static_cast<std::size_t>(dofMap.gridDof(*row, 4 + c))] += moment[static_cast<std::size_t>(c)];
        }
    }
}

// The structure of one constraint set in the space of the boxes: what every subcase of the set reuses.
// The loads on the structure of forces along the normals of the boxes at their force points: through the splines, the
// forces weighted first when the model has a weighting of the theoretical forces (aero::ForceWeighting).
inline std::vector<aero::SplineMatrix::PointLoad> structuralLoadsOf(const aero::SplineMatrix& splines,
                                                                    const aero::ForceWeighting& weighting,
                                                                    std::span<const double> boxForces)
{
    if (weighting.isIdentity())
        return splines.structuralLoads(boxForces);
    const aero::CenterLoads loads = weighting.centerLoadsOf(boxForces);
    return splines.structuralLoads(loads.forces, loads.moments);
}

struct BoxFlexibility
{
    linalg::DenseMatrix slopes;              // E = S·K_ll⁻¹·T (n × n): the slopes of unit box pressures (unit q)
    linalg::DenseMatrix structuralResultant; // 6 × n: Ψᵀ·T, the resultant (aero frame, about RCSID) of each box's loads
    linalg::DenseMatrix supportLoads;        // r × n: D_rᵀ·T
    linalg::DenseMatrix inertialSlopes;      // n × r: S·K_ll⁻¹·M·D_r
    linalg::DenseMatrix inertialResultant;   // 6 × r: Ψᵀ·M·D_r
    linalg::DenseMatrix supportMass;         // r × r: D_rᵀ·M·D_r
};

// The equations of the l set from g-set loads: Pn = P̄n + Gmᵀ·Pm, then its l-set rows (the s and r sets are held).
class LsetMap
{
public:
    // `formulation`: what the element formulation adds to the constraints (its excluded DOFs filled after the
    // expansion), null without.
    LsetMap(const assembly::RigidElimination& gm, const FsetSolver& solver, std::size_t gSize,
            base::MemoryBudget& budget, const assembly::FormulationConstraints* formulation = nullptr)
        : m_gm(&gm), m_solver(&solver), m_formulation(formulation), m_scratch(budget, gSize, "trim g-set scratch")
    {
    }

    void loadsToEquations(std::span<const double> loadsG, linalg::DenseMatrixView rhs, std::size_t column)
    {
        std::copy(loadsG.begin(), loadsG.end(), m_scratch.data());
        m_gm->reduceToN(m_scratch.span());
        for (std::size_t e = 0; e < rhs.rows; ++e)
            rhs(e, column) = m_scratch[static_cast<std::size_t>(m_solver->dofOfEquation(static_cast<std::int32_t>(e)))];
    }

    // u_g of the solution column (u_r = 0, the s set zero, the m set from Gm).
    void equationsToDisplacements(linalg::ConstDenseMatrixView solution, std::size_t column,
                                  std::span<double> displacementsG) const
    {
        std::fill(displacementsG.begin(), displacementsG.end(), 0.0);
        for (std::size_t e = 0; e < solution.rows; ++e)
            displacementsG[static_cast<std::size_t>(m_solver->dofOfEquation(static_cast<std::int32_t>(e)))] =
                solution(e, column);
        m_gm->expandToG(displacementsG);
        if (m_formulation != nullptr)
            m_formulation->fillExcluded(displacementsG);
    }

private:
    const assembly::RigidElimination* m_gm;
    const FsetSolver* m_solver;
    const assembly::FormulationConstraints* m_formulation;
    base::BudgetedBuffer<double> m_scratch;
};

// The plunge and slope of the boxes for the displacements u_g.
inline aero::BoxMotion boxMotionOf(const aero::SplineMatrix& splines, const assembly::DofMap& dofMap,
                                   std::span<const double> displacementsG)
{
    return splines.boxMotion(
        [&](std::int32_t nodeId)
        {
            aero::PointMotion point;
            if (const std::optional<std::int32_t> row = dofMap.points().findGrid(nodeId))
            {
                const base::Mat3 cdToBasic = dofMap.cdToBasic(*row);
                base::Vec3 translation;
                base::Vec3 rotation;
                for (int c = 0; c < 3; ++c)
                {
                    translation[static_cast<std::size_t>(c)] =
                        displacementsG[static_cast<std::size_t>(dofMap.gridDof(*row, 1 + c))];
                    rotation[static_cast<std::size_t>(c)] =
                        displacementsG[static_cast<std::size_t>(dofMap.gridDof(*row, 4 + c))];
                }
                point.translation = cdToBasic * translation;
                point.rotation = cdToBasic * rotation;
            }
            return point;
        });
}

// The slopes of the boxes for the displacements u_g.
inline void slopesOf(const aero::SplineMatrix& splines, const assembly::DofMap& dofMap,
                     std::span<const double> displacementsG, linalg::DenseMatrixView target, std::size_t column)
{
    const aero::BoxMotion motion = boxMotionOf(splines, dofMap, displacementsG);
    for (std::size_t j = 0; j < target.rows; ++j)
        target(j, column) = motion.slope[j];
}

// The resultant of g-set loads about the RCSID origin, in the aerodynamic frame.
inline aero::AeroResultant resultantOf(const assembly::RigidBodyModes& modes, const aero::AeroReference& reference,
                                       std::span<const double> loadsG)
{
    const std::array<double, 6> basic = modes.resultantOf(loadsG);
    return {reference.directionInAeroFrame({basic[0], basic[1], basic[2]}),
            reference.directionInAeroFrame({basic[3], basic[4], basic[5]})};
}

inline void storeResultant(const aero::AeroResultant& resultant, linalg::DenseMatrix& target, std::size_t column)
{
    for (std::size_t k = 0; k < 3; ++k)
    {
        target(k, column) = resultant.force[k];
        target(3 + k, column) = resultant.moment[k];
    }
}

// Σ_j matrix(:, j)·weights_j as a resultant (matrix: 6 × n).
inline aero::AeroResultant combine(const linalg::DenseMatrix& matrix, std::span<const double> weights)
{
    aero::AeroResultant resultant;
    for (std::size_t j = 0; j < matrix.columns(); ++j)
        for (std::size_t k = 0; k < 3; ++k)
        {
            resultant.force[k] += matrix(k, j) * weights[j];
            resultant.moment[k] += matrix(3 + k, j) * weights[j];
        }
    return resultant;
}

inline aero::AeroResultant scaled(aero::AeroResultant resultant, double factor)
{
    return {factor * resultant.force, factor * resultant.moment};
}

// D_r (g × r): the rigid-body motions of the structure that move each support DOF by a unit and the others not,
// from the geometry: exact rigid-body motions of the structure about the RCSID origin, on the supported directions
// (not −K_ll⁻¹·K_lr, which an improper support makes elastic). Of the six motions Ψ of a unit translation
// along, and rotation about, each RCSID axis through the RCSID origin, the supported directions S are the r whose
// rows at the support DOFs, Ψ_r (r × 6), are independent: chosen one by one, the column of Ψ_r farthest from the
// span of those taken relative to its own length (scale-free: translations and rotations are not of one unit), the
// lower direction on a tie (TX before MZ). A column is a candidate only while what is left of it moves the supports
// by at least SUPPORT_NEGLIGIBLE_MOTION, measured without units (the lever arms of the translational rows over the
// largest of them): normalised to its own length, a rotation whose only lever arm is the rounding of a coordinate
// (a support 2.4e-13 off the plane of symmetry) looked like a full direction, took the place of a translation, and
// left the trim equations singular; then
//     D_r = Ψ_S·(Ψ_r,S)⁻¹,
// so that D_rᵀ·F = 0 is the equilibrium of the supported components of the resultant. As rigid-body modes of the a set,
// they are zero on the s set (SPC, AutoSingularityConstr: a held DOF does not move, and its mass is not accelerated: an
// unconnected grid point with a mass carries none of the inertia) and Gm·u_n on the m set. `supportRows` receives
// Ψ_r. Throws SolverError when the supports do not hold r independent rigid-body motions.
struct SupportModes
{
    linalg::DenseMatrix modes; // D_r (g × r)
    // C (6 × r): the rigid-body motions, about the basic origin along and about the basic axes, whose fields are
    // D_r away from the held and dependent DOFs (D_r = Φ_r·C there, Φ_r of RigidBodyModes about the basic origin):
    // the accelerations of the condensed path, whose units know their inertia by −M·Φ_r.
    linalg::DenseMatrix basicMotions;
};

inline SupportModes geometricSupportModes(std::span<const base::DofIndex> rSet, std::span<const std::uint8_t> isHeld,
                                          const assembly::RigidElimination& gm,
                                          const assembly::RigidBodyModes& rigidModes, const base::Mat3& axes,
                                          linalg::DenseMatrix& supportRows, base::MemoryBudget& budget)
{
    const std::size_t gSize = rigidModes.modes().rows();
    const std::size_t r = rSet.size();
    // Ψ in the RCSID axes: a unit motion along RCSID axis a is Σ_i axes(i, a) times the motion along basic axis i.
    const auto referenceMode = [&](std::size_t dof, std::size_t c)
    {
        const std::size_t offset = c < 3 ? 0 : 3;
        double value = 0.0;
        for (std::size_t i = 0; i < 3; ++i)
            value += rigidModes.modes()(dof, offset + i) * axes(i, c - offset);
        return value;
    };
    for (std::size_t k = 0; k < r; ++k)
        for (std::size_t c = 0; c < 6; ++c)
            supportRows(k, c) = referenceMode(static_cast<std::size_t>(rSet[k]), c);

    // Ψ_r without units, for the choice only: a translational row (its translation part a unit vector; a rotational
    // row's is exactly zero, RigidBodyModes) has its lever arms divided by the largest of them, so that every entry is
    // at most 1 and the rounding of a coordinate stays near 1e-16 (a unit rotation turns a rotational row by 1
    // already).
    std::vector<std::uint8_t> isTranslationRow(r, 0); // bounded by the support count
    double largestLever = 0.0;
    for (std::size_t k = 0; k < r; ++k)
    {
        for (std::size_t c = 0; c < 3; ++c)
            isTranslationRow[k] = static_cast<std::uint8_t>(isTranslationRow[k] != 0 || supportRows(k, c) != 0.0);
        if (isTranslationRow[k] != 0)
            for (std::size_t c = 3; c < 6; ++c)
                largestLever = std::max(largestLever, std::abs(supportRows(k, c)));
    }
    const double leverScale = largestLever > 0.0 ? 1.0 / largestLever : 1.0;
    const auto unitless = [&](std::size_t k, std::size_t c)
    { return c >= 3 && isTranslationRow[k] != 0 ? supportRows(k, c) * leverScale : supportRows(k, c); };

    // The supported directions: Gram-Schmidt on the normalised columns of Ψ_r; `length` keeps each column's own
    // length, so that a residual's motion at the supports is its relative length times it.
    std::array<std::vector<double>, 6> residual; // bounded by the support count
    std::array<double, 6> length{};
    for (std::size_t c = 0; c < 6; ++c)
    {
        residual[c].resize(r);
        double norm = 0.0;
        for (std::size_t k = 0; k < r; ++k)
            norm += unitless(k, c) * unitless(k, c);
        length[c] = std::sqrt(norm);
        for (std::size_t k = 0; k < r; ++k)
            residual[c][k] = length[c] > 0.0 ? unitless(k, c) / length[c] : 0.0;
    }
    std::vector<std::size_t> directions; // S, bounded by the support count
    std::array<bool, 6> isTaken{};
    for (std::size_t step = 0; step < r; ++step)
    {
        std::size_t best = 6;
        double bestRelative = 0.0;
        for (std::size_t c = 0; c < 6; ++c)
        {
            if (isTaken[c])
                continue;
            double norm = 0.0;
            for (std::size_t k = 0; k < r; ++k)
                norm += residual[c][k] * residual[c][k];
            const double relative = std::sqrt(norm);
            if (relative * length[c] < SUPPORT_NEGLIGIBLE_MOTION)
                continue; // the supports do not see this motion, or only the rounding of their coordinates
            if (relative > bestRelative + SUPPORT_INDEPENDENCE)
            {
                bestRelative = relative;
                best = c;
            }
        }
        if (best == 6 || bestRelative < SUPPORT_INDEPENDENCE)
            throw base::SolverError(base::concatenate(
                {"the ", std::to_string(r), " FreeBodySupport DOFs hold ", std::to_string(step),
                 " independent rigid-body motions of the free structure (two supports of the same motion, or a "
                 "support that no rigid motion moves); keep one FreeBodySupport DOF per rigid-body motion"}));
        isTaken[best] = true;
        directions.push_back(best);
        std::vector<double> unit(r); // bounded by the support count
        for (std::size_t k = 0; k < r; ++k)
            unit[k] = residual[best][k] / bestRelative;
        for (std::size_t c = 0; c < 6; ++c)
        {
            if (isTaken[c])
                continue;
            double projection = 0.0;
            for (std::size_t k = 0; k < r; ++k)
                projection += unit[k] * residual[c][k];
            for (std::size_t k = 0; k < r; ++k)
                residual[c][k] -= projection * unit[k];
        }
    }

    // (Ψ_r,S)⁻¹ by solving with the identity.
    linalg::DenseMatrix block(budget, r, r, "supported directions at the supports");
    linalg::DenseMatrix inverse(budget, r, r, "inverse of the supported directions");
    for (std::size_t k = 0; k < r; ++k)
    {
        inverse(k, k) = 1.0;
        for (std::size_t s = 0; s < r; ++s)
            block(k, s) = supportRows(k, directions[s]);
    }
    const linalg::DenseLu factor(std::move(block), budget);
    if (factor.isSingular())
        throw base::SolverError(
            "the FreeBodySupport DOFs do not hold independent rigid-body motions; keep one FreeBodySupport DOF per "
            "rigid-body motion of the free structure");
    factor.solve(inverse.view());
    SupportModes result{linalg::DenseMatrix(budget, gSize, r, "trim support modes"),
                        linalg::DenseMatrix(budget, 6, r, "trim support motions about the basic origin")};
    linalg::DenseMatrix& modes = result.modes;
    // C: the motion of support k about the RCSID origin, B = Σ_s Ψ's direction s·(Ψ_r,S)⁻¹(s, k) (translations
    // along and rotations about the basic axes), carried to the basic origin: a rotation θ about o is the rotation
    // θ about the origin and the translation o × θ.
    for (std::size_t k = 0; k < r; ++k)
    {
        std::array<double, 6> motion{};
        for (std::size_t s = 0; s < r; ++s)
        {
            const std::size_t offset = directions[s] < 3 ? 0 : 3;
            for (std::size_t i = 0; i < 3; ++i)
                motion[offset + i] += axes(i, directions[s] - offset) * inverse(s, k);
        }
        const base::Vec3 shift = base::cross(rigidModes.referencePoint(), base::Vec3{motion[3], motion[4], motion[5]});
        for (std::size_t i = 0; i < 3; ++i)
        {
            result.basicMotions(i, k) = motion[i] + shift[i];
            result.basicMotions(3 + i, k) = motion[3 + i];
        }
    }
    for (std::size_t dof = 0; dof < gSize; ++dof)
    {
        if (isHeld[dof] != 0 && std::find(rSet.begin(), rSet.end(), static_cast<base::DofIndex>(dof)) == rSet.end())
            continue;
        for (std::size_t s = 0; s < r; ++s)
        {
            const double value = referenceMode(dof, directions[s]);
            if (value == 0.0)
                continue;
            for (std::size_t k = 0; k < r; ++k)
                modes(dof, k) += value * inverse(s, k);
        }
    }
    base::BudgetedBuffer<double> column(budget, gSize, "trim support mode");
    for (std::size_t k = 0; k < r; ++k)
    {
        for (std::size_t dof = 0; dof < gSize; ++dof)
            column[dof] = modes(dof, k);
        gm.expandToG(column.span());
        for (std::size_t dof = 0; dof < gSize; ++dof)
            modes(dof, k) = column[dof];
    }
    return result;
}

// The structure of one constraint set as the trim reads it: its supports and their rigid-body motions D_r
// (geometricSupportModes), M·D_r on every DOF, and the solves u = K_ll⁻¹·(P − M·D_r·ü_r) with u_r = 0. The full
// path factorises the l set (FullStructure); the condensed path solves the interface problem of the condensed
// units, the spline nodes and the supports on their boundaries (CondensedStructure).
class TrimStructure
{
public:
    TrimStructure() = default;
    TrimStructure(const TrimStructure&) = delete;
    TrimStructure& operator=(const TrimStructure&) = delete;
    TrimStructure(TrimStructure&&) = delete;
    TrimStructure& operator=(TrimStructure&&) = delete;
    virtual ~TrimStructure() = default;

    [[nodiscard]] std::size_t supportCount() const noexcept { return m_supports.modes.columns(); }
    // D_r (g × r), M·D_r (g × r, zero on the held DOFs), Ψ_r (r × 6: the r-set motion of a unit motion of the RCSID
    // origin).
    [[nodiscard]] const linalg::DenseMatrix& supportModes() const noexcept { return m_supports.modes; }
    [[nodiscard]] const linalg::DenseMatrix& massModes() const noexcept { return m_massModes; }
    [[nodiscard]] const linalg::DenseMatrix& referenceMotion() const noexcept { return m_referenceMotion; }
    // Per g-set DOF, 1 on the s set (the DOFs held by SPC or AutoSingularityConstr, the supports not among them). A
    // load on a held DOF goes straight into the reaction of its constraint and loads no part of the structure, and so
    // does what a dependent DOF carries to one (Gmᵀ·P_m, a rigid element hung on a held point): the integrated loads
    // of the structure (the splined and elastic resultants of the derivatives, the structural monitor points) leave
    // them out, as the inertia M·D_r, zero there, already does.
    [[nodiscard]] std::span<const std::uint8_t> isHeld() const noexcept { return m_isHeld.span(); }
    // Takes out of `loads` (a g-set vector) what the held DOFs take (isHeld): their own loads are zeroed, and the part
    // of the loads of the dependent DOFs their relations carry to a held DOF is taken off there (the load stays on its
    // dependent DOF, so that the resultant of the vector loses exactly what the constraints take).
    void dropHeldLoads(std::span<double> loads) const noexcept
    {
        const std::span<const std::uint8_t> held = m_isHeld.span();
        if (held.size() != loads.size())
            return;
        // The s and m sets are exclusive: zeroing the held DOFs leaves the loads of the dependent ones as they are.
        for (std::size_t dof = 0; dof < held.size(); ++dof)
            if (held[dof] != 0)
                loads[dof] = 0.0;
        const assembly::RigidElimination& relations = gm();
        for (std::size_t i = 0; i < relations.rowCount(); ++i)
        {
            const double load = loads[static_cast<std::size_t>(relations.mDofs()[i])];
            if (load == 0.0)
                continue;
            for (const assembly::ConstraintTerm& term : relations.row(i))
                if (held[static_cast<std::size_t>(term.dof)] != 0)
                    loads[static_cast<std::size_t>(term.dof)] -= term.coefficient * load;
        }
    }

    // u (g × k) = K_ll⁻¹·(P − M·D_r·ü_r) of loads P (g × k) and support accelerations ü_r (r × k, or no column:
    // none): u_r = 0, the s set zero, the m set from Gm. `isForOutputs`: every DOF the outputs read (the condensed
    // path recovers its units; otherwise only the interface points, the spline nodes among them).
    virtual void solve(linalg::ConstDenseMatrixView loads, linalg::ConstDenseMatrixView accelerations,
                       linalg::DenseMatrixView displacements, bool isForOutputs, base::MemoryBudget& budget) = 0;
    // K_ll⁻¹·M·D_r (g × r), at the interface points on the condensed path.
    virtual void solveMassModes(linalg::DenseMatrixView displacements, base::MemoryBudget& budget) = 0;
    // forces = K·u at every DOF the outputs read, for the support accelerations ü_r (r) of the case and the loads of
    // the solved subcases `cases` (their factors) it holds; the condensed path adds the grid point force rows of its
    // units not recovered to `unitRows` (the full path reads no case: K·u is that of the elements).
    virtual void elementForces(std::span<const double> displacements, std::span<const double> accelerations,
                               std::span<const CondensedStatics::CaseWeight> cases, std::span<double> forces,
                               std::vector<output::StiffnessRecovery::UnitRow>& unitRows,
                               base::MemoryBudget& budget) const = 0;
    [[nodiscard]] virtual const assembly::RigidElimination& gm() const = 0;
    [[nodiscard]] virtual std::span<const std::uint8_t> isConstrained() const = 0; // the s and r sets, per g-set DOF
    // Carries the support forces of the element formulation's derived supports to their grid points
    // (SpcSet::carryDerivedReactions); nothing without them.
    virtual void carryDerivedReactions(std::span<double> /*supportForcesG*/) const {}
    // The SPC set of the structure (with the supports the element formulation derives), for the grid point forces.
    [[nodiscard]] virtual const assembly::SpcSet* spcSet() const { return nullptr; }
    // The grid point forces of the units not recovered with the rows of a case (nothing on the full path).
    [[nodiscard]] virtual std::optional<output::StiffnessRecovery::CondensedUnits> condensedUnits(
        std::span<const output::StiffnessRecovery::UnitRow> rows) const = 0;
    // The kernels the later solves take, serial and without cancellation (a TrimLinearisation keeps the structure
    // after the run, whose thread pool and cancellation token may be gone); the same bits for a given kernel kind.
    virtual void rebind(const linalg::DenseKernels& kernels) = 0;

protected:
    // Fills isHeld from the s and r sets (`isConstrained`) less the supports.
    void markHeld(std::span<const std::uint8_t> isConstrained, std::span<const base::DofIndex> supports,
                  base::MemoryBudget& budget)
    {
        m_isHeld = base::BudgetedBuffer<std::uint8_t>(budget, isConstrained.size(), "trim held DOFs");
        for (std::size_t dof = 0; dof < isConstrained.size(); ++dof)
            m_isHeld[dof] = isConstrained[dof];
        for (const base::DofIndex support : supports)
            m_isHeld[static_cast<std::size_t>(support)] = 0;
    }

    SupportModes m_supports;
    linalg::DenseMatrix m_massModes;
    linalg::DenseMatrix m_referenceMotion;
    base::BudgetedBuffer<std::uint8_t> m_isHeld;
};

// The full path: the l set factorised (FsetSolver), M·D_r from Mgg.
class FullStructure final : public TrimStructure
{
public:
    FullStructure(const ConstrainedSystem& system, const FsetSolver& solver, const linalg::BlockSparseMatrix& mass,
                  const assembly::RigidBodyModes& rigidModes, const base::Mat3& axes,
                  const base::CancellationToken* cancellation, base::MemoryBudget& budget)
        : m_system(&system), m_solver(&solver), m_cancellation(cancellation)
    {
        const std::size_t gSize = rigidModes.modes().rows();
        const std::size_t r = system.supportDofs().size();
        m_referenceMotion = linalg::DenseMatrix(budget, r, 6, "reference motion of the supports");
        m_massModes = linalg::DenseMatrix(budget, gSize, r, "mass support modes");
        markHeld(system.isConstrained(), system.supportDofs(), budget);
        if (r == 0)
            return;
        m_supports = geometricSupportModes(system.supportDofs(), system.isConstrained(), system.gm(), rigidModes, axes,
                                           m_referenceMotion, budget);
        base::BudgetedBuffer<double> column(budget, gSize, "trim support mode");
        base::BudgetedBuffer<double> product(budget, gSize, "trim mass times support mode");
        for (std::size_t k = 0; k < r; ++k)
        {
            for (std::size_t dof = 0; dof < gSize; ++dof)
                column[dof] = m_supports.modes(dof, k);
            mass.multiply(column.span(), product.span());
            for (std::size_t dof = 0; dof < gSize; ++dof)
                m_massModes(dof, k) = product[dof];
        }
    }

    void solve(linalg::ConstDenseMatrixView loads, linalg::ConstDenseMatrixView accelerations,
               linalg::DenseMatrixView displacements, bool /*isForOutputs*/, base::MemoryBudget& budget) override
    {
        const std::size_t gSize = loads.rows;
        const std::size_t columns = loads.columns;
        LsetMap lset(m_system->gm(), *m_solver, gSize, budget, m_system->formulationConstraints());
        linalg::DenseMatrix rhs(budget, static_cast<std::size_t>(m_solver->equationCount()), columns,
                                "trim right-hand sides");
        base::BudgetedBuffer<double> column(budget, gSize, "trim loads");
        for (std::size_t c = 0; c < columns; ++c)
        {
            for (std::size_t dof = 0; dof < gSize; ++dof)
                column[dof] = loads(dof, c);
            for (std::size_t k = 0; k < accelerations.rows && accelerations.columns > 0; ++k)
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    column[dof] -= m_massModes(dof, k) * accelerations(k, c);
            lset.loadsToEquations(column.span(), rhs.view(), c);
        }
        solveEquations(rhs.view());
        for (std::size_t c = 0; c < columns; ++c)
        {
            lset.equationsToDisplacements(rhs.view(), c, column.span());
            for (std::size_t dof = 0; dof < gSize; ++dof)
                displacements(dof, c) = column[dof];
        }
    }

    void solveMassModes(linalg::DenseMatrixView displacements, base::MemoryBudget& budget) override
    {
        const std::size_t gSize = m_massModes.rows();
        const std::size_t r = m_massModes.columns();
        LsetMap lset(m_system->gm(), *m_solver, gSize, budget, m_system->formulationConstraints());
        linalg::DenseMatrix rhs(budget, static_cast<std::size_t>(m_solver->equationCount()), r,
                                "trim inertial right-hand sides");
        for (std::size_t k = 0; k < r; ++k)
            lset.loadsToEquations(std::span<const double>(&m_massModes(0, k), gSize), rhs.view(), k);
        solveEquations(rhs.view());
        base::BudgetedBuffer<double> column(budget, gSize, "trim inertial displacements");
        for (std::size_t k = 0; k < r; ++k)
        {
            lset.equationsToDisplacements(rhs.view(), k, column.span());
            for (std::size_t dof = 0; dof < gSize; ++dof)
                displacements(dof, k) = column[dof];
        }
    }

    void elementForces(std::span<const double> displacements, std::span<const double> /*accelerations*/,
                       std::span<const CondensedStatics::CaseWeight> /*cases*/, std::span<double> forces,
                       std::vector<output::StiffnessRecovery::UnitRow>& /*unitRows*/,
                       base::MemoryBudget& /*budget*/) const override
    {
        m_system->kgg().multiply(displacements, forces);
    }

    [[nodiscard]] const assembly::RigidElimination& gm() const override { return m_system->gm(); }
    [[nodiscard]] std::span<const std::uint8_t> isConstrained() const override { return m_system->isConstrained(); }
    void carryDerivedReactions(std::span<double> supportForcesG) const override
    {
        m_system->spc().carryDerivedReactions(supportForcesG);
    }
    [[nodiscard]] const assembly::SpcSet* spcSet() const override { return &m_system->spc(); }
    [[nodiscard]] std::optional<output::StiffnessRecovery::CondensedUnits> condensedUnits(
        std::span<const output::StiffnessRecovery::UnitRow> /*rows*/) const override
    {
        return std::nullopt;
    }
    void rebind(const linalg::DenseKernels& kernels) override
    {
        m_kernels = &kernels;
        m_cancellation = nullptr;
    }

private:
    void solveEquations(linalg::DenseMatrixView rhs) const
    {
        if (m_kernels != nullptr)
            m_solver->solve(rhs, *m_kernels, m_cancellation);
        else
            m_solver->solve(rhs, m_cancellation);
    }

    const ConstrainedSystem* m_system;
    const FsetSolver* m_solver;
    const base::CancellationToken* m_cancellation;
    const linalg::DenseKernels* m_kernels = nullptr; // the run's kernels until rebind()
};

// The condensed path: the interface problem of the constraint set with its supports held
// (CondensedStatics::prepareLoadGroup). D_r = Φ_r·C away from the held and dependent DOFs, so the inertial loads
// −M·D_r·ü_r are those of the rigid-body accelerations a = C·ü_r, which the units know by their condensed inertial
// patterns −M·Φ_r; M·D_r on the g set is the units' and the interface's −(−M·Φ_r)·C, zero on the held DOFs as the
// full path's (exactly with lumped masses, which couple no held DOF with a free one: the units' patterns move the
// whole unit).
class CondensedStructure final : public TrimStructure
{
public:
    // `spc`: the constraint set of the group (its derived supports carried to their grid points), which must outlive
    // the structure.
    CondensedStructure(CondensedStatics& statics, CondensedStatics::LoadGroup group, const assembly::SpcSet& spc,
                       std::span<const base::DofIndex> supports, const assembly::RigidBodyModes& rigidModes,
                       const base::Mat3& axes, base::MemoryBudget& budget)
        : m_statics(&statics), m_group(std::move(group)), m_spc(&spc)
    {
        const std::size_t gSize = rigidModes.modes().rows();
        const std::size_t r = supports.size();
        m_referenceMotion = linalg::DenseMatrix(budget, r, 6, "reference motion of the supports");
        m_massModes = linalg::DenseMatrix(budget, gSize, r, "mass support modes");
        markHeld(m_group.isConstrained.span(), supports, budget);
        if (r == 0)
            return;
        m_supports = geometricSupportModes(supports, m_group.isConstrained.span(), *m_group.gm, rigidModes, axes,
                                           m_referenceMotion, budget);
        // Zero on the s set as the full path's (whose D_r is zero there); the supports themselves move (D_r = I).
        base::BudgetedBuffer<double> column(budget, gSize, "trim support inertial loads");
        for (std::size_t k = 0; k < r; ++k)
        {
            std::fill(column.data(), column.data() + gSize, 0.0);
            const std::array<double, 6> motion = motionOf(k);
            m_statics->addInertialLoads(m_group, motion, column.span());
            for (std::size_t dof = 0; dof < gSize; ++dof)
                m_massModes(dof, k) = m_isHeld[dof] != 0 ? 0.0 : -column[dof];
        }
    }

    void solve(linalg::ConstDenseMatrixView loads, linalg::ConstDenseMatrixView accelerations,
               linalg::DenseMatrixView displacements, bool isForOutputs, base::MemoryBudget& budget) override
    {
        const std::size_t columns = loads.columns;
        const bool hasAccelerations = accelerations.columns > 0 && supportCount() > 0;
        linalg::DenseMatrix motions(budget, 6, hasAccelerations ? columns : 0, "trim rigid-body accelerations");
        for (std::size_t c = 0; c < motions.columns(); ++c)
            for (std::size_t k = 0; k < supportCount(); ++k)
                for (std::size_t i = 0; i < 6; ++i)
                    motions(i, c) += m_supports.basicMotions(i, k) * accelerations(k, c);
        m_statics->solveLoads(m_group, loads, motions.view(), isForOutputs, displacements, budget);
    }

    void solveMassModes(linalg::DenseMatrixView displacements, base::MemoryBudget& budget) override
    {
        // K⁻¹·M·D_r: the loads −M·Φ_r·a of the accelerations a = −C.
        const std::size_t r = supportCount();
        const linalg::DenseMatrix noLoads(budget, m_massModes.rows(), r, "no trim loads");
        linalg::DenseMatrix motions(budget, 6, r, "trim inertial accelerations");
        for (std::size_t k = 0; k < r; ++k)
            for (std::size_t i = 0; i < 6; ++i)
                motions(i, k) = -m_supports.basicMotions(i, k);
        m_statics->solveLoads(m_group, noLoads.view(), motions.view(), false, displacements, budget);
    }

    void elementForces(std::span<const double> displacements, std::span<const double> accelerations,
                       std::span<const CondensedStatics::CaseWeight> cases, std::span<double> forces,
                       std::vector<output::StiffnessRecovery::UnitRow>& unitRows,
                       base::MemoryBudget& budget) const override
    {
        std::fill(forces.begin(), forces.end(), 0.0);
        std::array<double, 6> motion{};
        for (std::size_t k = 0; k < accelerations.size(); ++k)
            for (std::size_t i = 0; i < 6; ++i)
                motion[i] += m_supports.basicMotions(i, k) * accelerations[k];
        m_statics->addStructureForces(m_group, displacements, motion, cases, forces, unitRows, budget);
    }
    // The own loads of solved subcases on the set (CondensedStatics::solveCases).
    [[nodiscard]] CondensedStatics::CaseLoads solveCases(std::span<const std::size_t> subcases, bool recoversUnits,
                                                         base::MemoryBudget& budget)
    {
        return m_statics->solveCases(m_group, subcases, recoversUnits, budget);
    }

    [[nodiscard]] const assembly::RigidElimination& gm() const override { return *m_group.gm; }
    [[nodiscard]] std::span<const std::uint8_t> isConstrained() const override { return m_group.isConstrained.span(); }
    void carryDerivedReactions(std::span<double> supportForcesG) const override
    {
        m_spc->carryDerivedReactions(supportForcesG);
    }
    [[nodiscard]] const assembly::SpcSet* spcSet() const override { return m_spc; }
    [[nodiscard]] std::optional<output::StiffnessRecovery::CondensedUnits> condensedUnits(
        std::span<const output::StiffnessRecovery::UnitRow> rows) const override
    {
        if (!m_statics->hasUnrecoveredUnits())
            return std::nullopt;
        return m_statics->gridPointForceUnits(rows);
    }
    void rebind(const linalg::DenseKernels& kernels) override { m_statics->rebind(kernels); }
    [[nodiscard]] const CondensedStatics::LoadGroup& group() const noexcept { return m_group; }

private:
    [[nodiscard]] std::array<double, 6> motionOf(std::size_t k) const
    {
        std::array<double, 6> motion{};
        for (std::size_t i = 0; i < 6; ++i)
            motion[i] = m_supports.basicMotions(i, k);
        return motion;
    }

    CondensedStatics* m_statics;
    CondensedStatics::LoadGroup m_group;
    const assembly::SpcSet* m_spc;
};

// The structure in the space of the boxes (BoxFlexibility) for one constraint set.
inline BoxFlexibility flexibilityOf(TrimStructure& structure, const assembly::DofMap& dofMap,
                                    const aero::AeroReference& reference, const aero::AeroBoxes& boxes,
                                    const aero::SplineMatrix& splines, const aero::ForceWeighting& weighting,
                                    const assembly::RigidBodyModes& rigidModes,
                                    const base::CancellationToken* cancellation, base::MemoryBudget& budget)
{
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    const std::size_t n = boxes.size();
    const std::size_t r = structure.supportCount();
    BoxFlexibility flexibility{linalg::DenseMatrix(budget, n, n, "aeroelastic slopes E"),
                               linalg::DenseMatrix(budget, 6, n, "box structural resultants"),
                               linalg::DenseMatrix(budget, r, n, "box support loads"),
                               linalg::DenseMatrix(budget, n, r, "inertial slopes"),
                               linalg::DenseMatrix(budget, 6, r, "inertial resultants"),
                               linalg::DenseMatrix(budget, r, r, "support mass")};
    const linalg::DenseMatrix& modes = structure.supportModes();
    const linalg::DenseMatrix noAccelerations(budget, r, 0, "no support accelerations");

    // E, Ψᵀ·T and D_rᵀ·T: the structural loads of a unit pressure on each box (its force A_j along the normal at
    // its force point, weighted when the model weights the theoretical forces, through the splines, those of the held
    // DOFs left out: TrimStructure::isHeld), FLEXIBILITY_BLOCK boxes per solve.
    std::vector<double> boxForces(n, 0.0); // bounded by the boxes, as the matrices above
    for (std::size_t first = 0; first < n; first += FLEXIBILITY_BLOCK)
    {
        checkCancelled(cancellation);
        const std::size_t width = std::min(FLEXIBILITY_BLOCK, n - first);
        linalg::DenseMatrix loads(budget, gSize, width, "trim box loads");
        linalg::DenseMatrix displacements(budget, gSize, width, "trim box displacements");
        for (std::size_t b = 0; b < width; ++b)
        {
            const std::size_t j = first + b;
            const std::span<double> column(&loads(0, b), gSize);
            boxForces[j] = boxes[j].area;
            addPointLoads(structuralLoadsOf(splines, weighting, boxForces), dofMap, column);
            boxForces[j] = 0.0;
            structure.dropHeldLoads(column);
            storeResultant(resultantOf(rigidModes, reference, column), flexibility.structuralResultant, j);
            for (std::size_t k = 0; k < r; ++k)
            {
                double work = 0.0;
                for (std::size_t dof = 0; dof < gSize; ++dof)
                    work += modes(dof, k) * column[dof];
                flexibility.supportLoads(k, j) = work;
            }
        }
        structure.solve(loads.view(), noAccelerations.view(), displacements.view(), false, budget);
        for (std::size_t b = 0; b < width; ++b)
            slopesOf(splines, dofMap, std::span<const double>(&displacements(0, b), gSize), flexibility.slopes.view(),
                     first + b);
    }
    if (r == 0)
        return flexibility;

    // D_rᵀ·M·D_r, Ψᵀ·M·D_r and S·K_ll⁻¹·M·D_r.
    const linalg::DenseMatrix& massModes = structure.massModes();
    for (std::size_t k = 0; k < r; ++k)
    {
        const linalg::ConstDenseMatrixView columns = massModes.view();
        const std::span<const double> loads(columns.data + k * columns.leadingDimension, gSize);
        for (std::size_t l = 0; l < r; ++l)
        {
            double work = 0.0;
            for (std::size_t dof = 0; dof < gSize; ++dof)
                work += modes(dof, l) * loads[dof];
            flexibility.supportMass(l, k) = work;
        }
        storeResultant(resultantOf(rigidModes, reference, loads), flexibility.inertialResultant, k);
    }
    linalg::DenseMatrix displacements(budget, gSize, r, "trim inertial displacements");
    structure.solveMassModes(displacements.view(), budget);
    for (std::size_t k = 0; k < r; ++k)
        slopesOf(splines, dofMap, std::span<const double>(&displacements(0, k), gSize),
                 flexibility.inertialSlopes.view(), k);

    return flexibility;
}

// The LU factor of a matrix of the pressures: a singular one at a positive dynamic pressure is a divergence of the
// structure (the aerodynamic stiffness q·E cancels the structural one).
inline std::unique_ptr<linalg::DenseLu> pressureFactor(linalg::DenseMatrix matrix, const aero::TrimCase& trimCase,
                                                       const char* structure, base::MemoryBudget& budget)
{
    auto factor = std::make_unique<linalg::DenseLu>(std::move(matrix), budget);
    if (factor->isSingular())
        throw base::SolverError(
            base::concatenate({"AeroTrim ", std::to_string(trimCase.setId), " (subcase ",
                               std::to_string(trimCase.subcase), "): the aeroelastic system of the ", structure,
                               " structure is singular at Q = ", std::to_string(trimCase.dynamicPressure),
                               ", a static divergence; lower the dynamic pressure or stiffen the structure"}));
    return factor;
}

inline linalg::DenseMatrix copyOf(const linalg::DenseMatrix& source, base::MemoryBudget& budget, const char* label)
{
    linalg::DenseMatrix copy(budget, source.rows(), source.columns(), label);
    for (std::size_t j = 0; j < source.columns(); ++j)
        for (std::size_t i = 0; i < source.rows(); ++i)
            copy(i, j) = source(i, j);
    return copy;
}

// A dense copy of `source` minus factor·`other` (same shape).
inline linalg::DenseMatrix minusScaled(const linalg::DenseMatrix& source, double factor,
                                       const linalg::DenseMatrix& other, base::MemoryBudget& budget, const char* label)
{
    linalg::DenseMatrix result(budget, source.rows(), source.columns(), label);
    for (std::size_t j = 0; j < source.columns(); ++j)
        for (std::size_t i = 0; i < source.rows(); ++i)
            result(i, j) = source(i, j) - factor * other(i, j);
    return result;
}

// The aerodynamic models of a run (AeroSide): one for each flow regime of its Mach numbers (aero::FlowRegime), and
// above Mach 1 one for each Mach number when the slender bodies take the loads of the lifting surfaces by the pressure
// on their tubes, which depends on it (aero::SupersonicBodies::forceTerms). The place of the model of a Mach number.
class SideTable
{
public:
    SideTable() = default;
    // `machs`: those of the trim and divergence cases of the run (the subsonic model alone without any);
    // `isPerSupersonicMach`: a model for each Mach number above 1.
    SideTable(std::span<const double> machs, bool isPerSupersonicMach)
    {
        const auto add = [&](aero::FlowRegime regime, std::optional<double> mach)
        {
            for (const Key& key : m_keys)
                if (key.regime == regime && key.mach == mach)
                    return;
            m_keys.push_back({regime, mach});
        };
        for (const double mach : machs)
        {
            const aero::FlowRegime regime = aero::flowRegimeOf(mach);
            add(regime, regime == aero::FlowRegime::Supersonic && isPerSupersonicMach ? std::optional<double>(mach)
                                                                                         : std::nullopt);
        }
        if (m_keys.empty())
            add(aero::FlowRegime::Subsonic, std::nullopt);
    }

    [[nodiscard]] std::size_t size() const noexcept { return m_keys.size(); }
    [[nodiscard]] aero::FlowRegime regimeOf(std::size_t index) const noexcept { return m_keys[index].regime; }
    // The Mach number the model of `index` is built for: its own above Mach 1, or nothing for a whole regime.
    [[nodiscard]] std::optional<double> machOf(std::size_t index) const noexcept { return m_keys[index].mach; }
    // The model of a Mach number of the run. Throws std::logic_error for another.
    [[nodiscard]] std::size_t indexOf(double mach) const
    {
        const aero::FlowRegime regime = aero::flowRegimeOf(mach);
        for (std::size_t index = 0; index < m_keys.size(); ++index)
            if (m_keys[index].regime == regime && (!m_keys[index].mach || *m_keys[index].mach == mach))
                return index;
        throw std::logic_error("trim: no aerodynamic model for the Mach number " + std::to_string(mach));
    }

private:
    struct Key
    {
        aero::FlowRegime regime = aero::FlowRegime::Subsonic;
        std::optional<double> mach;
    };
    std::vector<Key> m_keys; // bounded by the Mach numbers of the run
};

// The aerodynamic model of a run for one flow regime, or for one Mach number above 1 (SideTable): the boxes laid out
// for the steady method of the regime (the control and force points of the doublet lattice below Mach 1, of the
// panels of constant pressure above), and what is read on them. A run whose subcases have Mach numbers below and above
// 1 has two at least, on one structure. In destruction order (reverse of the declarations) the users go before what
// they borrow.
struct AeroSide
{
    std::unique_ptr<const aero::AeroBoxes> boxes;
    std::unique_ptr<const aero::TrimVariables> variables;
    std::unique_ptr<const aero::SplineMatrix> splines;
    // The direct matrix input (DownwashMatrix, AeroPressureMatrix, the weighting of the forces).
    std::unique_ptr<const aero::TrimCorrections> corrections;
    // The weighting of the theoretical forces, or the force map of the slender bodies; its name for messages; and the
    // identity, for the pressures given beside the lattice's.
    std::unique_ptr<const aero::ForceWeighting> weighting;
    std::string weightingName;
    std::unique_ptr<const aero::ForceWeighting> noWeighting;
    std::unique_ptr<const aero::HingeMoments> hinges;      // of the weighted forces
    std::unique_ptr<const aero::HingeMoments> plainHinges; // of the pressures a weighting leaves alone
    // The user-defined aerodynamics of the trim variables (AeroDownwash, AeroPressureVector, AeroForceVector).
    std::unique_ptr<const aero::UserVectors> userAerodynamics;
    std::vector<output::MonitorPoint1> monitors; // bounded by the monitor points
    // The MonitorDisplacement and the strips of the MonitorChordNormalCoeffs on the boxes of the regime.
    std::vector<output::MonitorDisplacementPoint> displacementMonitors; // bounded by the monitor points
    std::vector<output::ChordStripCoefficients> chordStrips;            // bounded by the monitor points
    // 6 × n: the resultants of the boxes on the rigid configuration (unsplined): the force A_j n_j at the force
    // point, or with a weighting the weighted loads at the centers of the boxes that this force becomes.
    linalg::DenseMatrix boxResultant;
};

// What a constraint set has in the space of the boxes of one flow regime.
struct GroupSide
{
    BoxFlexibility flexibility;
    std::unique_ptr<linalg::DenseLu> supportMass;    // m_rr = D_rᵀ·M·D_r (null without supports)
    linalg::DenseMatrix supportAccelerationsOfBoxes; // m_rr⁻¹·D_rᵀ·T (r × n)
    linalg::DenseMatrix relievedSlopes;              // E_R = E − (S·K⁻¹·M·D_r)·m_rr⁻¹·(D_rᵀ·T) (empty without supports)
    // D of the steady method at the Mach number of the last subcase that asked for it.
    std::optional<double> factorMach;
    linalg::DenseMatrix normalwash;
};

// One constraint set of a trim run: its structure (the full path's system, mass and l-set factor, or the condensed
// path's interface problem) and its flexibility in the space of the boxes of each aerodynamic model its subcases are
// on (by SideTable; null for a model none is on); a TrimLinearisation keeps it.
struct TrimGroup
{
    std::optional<assembly::SpcSet> spc;
    std::optional<ConstrainedSystem> system;
    std::optional<linalg::BlockSparseMatrix> mass;
    std::optional<FsetSolver> solver;
    std::unique_ptr<TrimStructure> structure;
    std::vector<std::unique_ptr<GroupSide>> sides; // one a model of the run
};

// A variable without user loads has no column of them.
constexpr std::size_t NO_COLUMN = static_cast<std::size_t>(-1);

// One subcase of a trim run as its derivatives read it (TrimLinearisation).
struct TrimSubcaseState
{
    base::EntityId label = 0;
    std::size_t group = 0;
    std::size_t side = 0; // the aerodynamic model of its Mach number (SideTable)
    double dynamicPressure = 0.0;
    double feedback = 0.0; // AEQR
    aero::TrimCase trimCase;
    std::vector<double> values; // the trimmed value of every variable of the trim case
    // The schedules of its scheduled control surfaces at its Mach number (aero::TrimSystem): their slope in the angle
    // of attack at the trimmed angle is what a design moves them by.
    std::vector<aero::TrimSchedule> schedules;
    // The loads on the structure beside those of the lattice (aero::UserVectors, and the pressures a weighting keeps
    // apart): the column of each variable (NO_COLUMN: none) and of the intercept, the loads of a unit value of each
    // column (g × c), their rate along the dynamic pressure (the part proportional to it, over it) and their resultant
    // on the supported motions (r × c); the pressures of each variable kept apart (n × m, empty: none apart); the loads
    // at the centers of the boxes of each variable, given on the aerodynamic mesh per unit q (2n × m, two a box as
    // aero::UserVariableVectors::centerLoads; empty: none).
    std::vector<std::size_t> loadColumnOf;
    std::size_t interceptLoadColumn = NO_COLUMN;
    linalg::DenseMatrix userLoads;
    linalg::DenseMatrix userLoadRates;
    linalg::DenseMatrix userSupportLoads;
    linalg::DenseMatrix given;
    linalg::DenseMatrix givenCenter;
    // The trimmed pressures of the lattice and those kept apart from the weighting (empty: none apart), and the trimmed
    // loads at the centers given on the aerodynamic mesh, per unit q (2n, empty: none).
    std::vector<double> latticePressures;
    std::vector<double> givenPressures;
    std::vector<double> givenCenterLoads;
    // Whether a variable has the loads of an AeroForceVector, which the rate of the splines does not move.
    bool hasForceVectors = false;
    linalg::DenseMatrix equations;                     // r × m: q·D_rᵀ·T·Δcp_x − m_rr·ü_r(x)
    linalg::DenseMatrix restrained;                    // n × m: Δcp_x, supports held
    linalg::DenseMatrix unrestrained;                  // n × m: Δcp_x, free body (empty without supports)
    linalg::DenseMatrix accelerations;                 // r × m: ü_r(x)
    std::unique_ptr<linalg::DenseLu> restrainedFactor; // D − AEQR·q·E
    std::unique_ptr<linalg::DenseLu> freeFactor;       // D − AEQR·q·E_R (null without supports)
    std::vector<double> supportAccelerations;          // ü_r of the trimmed state
    std::vector<double> displacements;                 // u_g of the trimmed state
    std::vector<double> supportMotion;                 // D_r·ü_r
    // The hinge moment of the inertial loads M·D_r of a unit acceleration of each support DOF on the structural grid
    // points of each control surface (surfaces × r, zero without them): what the hinge moments take away.
    std::vector<double> inertialHinges;
    // The vectors of the elastic coefficients of a variable (TrimLinearisation::coefficientState), by
    // (variable, unrestrained), made at the first call.
    std::map<std::pair<std::size_t, bool>, std::pair<std::vector<double>, std::vector<double>>> coefficientStates;
};

// The divergence analysis of a subcase as its derivatives read it (TrimLinearisation::divergenceDirections): its
// constraint set and the roots found at each Mach number of its card.
struct DivergenceSubcaseState
{
    base::EntityId label = 0;
    std::size_t group = 0;
    std::vector<DivergenceMachResult> machs;
};

} // namespace oos::solutions::trim

namespace oos::solutions
{

// The parts of a trim run a TrimLinearisation keeps: the model, the aerodynamic models of the run (by trim::SideTable),
// the condensed path's parts, the constraint sets and the subcases, with the serial kernels of the later solves. In
// destruction order (reverse of the declarations) the users go before what they borrow.
struct TrimLinearisation::State
{
    std::unique_ptr<const AnalysisModel> model;
    trim::SideTable sideTable;
    std::vector<std::unique_ptr<trim::AeroSide>> sides; // one a model of sideTable
    aero::AeroReference reference;
    std::unique_ptr<const assembly::RigidBodyModes> rigidModes;
    std::unique_ptr<const linalg::DenseKernels> kernels;
    // The condensed path: what CondensedStatics borrows. The subcases of the run and their output plans, then on the
    // condensed path the load cases of the force vectors (a subcase each, with no output: TrimSolution::run).
    std::shared_ptr<const reduction::CondensationPlan> plan;
    std::vector<StaticSubcase> staticSubcases;
    std::vector<output::OutputPlan> outputPlans;
    std::vector<std::size_t> solved;
    std::vector<assembly::SpcSet> spcSets;
    std::unique_ptr<assembly::LoadVectorBuilder> loadBuilder;
    std::unique_ptr<CondensedStatics> condensed;
    std::vector<std::unique_ptr<trim::TrimGroup>> groups;
    std::vector<trim::TrimSubcaseState> subcases;
    std::vector<trim::DivergenceSubcaseState> divergences;
    // The structural hinge moment points of each control surface, by their place among the monitor points of a side.
    std::vector<std::vector<std::size_t>> surfaceStructurePoints;
};

} // namespace oos::solutions
