#pragma once

#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include "oos/base/math/Vec3.hpp"
#include <functional>

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace oos::assembly
{
struct LocalConstraintRows;
class ElementSet;
}
namespace oos::aero { class SplineMatrix; }

namespace oos::solutions
{

// The trimmed state of the subcases of a static aeroelastic run as a function of the structure, kept after the run for
// the design derivatives of SOL 200 SAERO (TrimOptions::keepsLinearisation: the derivative of the trim system). The
// structure K, M of a design point enters the trim of TrimSolution; the aerodynamic matrices (the doublet lattice or
// the panels of constant pressure D with the slender bodies, the splines T and S, the weighting of the forces and the
// force map of the bodies in T, the normalwash of the variables, the user-defined vectors and the schedules of the
// control surfaces) and the support modes D_r do not depend on a design of the structure at fixed node positions.
// TransferRate adds the explicit normalwash, load transfer and imposed motion for moving attachments in a restrained
// trim. With the trim equations of TrimSolution,
//     K·u = q·T·Δcp + Σ_x P_x·x_x − M·D_r·ü_r,    D·Δcp = W·x + AEQR·S·u,    D_rᵀ·(K·u) = 0,
// (P_x the loads of variable x beside the lattice's: its force vectors, and its pressures a weighting keeps apart),
// differentiating along a design direction p (∂K, ∂M the derivatives of the structure's matrices) gives the same
// equations for (du, dΔcp, dx, dü_r) with the pseudo-load Q = −∂K·u − ∂M·D_r·ü_r on the structure and the term
// −D_rᵀ·∂M·D_r·ü_r in the equilibrium of the supports, the fixed variables held (dx = 0), a linked variable
// by its link and a scheduled one by the slope of its schedule at the trimmed angle of attack:
//     dΔcp = Σ_x Δcp_x·dx_x + δΔcp(Q),    δΔcp(Q) = (D − AEQR·q·E)⁻¹·AEQR·S·K⁻¹·Q,    E = S·K⁻¹·T,
//     Σ_x A_x·dx_x + q·D_rᵀ·T·δΔcp(Q) − D_rᵀ·∂M·D_r·ü_r = 0     (A_x the column of variable x of the trim equations),
//     dü_r = Σ_x ü_r(x)·dx_x,    du = K⁻¹·(q·T·dΔcp + Σ_x P_x·dx_x − M·D_r·dü_r + Q).
// The elastic coefficients of the stability derivatives of a variable x are linear in its pressures Δcp_x, which
// solve the same equations with x = 1 and the supports held (restrained) or free (unrestrained), so that
//     restrained:    dΔcp_x = δΔcp(−∂K·u_x − ∂M·D_r·ü_r(x)),
//                    u_x = K⁻¹·(q·T·Δcp_x + P_x − M·D_r·ü_r(x)),
//     unrestrained:  dΔcp_x = (D − AEQR·q·E_R)⁻¹·AEQR·S·K⁻¹·(−∂K·u_x − R·∂M·D_r·a_x),
//                    u_x = K⁻¹·R·(q·T·Δcp_x + P_x),    a_x = m_rr⁻¹·D_rᵀ·(q·T·Δcp_x + P_x),
//                    R = I − M·D_r·m_rr⁻¹·D_rᵀ,
// (E_R = S·K⁻¹·R·T, m_rr = D_rᵀ·M·D_r: R carries the derivative of the relief, dR·P = −R·∂M·D_r·m_rr⁻¹·D_rᵀ·P).
// The caller forms −∂K·u and −∂M·w for the g-set vectors this class gives (Directions): the element derivatives are
// the design layer's; each derivative then costs one structural solve on the factor of the run (two with du).
//
// Memory: the run's parts stay reserved in its memory budget (the l-set factor, the flexibility of the boxes, the
// factors of the pressures, the trimmed displacements) until the last owner drops the linearisation; the budget must
// outlive it. The solves are serial (the run's thread pool may be gone): the same bits as the run for a given kernel.
//
// Thread-safety: none (a derivative solves on the kept factor). Ownership: owns the run's parts; borrows the snapshot
// of the run, which must outlive it.
class TrimLinearisation
{
public:
    struct State; // the parts of the run it keeps (TrimSolution)

    explicit TrimLinearisation(std::unique_ptr<State> state);
    TrimLinearisation(const TrimLinearisation&) = delete;
    TrimLinearisation& operator=(const TrimLinearisation&) = delete;
    TrimLinearisation(TrimLinearisation&&) = delete;
    TrimLinearisation& operator=(TrimLinearisation&&) = delete;
    ~TrimLinearisation();

    // The g-set vectors a derivative is formed along: the caller gives −∂K·displacements and −∂M·motions.
    struct Directions
    {
        std::span<const double> displacements;
        std::span<const double> motions;
    };
    // The derivative of the trimmed state along a design direction: every variable of the trim case in its order (the
    // fixed ones zero), the support accelerations ü_r, the pressures Δcp of the boxes (those of the lattice and those
    // given beside them, as TrimSubcaseResult::pressures), the part of them a weighting of the forces keeps apart
    // (empty: none), the loads given at the centers of the boxes per unit q (two a box, empty: none) and, when asked,
    // the g-set displacements (relative to the supports, as the trimmed ones).
    struct StateDerivative
    {
        std::vector<double> variables;
        std::vector<double> supportAccelerations;
        std::vector<double> pressures;
        std::vector<double> givenPressures;
        std::vector<double> givenCenterLoads;
        std::vector<double> displacements;
        std::vector<double> boxForces, boxMoments, hingeMoments;
    };

    using Velocity = std::function<base::Vec3(std::int32_t)>;
    struct TransferRate
    {
        std::vector<double> load, slopes, imposed;
    };
    [[nodiscard]] bool supportsTransferRates(bool movesElements) const;
    [[nodiscard]] const assembly::ElementSet& elementSet() const;
    // The aerodynamic model of a subcase, that of the flow regime of its Mach number (0 below Mach 1, 1 above): the
    // rate of the splines is that of the model of the subcase it is used for.
    [[nodiscard]] std::size_t aerodynamicModelOf(std::size_t subcase) const;
    // True when `velocity` moves a grid point of a spline of either flow regime (the splines depend on the places of
    // their grid points and of the boxes only, and a shape does not move the boxes).
    [[nodiscard]] bool movesSplinePoints(const Velocity& velocity) const;
    [[nodiscard]] aero::SplineMatrix splineRate(std::size_t subcase, const Velocity& velocity,
                                                base::MemoryBudget& budget) const;
    // The rate of the trimmed loads and slopes along a shape (`rate`: the rate of the splines), at the trimmed
    // pressures of the subcase; `spiders` the rates of the moving RigidInterpolation rows.
    [[nodiscard]] TransferRate transferRate(std::size_t subcase, const aero::SplineMatrix& rate,
                                            std::span<const assembly::LocalConstraintRows> spiders,
                                            base::MemoryBudget& budget) const;

    // The structural loads of a unit change of the dynamic pressure at fixed pressures: T·Δcp and the part of the
    // loads beside the lattice's proportional to q, over q. A coefficient direction (`variable`) uses its own pressure
    // distribution; the trimmed state (no `variable`) the trimmed one.
    [[nodiscard]] std::vector<double> dynamicPressureLoad(std::size_t subcase, std::optional<std::size_t> variable,
                                                          bool unrestrained) const;
    void recoverLoadDerivative(std::size_t subcase, StateDerivative& derivative, double dynamicPressure) const;

    // Whether a control surface has structural grid points (AeroControlSurfaceNodes), whose inertia its hinge moment
    // takes away: H = H_air − L(M·D_r·ü_r), L the hinge moment of a load on those points.
    [[nodiscard]] bool hasInertialHinges() const noexcept;
    // Adds to the hinge moments of `derivative` (those of the air, recoverLoadDerivative) the derivative of their
    // inertial part, dH = L(−∂M·D_r·ü_r) − Σ_k L(M·D_r·e_k)·dü_k: `massLoad` −∂M·D_r·ü_r, the change of the inertial
    // loads of the trimmed accelerations alone (no applied load, no gravity), and the support accelerations of the
    // derivative. Nothing without structural grid points.
    void addInertialHingeDerivative(std::size_t subcase, StateDerivative& derivative,
                                    std::span<const double> massLoad) const;

    struct CoefficientDerivative
    {
        std::array<double, 6> coefficients{};
        std::vector<double> displacements;
        std::vector<double> motions;
    };

    // The subcases, in the order of TrimResults::subcases.
    [[nodiscard]] std::vector<base::EntityId> subcases() const;
    [[nodiscard]] std::size_t gSetSize() const noexcept;
    // The applied inertial load P = M*a of a subcase, expressed as its acceleration a on the g set.
    // Empty when the selected load set has no inertial load.
    [[nodiscard]] std::vector<double> appliedAcceleration(std::size_t subcase, base::MemoryBudget& budget) const;
    // The labels of the trim case of a subcase (index into subcases()), in the order of TrimSubcaseResult::variables.
    [[nodiscard]] std::vector<std::string> variableLabels(std::size_t subcase) const;
    // Whether the subcase has FreeBodySupport DOFs (without, its unrestrained coefficients are zero).
    [[nodiscard]] bool hasSupports(std::size_t subcase) const;
    // The condensed unit that holds element `elementId`, 0 on the full path and for an element of a full unit or of the
    // connection system. The derivatives solve on the interface problem, which takes no load on the interior points of
    // a condensed unit: the pseudo-loads of a design variable must lie on full units (or on boundaries).
    [[nodiscard]] std::int64_t condensedUnitOf(base::EntityId elementId) const;

    // The trimmed state of a subcase: u and D_r·ü_r.
    [[nodiscard]] Directions trimmedState(std::size_t subcase) const;
    // Expand support accelerations to D_r * accelerations on the g set, at fixed support geometry.
    [[nodiscard]] std::vector<double> supportMotion(std::size_t subcase,
                                                    std::span<const double> accelerations) const;
    // The derivative of the trimmed state for −∂K·u (`stiffnessLoad`) and −∂M·D_r·ü_r (`inertialLoad`), g-set vectors
    // of trimmedState(subcase). Throws std::invalid_argument for vectors not of the g set.
    [[nodiscard]] StateDerivative stateDerivative(std::size_t subcase, std::span<const double> stiffnessLoad,
                                                  std::span<const double> inertialLoad, bool withDisplacements,
                                                  base::MemoryBudget& budget, const TransferRate* transfer = nullptr);

    // The vectors of the elastic coefficients of variable `variable` (index into variableLabels(subcase)): u_x and
    // D_r·ü_r(x) restrained, u_x and D_r·a_x unrestrained (the class comment); computed at the first call, kept.
    [[nodiscard]] Directions coefficientState(std::size_t subcase, std::size_t variable, bool isUnrestrained,
                                              base::MemoryBudget& budget);
    // The derivative of the six elastic coefficients (CX, CY, CZ, CMX, CMY, CMZ of StabilityDerivativeRow) of a
    // variable for −∂K·u_x (`stiffnessLoad`) and −∂M·w_x (`inertialLoad`) of coefficientState().
    [[nodiscard]] std::array<double, 6> coefficientDerivative(std::size_t subcase, std::size_t variable,
                                                              bool isUnrestrained,
                                                              std::span<const double> stiffnessLoad,
                                                              std::span<const double> inertialLoad,
                                                              base::MemoryBudget& budget);
    // Also returns du_x and dw_x for differentiating the coefficient equations a second time. The free-body
    // motion includes the derivative of its mass projection; restrained unit accelerations remain fixed.
    [[nodiscard]] CoefficientDerivative coefficientStateDerivative(
        std::size_t subcase, std::size_t variable, bool isUnrestrained, std::span<const double> stiffnessLoad,
        std::span<const double> inertialLoad, bool withDisplacements, base::MemoryBudget& budget);

    // The derivative of a divergence dynamic pressure along a design of the structure. A root q_D = 1/μ of a subcase's
    // divergence analysis (aero::DivergenceSystem) is an eigenvalue of E·p = μ·D·p, D the normalwash factors at its
    // Mach number and E = S·K⁻¹·T the slopes of its constraint set, the supports held. With z the left eigenvector
    // (zᵀ·E = μ·zᵀ·D), differentiating E·p = μ·D·p at fixed D and multiplying on the left by zᵀ (the terms in ∂p
    // cancel) gives, for a simple eigenvalue, dμ = zᵀ·∂E·p / (zᵀ·D·p); with ∂E = −S·K⁻¹·∂K·K⁻¹·T and K symmetric,
    //     dq_D = −dμ/μ² = q_D²·vᵀ·∂K·u / (zᵀ·D·p),    u = K⁻¹·T·p,    v = K⁻¹·Sᵀ·z:
    // u the deformation of the divergence mode, v that of the loads Sᵀ·z whose work is the slopes the left vector
    // weighs. The mass, the loads and the trim variables do not enter. `mode` u and `adjoint` v on the g set, and
    // `scale` q_D²/(zᵀ·D·p), so that dq_D = scale·vᵀ·∂K·u for the caller's ∂K.
    struct DivergenceDirections
    {
        std::vector<double> mode;
        std::vector<double> adjoint;
        double scale = 0.0;
    };
    // The subcases with a divergence analysis, in the order of TrimResults::divergence.
    [[nodiscard]] std::vector<base::EntityId> divergenceSubcases() const;
    // Root `root` (1 the lowest) at Mach number `machIndex` (index into the card's Mach numbers) of divergence subcase
    // `subcase`. Throws SolverError for a root the analysis did not find, a repeated root (whose derivative is not
    // that of one eigenvalue) or a defective one (zᵀ·D·p = 0).
    [[nodiscard]] DivergenceDirections divergenceDirections(base::EntityId subcase, std::size_t machIndex,
                                                            std::size_t root, base::MemoryBudget& budget) const;

private:
    std::unique_ptr<State> m_state;
};

} // namespace oos::solutions
