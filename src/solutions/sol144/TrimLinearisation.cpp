#include "oos/assembly/constraints/RigidShapeRate.hpp"
#include "oos/solutions/sol144/TrimLinearisation.hpp"

#include "TrimStructure.hpp"

#include "oos/aero/supersonic/ConstantPressurePanels.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace oos::solutions
{

using namespace trim;

namespace
{

void requireGSize(std::span<const double> values, std::size_t gSize, const char* what)
{
    if (values.size() != gSize)
        throw std::invalid_argument(base::concatenate({"TrimLinearisation: expected ", std::to_string(gSize), " ", what,
                                                       " (the g set), found ", std::to_string(values.size())}));
}

// The g-set loads of the forces q·Δcp_j·A_j of the pressures of the lattice through the splines, weighted first with
// a weighting of the forces and the force map of the slender bodies (the trimmed loads of TrimSolution::run), on the
// aerodynamic model `side` of the subcase.
std::vector<double> boxLoadsOf(const TrimLinearisation::State& state, const AeroSide& side,
                               std::span<const double> pressures, double q)
{
    const assembly::DofMap& dofMap = state.model->dofMap();
    const std::size_t n = side.boxes->size();
    std::vector<double> forces(n, 0.0); // bounded by the boxes
    for (std::size_t j = 0; j < n; ++j)
        forces[j] = q * pressures[j] * (*side.boxes)[j].area;
    std::vector<double> loads(static_cast<std::size_t>(dofMap.gSetSize()), 0.0);
    addPointLoads(structuralLoadsOf(*side.splines, *side.weighting, forces), dofMap, loads);
    return loads;
}

// Adds Σ_x values_x·columns(:, c_x) to `loads`, c_x the column of the loads of variable x beside the lattice's
// (TrimSubcaseState::loadColumnOf), `columns` its loads or their rates along q; `withIntercept`: the column of the
// intercept too, of value 1.
void addUserLoads(const TrimSubcaseState& subcase, const linalg::DenseMatrix& columns, std::span<const double> values,
                  bool withIntercept, std::span<double> loads)
{
    if (columns.columns() == 0)
        return;
    const auto addColumn = [&](std::size_t column, double value)
    {
        for (std::size_t dof = 0; dof < loads.size(); ++dof)
            loads[dof] += value * columns(dof, column);
    };
    for (std::size_t x = 0; x < values.size(); ++x)
        if (subcase.loadColumnOf[x] != NO_COLUMN && values[x] != 0.0)
            addColumn(subcase.loadColumnOf[x], values[x]);
    if (withIntercept && subcase.interceptLoadColumn != NO_COLUMN)
        addColumn(subcase.interceptLoadColumn, 1.0);
}

// Σ_x values_x·Δcp_e,x: the pressures a weighting keeps apart for the values `values` of the variables; empty when
// the subcase keeps none apart.
std::vector<double> givenPressuresOf(const TrimSubcaseState& subcase, std::span<const double> values)
{
    if (subcase.given.rows() == 0)
        return {};
    std::vector<double> pressures(subcase.given.rows(), 0.0); // bounded by the boxes
    for (std::size_t x = 0; x < values.size(); ++x)
        for (std::size_t j = 0; j < pressures.size(); ++j)
            pressures[j] += subcase.given(j, x) * values[x];
    return pressures;
}

// The forces q·Δcp·A of the pressures of the lattice at the force points of the boxes, through `rate` (the rate of
// the splines along a shape), weighted first as the trimmed loads are; and those of the pressures kept apart and the
// loads given at the centers per unit q (`center`, empty: none), as they are.
std::vector<aero::SplineMatrix::PointLoad> boxLoadRatesOf(const AeroSide& side, const aero::SplineMatrix& rate,
                                                          std::span<const double> lattice,
                                                          std::span<const double> given,
                                                          std::span<const double> center, double q)
{
    const std::size_t n = side.boxes->size();
    std::vector<double> forces(n, 0.0); // bounded by the boxes
    for (std::size_t j = 0; j < n; ++j)
        forces[j] = q * lattice[j] * (*side.boxes)[j].area;
    std::vector<aero::SplineMatrix::PointLoad> loads = structuralLoadsOf(rate, *side.weighting, forces);
    if (!given.empty())
    {
        for (std::size_t j = 0; j < n; ++j)
            forces[j] = q * given[j] * (*side.boxes)[j].area;
        const std::vector<aero::SplineMatrix::PointLoad> apart = rate.structuralLoads(forces);
        loads.insert(loads.end(), apart.begin(), apart.end());
    }
    if (!center.empty())
    {
        const aero::CenterLoads centerLoads = centerLoadsOf(center, q);
        const std::vector<aero::SplineMatrix::PointLoad> apart =
            rate.structuralLoads(centerLoads.forces, centerLoads.moments);
        loads.insert(loads.end(), apart.begin(), apart.end());
    }
    return loads;
}

// The inverse iteration of the vectors of a divergence root (divergenceDirections). The shift σ = μ·(1 + 10⁻⁸): each
// step multiplies the share of any other eigenvalue μ_i by |μ − σ|/|μ_i − σ|, 10⁻⁸·μ over the gap, while the pivots of
// the factor of E − σ·D stay well above rounding. The steps stop when the vector changes by less than
// DIVERGENCE_SETTLED (relative to its largest entry), at most DIVERGENCE_STEPS.
constexpr double DIVERGENCE_SHIFT = 1e-8;
constexpr double DIVERGENCE_SETTLED = 1e-13;
constexpr int DIVERGENCE_STEPS = 30;
// Two roots closer than this, relative to the larger, are one repeated root: its derivative is not that of one
// eigenvalue (and the gap would slow the iteration down).
constexpr double REPEATED_ROOT = 1e-6;
// zᵀ·D·p below this share of |z|·|D·p| is a defective root (its left and right vectors orthogonal through D).
constexpr double DEFECTIVE_ROOT = 1e-12;

// The right eigenvector of the pencil (E, D) at the eigenvalue nearest the shift, `shifted` the factor of E − σ·D:
// (E − σ·D)·x_{k+1} = D·x_k, x normalised by its largest entry. With `isLeft`, `shifted` the factor of (E − σ·D)ᵀ and
// D read transposed: the left eigenvector.
std::vector<double> inverseIteration(const linalg::DenseLu& shifted, const linalg::DenseMatrix& d, bool isLeft)
{
    const std::size_t n = d.rows();
    std::vector<double> x(n, 0.0); // bounded by the boxes
    std::vector<double> next(n, 0.0);
    for (std::size_t j = 0; j < n; ++j)
        x[j] = 1.0 + 0.5 * std::sin(1.0 + static_cast<double>(j)); // a start without the symmetry of the planform
    for (int step = 0; step < DIVERGENCE_STEPS; ++step)
    {
        for (std::size_t i = 0; i < n; ++i)
        {
            double sum = 0.0;
            for (std::size_t j = 0; j < n; ++j)
                sum += (isLeft ? d(j, i) : d(i, j)) * x[j];
            next[i] = sum;
        }
        shifted.solve(linalg::DenseMatrixView{next.data(), n, 1, n});
        std::size_t largest = 0;
        for (std::size_t i = 1; i < n; ++i)
            if (std::abs(next[i]) > std::abs(next[largest]))
                largest = i;
        const double scale = next[largest];
        double change = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            next[i] /= scale;
            change = std::max(change, std::abs(next[i] - x[i]));
        }
        x.swap(next);
        if (change <= DIVERGENCE_SETTLED)
            break;
    }
    return x;
}

} // namespace

TrimLinearisation::TrimLinearisation(std::unique_ptr<State> state) : m_state(std::move(state))
{
    if (!m_state || !m_state->model)
        throw std::invalid_argument("TrimLinearisation: expected the parts of a trim run, found none");
}

TrimLinearisation::~TrimLinearisation() = default;

std::vector<base::EntityId> TrimLinearisation::subcases() const
{
    std::vector<base::EntityId> labels;
    for (const TrimSubcaseState& subcase : m_state->subcases)
        labels.push_back(subcase.label);
    return labels;
}

std::size_t TrimLinearisation::gSetSize() const noexcept
{
    return static_cast<std::size_t>(m_state->model->dofMap().gSetSize());
}

std::vector<double> TrimLinearisation::appliedAcceleration(std::size_t subcase,
                                                            base::MemoryBudget& budget) const
{
    const auto& selected = m_state->staticSubcases.at(subcase).load;
    if (!selected || !m_state->loadBuilder ||
        !m_state->loadBuilder->hasFamilyLoads(*selected, assembly::LoadFamily::Inertial))
        return {};
    std::vector<double> acceleration(gSetSize(), 0.0);
    base::DiagnosticSink sink;
    m_state->loadBuilder->addInertialAccelerations(*selected, acceleration, budget, sink);
    return acceleration;
}

std::vector<std::string> TrimLinearisation::variableLabels(std::size_t subcase) const
{
    std::vector<std::string> labels;
    for (const aero::TrimSetting& setting : m_state->subcases.at(subcase).trimCase.settings)
        labels.push_back(setting.label);
    return labels;
}

bool TrimLinearisation::hasSupports(std::size_t subcase) const
{
    return m_state->groups[m_state->subcases.at(subcase).group]->structure->supportCount() > 0;
}

std::int64_t TrimLinearisation::condensedUnitOf(base::EntityId elementId) const
{
    if (!m_state->plan)
        return 0;
    for (const reduction::UnitPlan& unit : m_state->plan->units())
        if (unit.decision == reduction::UnitDecision::Condensed &&
            std::binary_search(unit.elementIds.begin(), unit.elementIds.end(), elementId))
            return unit.unitId;
    return 0;
}

TrimLinearisation::Directions TrimLinearisation::trimmedState(std::size_t subcase) const
{
    const TrimSubcaseState& state = m_state->subcases.at(subcase);
    return {state.displacements, state.supportMotion};
}

std::vector<double> TrimLinearisation::supportMotion(std::size_t subcase,
                                                     std::span<const double> accelerations) const
{
    const auto& state = m_state->subcases.at(subcase);
    const auto& modes = m_state->groups[state.group]->structure->supportModes();
    if (accelerations.size() != modes.columns())
        throw std::invalid_argument("trim support acceleration count does not match the support modes");
    std::vector<double> motion(gSetSize(), 0.0);
    for (std::size_t k = 0; k < accelerations.size(); ++k)
        for (std::size_t dof = 0; dof < motion.size(); ++dof)
            motion[dof] += modes(dof, k) * accelerations[k];
    return motion;
}

namespace
{

// δΔcp(Q) = F⁻¹·AEQR·S·K⁻¹·Q of a structural load Q = load − M·D_r·accelerations (g set; `accelerations` of the
// supports, empty for none), F the factor of the pressures of the restrained structure (D − AEQR·q·E) or of the free
// one (D − AEQR·q·E_R): the pressures the structure's deformation under Q adds (TrimLinearisation class comment). The
// inertial part goes to the structure as accelerations, not as loads: the condensed path forms it from the units'
// inertial patterns, its loads on the interior points of the condensed units being refused.
std::vector<double> particularPressures(const TrimLinearisation::State& state, TrimGroup& group,
                                        const TrimSubcaseState& subcase, std::span<const double> load,
                                        std::span<const double> accelerations, bool isUnrestrained,
                                        base::MemoryBudget& budget, std::span<const double> slopeRate = {})
{
    const assembly::DofMap& dofMap = state.model->dofMap();
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    const AeroSide& side = *state.sides[subcase.side]; // the aerodynamic model of the subcase's Mach number
    const std::size_t n = side.boxes->size();
    linalg::DenseMatrix loads(budget, gSize, 1, "trim derivative load");
    std::copy(load.begin(), load.end(), &loads(0, 0));
    const std::size_t r = group.structure->supportCount();
    linalg::DenseMatrix motions(budget, r, accelerations.empty() ? 0 : 1, "trim derivative accelerations");
    for (std::size_t k = 0; k < motions.rows() && !accelerations.empty(); ++k)
        motions(k, 0) = accelerations[k];
    linalg::DenseMatrix displacements(budget, gSize, 1, "trim derivative deformation");
    group.structure->solve(loads.view(), motions.view(), displacements.view(), false, budget);
    linalg::DenseMatrix pressures(budget, n, 1, "trim derivative pressures");
    slopesOf(*side.splines, dofMap, std::span<const double>(&displacements(0, 0), gSize), pressures.view(), 0);
    for (std::size_t j = 0; j < n; ++j)
        pressures(j, 0) = subcase.feedback * (pressures(j, 0) + (slopeRate.empty() ? 0.0 : slopeRate[j]));
    (isUnrestrained ? subcase.freeFactor : subcase.restrainedFactor)->solve(pressures.view());
    return std::vector<double>(&pressures(0, 0), &pressures(0, 0) + n);
}

} // namespace

const assembly::ElementSet& TrimLinearisation::elementSet() const
{
    return m_state->model->elementSet();
}

bool TrimLinearisation::supportsTransferRates(bool movesElements) const
{
    if (m_state->condensed)
        return false;
    for (const auto& group : m_state->groups)
    {
        if (!group->system || group->structure->supportCount())
            return false;
        const auto* formulation = group->system->formulationConstraints();
        if (movesElements && (group->structure->gm().hasFormulationRows() ||
                              (formulation && !formulation->excludedDofs().empty())))
            return false;
    }
    // Applied and thermal loads move with the grid points and the elements a shape moves.
    for (const auto& subcase : m_state->staticSubcases)
        if (subcase.load || subcase.temperatureLoad)
            return false;
    // The loads of a force vector are given on the structure: a shape moves the grid points they act on.
    for (const TrimSubcaseState& subcase : m_state->subcases)
        if (subcase.hasForceVectors)
            return false;
    for (const auto& side : m_state->sides)
    {
        if (!side) // no subcase in this flow regime
            continue;
        for (const auto& spline : side->splines->splines())
            if (!spline.geometry && !spline.beamGeometry)
                return false;
    }
    const auto& snapshot = m_state->model->snapshot();
    if (snapshot.hasTable(input::TableRole::RigidElements))
    {
        const auto& rigid = snapshot.rigidElements();
        const auto types = rigid.types();
        for (std::int64_t i = 0; i < rigid.rowCount(); ++i)
            if (types[i] != "RigidInterpolation")
                return false;
    }
    return true;
}

std::size_t TrimLinearisation::aerodynamicModelOf(std::size_t subcase) const
{
    return m_state->subcases.at(subcase).side;
}

bool TrimLinearisation::movesSplinePoints(const Velocity& velocity) const
{
    for (const auto& side : m_state->sides)
    {
        if (!side) // no subcase in this flow regime
            continue;
        for (const auto& spline : side->splines->splines())
            for (const std::int32_t node : spline.nodes)
            {
                const base::Vec3 move = velocity(node);
                if (move[0] != 0.0 || move[1] != 0.0 || move[2] != 0.0)
                    return true;
            }
    }
    return false;
}

aero::SplineMatrix TrimLinearisation::splineRate(std::size_t subcase, const aero::SplineMatrix::Velocity& velocity,
                                                 base::MemoryBudget& budget) const
{
    return m_state->sides[m_state->subcases.at(subcase).side]->splines->derivative(velocity, budget);
}

TrimLinearisation::TransferRate TrimLinearisation::transferRate(std::size_t subcase, const aero::SplineMatrix& rate,
                                                                std::span<const assembly::LocalConstraintRows> spiders,
                                                                base::MemoryBudget& budget) const
{
    const auto& state = m_state->subcases.at(subcase);
    const AeroSide& side = *m_state->sides[state.side];
    const auto& system = *m_state->groups[state.group]->system;
    const auto& map = m_state->model->dofMap();
    const auto& gm = system.gm();
    const std::size_t n = side.boxes->size();
    TransferRate result;
    result.load.resize(gSetSize());
    addPointLoads(boxLoadRatesOf(side, rate, state.latticePressures, state.givenPressures, state.givenCenterLoads,
                                 state.dynamicPressure),
                  map, result.load);
    linalg::DenseMatrix slopes(budget, n, 1, "explicit spline normalwash rate");
    slopesOf(rate, map, state.displacements, slopes.view(), 0);
    result.slopes.assign(slopes.data(), slopes.data() + n);
    if (!spiders.empty())
    {
        // E expands independent DOFs. du = E dv + dE v. The reduced right hand side contains
        // dE^T(P-Ku) - E^T K dE v in addition to the derivative of the applied aero load. P: the trimmed loads of the
        // lattice and those beside them (the pressures kept apart; force vectors have no rate here).
        result.imposed = assembly::imposedRate(gm, spiders, state.displacements);
        system.fillExcluded(result.imposed);
        std::vector<double> product(gSetSize());
        std::vector<double> residual = boxLoadsOf(*m_state, side, state.latticePressures, state.dynamicPressure);
        addUserLoads(state, state.userLoads, state.values, true, residual);
        system.kgg().multiply(result.imposed, product);
        for (std::size_t i = 0; i < product.size(); ++i)
            result.load[i] -= product[i];
        system.kgg().multiply(state.displacements, product);
        for (std::size_t i = 0; i < product.size(); ++i)
            residual[i] -= product[i];
        for (auto parent : gm.chainOrder())
            for (const auto& term : gm.relationTerms(parent))
                residual[term.dof] += term.coefficient * residual[gm.mDofs()[parent]];
        for (const auto& spider : spiders)
            for (std::size_t i = 0; i < spider.size(); ++i)
                for (const auto& term : spider.row(i))
                    result.load[term.dof] += term.coefficient * residual[spider.dependents[i]];
        slopesOf(*side.splines, map, result.imposed, slopes.view(), 0);
        for (std::size_t i = 0; i < n; ++i)
            result.slopes[i] += slopes(i, 0);
    }
    return result;
}

std::vector<double> TrimLinearisation::dynamicPressureLoad(std::size_t subcase, std::optional<std::size_t> variable,
                                                           bool unrestrained) const
{
    const auto& state = m_state->subcases.at(subcase);
    const AeroSide& side = *m_state->sides[state.side];
    // The loads of the lattice are q times those of its pressures; beside them, the part of the user loads
    // proportional to q (the pressures kept apart, the force vectors per unit of q).
    if (!variable)
    {
        std::vector<double> loads = boxLoadsOf(*m_state, side, state.latticePressures, 1.0);
        addUserLoads(state, state.userLoadRates, state.values, true, loads);
        return loads;
    }
    const auto& columns = unrestrained ? state.unrestrained : state.restrained;
    std::vector<double> loads =
        boxLoadsOf(*m_state, side, {columns.data() + *variable * columns.leadingDimension(), columns.rows()}, 1.0);
    std::vector<double> unit(state.trimCase.settings.size(), 0.0);
    unit[*variable] = 1.0;
    addUserLoads(state, state.userLoadRates, unit, false, loads);
    return loads;
}

void TrimLinearisation::recoverLoadDerivative(std::size_t subcase, StateDerivative& derivative,
                                              double dynamicPressure) const
{
    const AeroSide& side = *m_state->sides[m_state->subcases.at(subcase).side];
    // The pressures of the lattice give the weighted forces and moments at the centers of the boxes, as the trimmed
    // ones of TrimSolution::run (the moment of the output is minus the one that works in the slope); those kept apart
    // their forces as they are.
    std::vector<double> lattice = derivative.pressures; // bounded by the boxes
    addGivenOnLiftingBoxes(*side.boxes, lattice, derivative.givenPressures, -1.0);
    boxResultants(*side.boxes, lattice, dynamicPressure, derivative.boxForces, derivative.boxMoments);
    if (!side.weighting->isIdentity())
    {
        const aero::CenterLoads weighted = side.weighting->centerLoadsOf(derivative.boxForces);
        derivative.boxForces = weighted.forces;
        for (std::size_t j = 0; j < derivative.boxMoments.size(); ++j)
            derivative.boxMoments[j] = -weighted.moments[j];
    }
    derivative.hingeMoments = side.hinges->momentsOf(lattice, dynamicPressure);
    // The loads given at the centers move with their variables, as they are.
    if (!derivative.givenCenterLoads.empty())
    {
        const aero::CenterLoads center = centerLoadsOf(derivative.givenCenterLoads, dynamicPressure);
        addCenterLoadsToResults(center, derivative.boxForces, derivative.boxMoments);
        const std::vector<double> hinges = side.plainHinges->momentsOf(center);
        for (std::size_t s = 0; s < hinges.size(); ++s)
            derivative.hingeMoments[s] += hinges[s];
    }
    if (derivative.givenPressures.empty())
        return;
    std::vector<double> forces;  // bounded by the boxes
    std::vector<double> moments; // bounded by the boxes
    boxResultants(*side.boxes, derivative.givenPressures, dynamicPressure, forces, moments);
    const std::vector<double> hinges = side.plainHinges->momentsOf(derivative.givenPressures, dynamicPressure);
    for (std::size_t j = 0; j < forces.size(); ++j)
    {
        derivative.boxForces[j] += forces[j];
        derivative.boxMoments[j] += moments[j];
    }
    for (std::size_t s = 0; s < hinges.size(); ++s)
        derivative.hingeMoments[s] += hinges[s];
}

bool TrimLinearisation::hasInertialHinges() const noexcept
{
    return std::any_of(m_state->surfaceStructurePoints.begin(), m_state->surfaceStructurePoints.end(),
                       [](const std::vector<std::size_t>& points) { return !points.empty(); });
}

void TrimLinearisation::addInertialHingeDerivative(std::size_t subcase, StateDerivative& derivative,
                                                   std::span<const double> massLoad) const
{
    constexpr std::size_t HINGE_MOMENT_AXIS = 4; // the moment about the hinge line, y of the component's system
    const trim::TrimSubcaseState& state = m_state->subcases.at(subcase);
    const trim::AeroSide& side = *m_state->sides[state.side];
    const std::size_t r = derivative.supportAccelerations.size();
    const std::size_t surfaces = m_state->surfaceStructurePoints.size();
    if (derivative.hingeMoments.size() < surfaces || state.inertialHinges.size() < surfaces * r)
        return;
    for (std::size_t surface = 0; surface < surfaces; ++surface)
    {
        double moment = 0.0;
        if (!massLoad.empty())
            for (const std::size_t point : m_state->surfaceStructurePoints[surface])
                moment += side.monitors[point].loadsOfStructure(massLoad)[HINGE_MOMENT_AXIS];
        for (std::size_t k = 0; k < r; ++k)
            moment -= state.inertialHinges[surface * r + k] * derivative.supportAccelerations[k];
        derivative.hingeMoments[surface] += moment;
    }
}

TrimLinearisation::StateDerivative TrimLinearisation::stateDerivative(
    std::size_t subcase, std::span<const double> stiffnessLoad, std::span<const double> inertialLoad,
    bool withDisplacements, base::MemoryBudget& budget, const TransferRate* transfer)
{
    TrimSubcaseState& state = m_state->subcases.at(subcase);
    TrimGroup& group = *m_state->groups[state.group];
    GroupSide& groupSide = *group.sides[state.side]; // the set on the aerodynamic model of the subcase
    const std::size_t gSize = gSetSize();
    requireGSize(stiffnessLoad, gSize, "stiffness pseudo-loads");
    requireGSize(inertialLoad, gSize, "inertial pseudo-loads");
    const std::size_t n = m_state->sides[state.side]->boxes->size();
    const std::size_t r = group.structure->supportCount();
    const std::size_t m = state.trimCase.settings.size();
    const double q = state.dynamicPressure;

    // Q = −∂K·u − ∂M·D_r·ü_r, its pressures δΔcp(Q), and the constant of the trim equations: q·D_rᵀ·T·δΔcp(Q) +
    // D_rᵀ·(−∂M·D_r·ü_r).
    std::vector<double> load(gSize, 0.0);
    for (std::size_t dof = 0; dof < gSize; ++dof)
        load[dof] = stiffnessLoad[dof] + inertialLoad[dof] + (transfer ? transfer->load[dof] : 0.0);
    const std::vector<double> particular =
        particularPressures(*m_state, group, state, load, {}, false, budget,
                            transfer ? std::span<const double>(transfer->slopes) : std::span<const double>{});
    std::vector<double> constant(r, 0.0);
    const linalg::DenseMatrix& modes = group.structure->supportModes();
    for (std::size_t k = 0; k < r; ++k)
    {
        double aerodynamic = 0.0;
        for (std::size_t j = 0; j < n; ++j)
            aerodynamic += groupSide.flexibility.supportLoads(k, j) * particular[j];
        double inertial = 0.0;
        for (std::size_t dof = 0; dof < gSize; ++dof)
            inertial += modes(dof, k) * inertialLoad[dof];
        constant[k] = q * aerodynamic + inertial;
    }
    // The free variables of the same trim system, the fixed ones held (their values do not move with the design), the
    // linked ones by their links, and the scheduled ones by the slope of their schedule at the trimmed angle of attack
    // (the line of the interval it is in moves with it).
    aero::TrimCase held = state.trimCase;
    for (aero::TrimSetting& setting : held.settings)
        if (setting.state == aero::TrimVariableState::Fixed)
            setting.value = 0.0;
    const std::optional<std::size_t> angle = state.trimCase.find(aero::AERODYNAMIC_RIGID_BODY_LABELS[0]);
    const double trimmedAngle = angle ? state.values[*angle] : 0.0;
    std::vector<aero::TrimSchedule> tangents; // bounded by the control surfaces
    for (const aero::TrimSchedule& schedule : state.schedules)
        tangents.push_back(schedule.tangentAt(trimmedAngle));
    aero::TrimSystemInputs inputs;
    inputs.equations = &state.equations;
    inputs.constant = constant;
    inputs.schedules = tangents;

    StateDerivative derivative;
    derivative.variables = aero::TrimSystem::solve(held, inputs, budget).values;
    derivative.supportAccelerations.assign(r, 0.0);
    derivative.pressures = particular;
    for (std::size_t x = 0; x < m; ++x)
    {
        for (std::size_t k = 0; k < r; ++k)
            derivative.supportAccelerations[k] += state.accelerations(k, x) * derivative.variables[x];
        for (std::size_t j = 0; j < n; ++j)
            derivative.pressures[j] += state.restrained(j, x) * derivative.variables[x];
    }
    // The pressures a weighting keeps apart move with their variables; they join the pressures of the derivative (as
    // the trimmed pressures hold them) after the loads of the lattice's are formed.
    derivative.givenPressures = givenPressuresOf(state, derivative.variables);
    derivative.givenCenterLoads = combinedColumns(state.givenCenter, derivative.variables);
    const aero::AeroBoxes& boxes = *m_state->sides[state.side]->boxes;
    const auto addGiven = [&derivative, &boxes]
    { addGivenOnLiftingBoxes(boxes, derivative.pressures, derivative.givenPressures); };
    if (!withDisplacements)
    {
        addGiven();
        return derivative;
    }

    // du = K⁻¹·(q·T·dΔcp + Σ_x P_x·dx_x − M·D_r·dü_r + Q), every DOF the outputs read (the condensed path
    // recovers its units); P_x the loads of variable x beside the lattice's (its force vectors, its pressures kept
    // apart).
    std::vector<double> boxLoads = boxLoadsOf(*m_state, *m_state->sides[state.side], derivative.pressures, q);
    addUserLoads(state, state.userLoads, derivative.variables, false, boxLoads);
    addGiven();
    linalg::DenseMatrix loads(budget, gSize, 1, "trim derivative loads");
    for (std::size_t dof = 0; dof < gSize; ++dof)
        loads(dof, 0) = boxLoads[dof] + load[dof];
    linalg::DenseMatrix accelerations(budget, r, r > 0 ? 1 : 0, "trim derivative accelerations");
    for (std::size_t k = 0; k < r; ++k)
        accelerations(k, 0) = derivative.supportAccelerations[k];
    linalg::DenseMatrix displacements(budget, gSize, 1, "trim derivative displacements");
    group.structure->solve(loads.view(), accelerations.view(), displacements.view(), true, budget);
    derivative.displacements.assign(&displacements(0, 0), &displacements(0, 0) + gSize);
    if (transfer && !transfer->imposed.empty())
        for (std::size_t i = 0; i < gSize; ++i)
            derivative.displacements[i] += transfer->imposed[i];
    return derivative;
}

TrimLinearisation::Directions TrimLinearisation::coefficientState(std::size_t subcase, std::size_t variable,
                                                                  bool isUnrestrained, base::MemoryBudget& budget)
{
    TrimSubcaseState& state = m_state->subcases.at(subcase);
    TrimGroup& group = *m_state->groups[state.group];
    GroupSide& groupSide = *group.sides[state.side]; // the set on the aerodynamic model of the subcase
    if (variable >= state.trimCase.settings.size())
        throw std::invalid_argument(base::concatenate({"TrimLinearisation: expected a variable of the trim case (",
                                                       std::to_string(state.trimCase.settings.size()),
                                                       "), found index ", std::to_string(variable)}));
    const std::size_t r = group.structure->supportCount();
    if (isUnrestrained && r == 0)
        throw std::invalid_argument(
            "TrimLinearisation: the unrestrained coefficients need FreeBodySupport DOFs; the subcase has "
            "none");
    const auto key = std::make_pair(variable, isUnrestrained);
    if (const auto found = state.coefficientStates.find(key); found != state.coefficientStates.end())
        return {found->second.first, found->second.second};

    const std::size_t gSize = gSetSize();
    const std::size_t n = m_state->sides[state.side]->boxes->size();
    const double q = state.dynamicPressure;
    linalg::DenseMatrix& column = isUnrestrained ? state.unrestrained : state.restrained;
    // The loads of a unit value of the variable: those of its pressures, and P_x beside them (its force vectors, its
    // pressures kept apart), which do not depend on the design.
    std::vector<double> boxLoads =
        boxLoadsOf(*m_state, *m_state->sides[state.side], std::span<const double>(&column(0, variable), n), q);
    std::vector<double> unit(state.trimCase.settings.size(), 0.0);
    unit[variable] = 1.0;
    addUserLoads(state, state.userLoads, unit, false, boxLoads);
    const std::size_t loadColumn = state.loadColumnOf.empty() ? NO_COLUMN : state.loadColumnOf[variable];
    // ü_r(x) restrained; a_x = m_rr⁻¹·D_rᵀ·(q·T·Δcp_x + P_x) unrestrained (the inertia of the free body).
    linalg::DenseMatrix accelerations(budget, r, r > 0 ? 1 : 0, "coefficient accelerations");
    for (std::size_t k = 0; k < r; ++k)
    {
        if (!isUnrestrained)
        {
            accelerations(k, 0) = state.accelerations(k, variable);
            continue;
        }
        double work = 0.0;
        for (std::size_t j = 0; j < n; ++j)
            work += groupSide.flexibility.supportLoads(k, j) * column(j, variable);
        accelerations(k, 0) = q * work + (loadColumn != NO_COLUMN ? state.userSupportLoads(k, loadColumn) : 0.0);
    }
    if (isUnrestrained)
        groupSide.supportMass->solve(accelerations.view());
    linalg::DenseMatrix loads(budget, gSize, 1, "coefficient loads");
    std::copy(boxLoads.begin(), boxLoads.end(), &loads(0, 0));
    linalg::DenseMatrix displacements(budget, gSize, 1, "coefficient displacements");
    group.structure->solve(loads.view(), accelerations.view(), displacements.view(), false, budget);
    std::vector<double> motion(gSize, 0.0);
    const linalg::DenseMatrix& modes = group.structure->supportModes();
    for (std::size_t k = 0; k < r; ++k)
        for (std::size_t dof = 0; dof < gSize; ++dof)
            motion[dof] += modes(dof, k) * accelerations(k, 0);
    auto& entry = state.coefficientStates[key];
    entry.first.assign(&displacements(0, 0), &displacements(0, 0) + gSize);
    entry.second = std::move(motion);
    return {entry.first, entry.second};
}

std::array<double, 6> TrimLinearisation::coefficientDerivative(std::size_t subcase, std::size_t variable,
                                                               bool isUnrestrained,
                                                               std::span<const double> stiffnessLoad,
                                                               std::span<const double> inertialLoad,
                                                               base::MemoryBudget& budget)
{
    return coefficientStateDerivative(subcase, variable, isUnrestrained, stiffnessLoad, inertialLoad,
                                      false, budget).coefficients;
}

TrimLinearisation::CoefficientDerivative TrimLinearisation::coefficientStateDerivative(
    std::size_t subcase, std::size_t variable, bool isUnrestrained, std::span<const double> stiffnessLoad,
    std::span<const double> inertialLoad, bool withDisplacements, base::MemoryBudget& budget)
{
    TrimSubcaseState& state = m_state->subcases.at(subcase);
    TrimGroup& group = *m_state->groups[state.group];
    GroupSide& groupSide = *group.sides[state.side]; // the set on the aerodynamic model of the subcase
    const std::size_t gSize = gSetSize();
    requireGSize(stiffnessLoad, gSize, "stiffness pseudo-loads");
    requireGSize(inertialLoad, gSize, "inertial pseudo-loads");
    (void)coefficientState(subcase, variable, isUnrestrained, budget); // checks the variable and the supports
    const std::size_t r = group.structure->supportCount();
    std::vector<double> relief;
    if (isUnrestrained)
    {
        // R·y = y − M·D_r·m_rr⁻¹·D_rᵀ·y: the derivative of the relief of the free body, its inertia M·D_r·p that of
        // the support accelerations p = m_rr⁻¹·D_rᵀ·y.
        const linalg::DenseMatrix& modes = group.structure->supportModes();
        linalg::DenseMatrix projection(budget, r, 1, "relieved inertia");
        for (std::size_t k = 0; k < r; ++k)
        {
            double work = 0.0;
            for (std::size_t dof = 0; dof < gSize; ++dof)
                work += modes(dof, k) * inertialLoad[dof];
            projection(k, 0) = work;
        }
        groupSide.supportMass->solve(projection.view());
        relief.assign(&projection(0, 0), &projection(0, 0) + r);
    }
    std::vector<double> load(gSize, 0.0);
    for (std::size_t dof = 0; dof < gSize; ++dof)
        load[dof] = inertialLoad[dof] + stiffnessLoad[dof];
    const std::vector<double> pressures =
        particularPressures(*m_state, group, state, load, relief, isUnrestrained, budget);
    CoefficientDerivative derivative;
    derivative.coefficients = aero::ReferenceCoefficients::of(
        m_state->reference, combine(groupSide.flexibility.structuralResultant, pressures));
    if (!withDisplacements)
        return derivative;

    // m_rr * a_x' = D_r^T (q T cp_x' - M' w_x). The second term is inertialLoad, whose projected
    // contribution was already used in relief above. Restrained coefficient accelerations are prescribed.
    const auto boxLoads = boxLoadsOf(*m_state, *m_state->sides[state.side], pressures, state.dynamicPressure);
    linalg::DenseMatrix accelerations(budget, r, r > 0 ? 1 : 0, "coefficient tangent accelerations");
    if (isUnrestrained)
    {
        const auto& modes = group.structure->supportModes();
        for (std::size_t k = 0; k < r; ++k)
        {
            double work = 0.0;
            for (std::size_t dof = 0; dof < gSize; ++dof)
                work += modes(dof, k) * (boxLoads[dof] + inertialLoad[dof]);
            accelerations(k, 0) = work;
        }
        groupSide.supportMass->solve(accelerations.view());
    }
    else
        for (std::size_t k = 0; k < r; ++k)
            accelerations(k, 0) = 0.0;
    linalg::DenseMatrix loads(budget, gSize, 1, "coefficient tangent loads");
    for (std::size_t dof = 0; dof < gSize; ++dof)
        loads(dof, 0) = boxLoads[dof] + load[dof];
    linalg::DenseMatrix displacements(budget, gSize, 1, "coefficient tangent displacements");
    group.structure->solve(loads.view(), accelerations.view(), displacements.view(), false, budget);
    derivative.displacements.assign(&displacements(0, 0), &displacements(0, 0) + gSize);
    const std::span<const double> supportValues = r > 0 ? std::span<const double>(&accelerations(0, 0), r)
                                                       : std::span<const double>{};
    derivative.motions = supportMotion(subcase, supportValues);
    return derivative;
}

std::vector<base::EntityId> TrimLinearisation::divergenceSubcases() const
{
    std::vector<base::EntityId> labels;
    for (const DivergenceSubcaseState& divergence : m_state->divergences)
        labels.push_back(divergence.label);
    return labels;
}

TrimLinearisation::DivergenceDirections TrimLinearisation::divergenceDirections(base::EntityId subcase,
                                                                                std::size_t machIndex,
                                                                                std::size_t root,
                                                                                base::MemoryBudget& budget) const
{
    const auto isTheSubcase = [&](const DivergenceSubcaseState& candidate) { return candidate.label == subcase; };
    const auto found = std::find_if(m_state->divergences.begin(), m_state->divergences.end(), isTheSubcase);
    if (found == m_state->divergences.end() || machIndex >= found->machs.size())
        throw base::SolverError(base::concatenate({"the derivative of a divergence pressure: subcase ",
                                                   std::to_string(subcase),
                                                   " has no divergence analysis at that Mach number"}));
    const DivergenceMachResult& result = found->machs[machIndex];
    const std::vector<double>& roots = result.dynamicPressures;
    const std::string where = base::concatenate({"the derivative of divergence root ", std::to_string(root),
                                                 " of subcase ", std::to_string(subcase), " at Mach ",
                                                 std::to_string(result.mach)});
    if (root < 1 || root > roots.size())
        throw base::SolverError(base::concatenate({where, ": the analysis found ", std::to_string(roots.size()),
                                                   " roots there"}));
    const double q = roots[root - 1];
    for (const std::size_t other : {root - 1, root + 1})
        if (other >= 1 && other <= roots.size() &&
            std::abs(roots[other - 1] - q) <= REPEATED_ROOT * std::max(std::abs(q), std::abs(roots[other - 1])))
            throw base::SolverError(base::concatenate(
                {where, ": roots ", std::to_string(std::min(root, other)), " and ",
                 std::to_string(std::max(root, other)),
                 " are one repeated root, whose pressure has no derivative of its own; constrain the lower one"}));

    // The pencil (E, D) of the root: the slopes of its constraint set and the normalwash factors at its Mach number.
    const std::size_t sideIndex = m_state->sideTable.indexOf(result.mach);
    const AeroSide& side = *m_state->sides[sideIndex];
    TrimGroup& group = *m_state->groups[found->group];
    const linalg::DenseMatrix& slopes = group.sides[sideIndex]->flexibility.slopes;
    const aero::AeroBoxes& boxes = *side.boxes;
    const std::size_t n = boxes.size();
    const linalg::DenseMatrix d = aero::steadyNormalwashFactors(boxes, result.mach, m_state->reference.symmetryXz,
                                                                m_state->reference.symmetryXy, budget);
    const double sigma = (1.0 + DIVERGENCE_SHIFT) / q;
    linalg::DenseMatrix shifted(budget, n, n, "divergence shifted pencil");
    linalg::DenseMatrix transposed(budget, n, n, "divergence shifted pencil, transposed");
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i)
        {
            shifted(i, j) = slopes(i, j) - sigma * d(i, j);
            transposed(j, i) = shifted(i, j);
        }
    const linalg::DenseLu rightFactor(std::move(shifted), budget);
    const linalg::DenseLu leftFactor(std::move(transposed), budget);
    if (rightFactor.isSingular() || leftFactor.isSingular())
        throw base::SolverError(base::concatenate({where, ": the shifted pencil is singular"}));
    const std::vector<double> p = inverseIteration(rightFactor, d, false);
    const std::vector<double> z = inverseIteration(leftFactor, d, true);
    double zDp = 0.0;
    double zSize = 0.0;
    double dpSize = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        double dp = 0.0;
        for (std::size_t j = 0; j < n; ++j)
            dp += d(i, j) * p[j];
        zDp += z[i] * dp;
        zSize += std::abs(z[i]);
        dpSize = std::max(dpSize, std::abs(dp));
    }
    if (std::abs(zDp) <= DEFECTIVE_ROOT * zSize * dpSize)
        throw base::SolverError(base::concatenate({where, ": the root is defective (its left and right vectors are "
                                                          "orthogonal), and its pressure has no derivative"}));

    // u = K⁻¹·T·p (the forces p_j·A_j of the mode, weighted as the slopes E were made) and v = K⁻¹·Sᵀ·z, in one solve.
    const assembly::DofMap& dofMap = m_state->model->dofMap();
    const auto gSize = static_cast<std::size_t>(dofMap.gSetSize());
    linalg::DenseMatrix loads(budget, gSize, 2, "divergence loads");
    std::vector<double> forces(n, 0.0); // bounded by the boxes
    for (std::size_t j = 0; j < n; ++j)
        forces[j] = p[j] * boxes[j].area;
    addPointLoads(structuralLoadsOf(*side.splines, *side.weighting, forces), dofMap,
                  std::span<double>(&loads(0, 0), gSize));
    addPointLoads(side.splines->slopeLoads(z), dofMap, std::span<double>(&loads(0, 1), gSize));
    const linalg::DenseMatrix noAccelerations(budget, group.structure->supportCount(), 0, "no support accelerations");
    linalg::DenseMatrix displacements(budget, gSize, 2, "divergence mode and adjoint");
    group.structure->solve(loads.view(), noAccelerations.view(), displacements.view(), false, budget);
    DivergenceDirections directions;
    directions.mode.assign(&displacements(0, 0), &displacements(0, 0) + gSize);
    directions.adjoint.assign(&displacements(0, 1), &displacements(0, 1) + gSize);
    directions.scale = q * q / zDp;
    return directions;
}

} // namespace oos::solutions
