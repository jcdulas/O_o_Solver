#include "oos/assembly/constraints/RigidShapeRate.hpp"
#include "oos/solutions/sol144/TrimLinearisation.hpp"

#include "TrimStructure.hpp"

#include <algorithm>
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

// The g-set loads of the box forces q·Δcp_j·A_j through the splines (the trimmed loads of TrimSolution::run), on the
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
    addPointLoads(side.splines->structuralLoads(forces), dofMap, loads);
    return loads;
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
    for (const auto& subcase : m_state->staticSubcases)
        if (subcase.load)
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

aero::SplineMatrix TrimLinearisation::splineRate(std::size_t subcase, const aero::SplineMatrix::Velocity& velocity,
                                                 base::MemoryBudget& budget) const
{
    return m_state->sides[m_state->subcases.at(subcase).side]->splines->derivative(velocity, budget);
}

TrimLinearisation::TransferRate TrimLinearisation::transferRate(std::size_t subcase, const aero::SplineMatrix& rate,
                                                                std::span<const assembly::LocalConstraintRows> spiders,
                                                                std::span<const double> pressures,
                                                                base::MemoryBudget& budget) const
{
    const auto& state = m_state->subcases.at(subcase);
    const AeroSide& side = *m_state->sides[state.side];
    const auto& system = *m_state->groups[state.group]->system;
    const auto& map = m_state->model->dofMap();
    const auto& gm = system.gm();
    TransferRate result;
    result.load.resize(gSetSize());
    std::vector<double> forces(pressures.size());
    for (std::size_t i = 0; i < forces.size(); ++i)
        forces[i] = state.dynamicPressure * pressures[i] * (*side.boxes)[i].area;
    addPointLoads(rate.structuralLoads(forces), map, result.load);
    linalg::DenseMatrix slopes(budget, forces.size(), 1, "explicit spline normalwash rate");
    slopesOf(rate, map, state.displacements, slopes.view(), 0);
    result.slopes.assign(slopes.data(), slopes.data() + forces.size());
    if (!spiders.empty())
    {
        // E expands independent DOFs. du = E dv + dE v. The reduced right hand side contains
        // dE^T(P-Ku) - E^T K dE v in addition to the derivative of the applied aero load.
        result.imposed = assembly::imposedRate(gm, spiders, state.displacements);
        system.fillExcluded(result.imposed);
        std::vector<double> product(gSetSize());
        std::vector<double> residual = boxLoadsOf(*m_state, side, pressures, state.dynamicPressure);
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
        for (std::size_t i = 0; i < forces.size(); ++i)
            result.slopes[i] += slopes(i, 0);
    }
    return result;
}

std::vector<double> TrimLinearisation::dynamicPressureLoad(std::size_t subcase, std::span<const double> trimmed,
                                                           std::optional<std::size_t> variable, bool unrestrained) const
{
    const auto& state = m_state->subcases.at(subcase);
    const AeroSide& side = *m_state->sides[state.side];
    if (!variable)
        return boxLoadsOf(*m_state, side, trimmed, 1.0);
    const auto& columns = unrestrained ? state.unrestrained : state.restrained;
    return boxLoadsOf(*m_state, side, {columns.data() + *variable * columns.leadingDimension(), columns.rows()}, 1.0);
}

void TrimLinearisation::recoverLoadDerivative(std::size_t subcase, StateDerivative& derivative,
                                              double dynamicPressure) const
{
    const AeroSide& side = *m_state->sides[m_state->subcases.at(subcase).side];
    boxResultants(*side.boxes, derivative.pressures, dynamicPressure, derivative.boxForces, derivative.boxMoments);
    derivative.hingeMoments = side.hinges->momentsOf(derivative.pressures, dynamicPressure);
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
    // The free variables of the same trim system, the fixed ones held (their values do not move with the design).
    aero::TrimCase held = state.trimCase;
    for (aero::TrimSetting& setting : held.settings)
        if (setting.state == aero::TrimVariableState::Fixed)
            setting.value = 0.0;

    StateDerivative derivative;
    derivative.variables = aero::TrimSystem::solve(held, state.equations, constant, budget);
    derivative.supportAccelerations.assign(r, 0.0);
    derivative.pressures = particular;
    for (std::size_t x = 0; x < m; ++x)
    {
        for (std::size_t k = 0; k < r; ++k)
            derivative.supportAccelerations[k] += state.accelerations(k, x) * derivative.variables[x];
        for (std::size_t j = 0; j < n; ++j)
            derivative.pressures[j] += state.restrained(j, x) * derivative.variables[x];
    }
    if (!withDisplacements)
        return derivative;

    // du = K⁻¹·(q·T·dΔcp − M·D_r·dü_r + Q), every DOF the outputs read (the condensed path recovers its units).
    const std::vector<double> boxLoads = boxLoadsOf(*m_state, *m_state->sides[state.side], derivative.pressures, q);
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
    const std::vector<double> boxLoads =
        boxLoadsOf(*m_state, *m_state->sides[state.side], std::span<const double>(&column(0, variable), n), q);
    // ü_r(x) restrained; a_x = m_rr⁻¹·D_rᵀ·q·T·Δcp_x unrestrained (the inertia of the free body).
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
        accelerations(k, 0) = q * work;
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

} // namespace oos::solutions
