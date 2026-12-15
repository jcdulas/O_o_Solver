#include "TrimItems.hpp"
#include "oos/aero/splines/SplineMatrix.hpp"

#include "oos/assembly/assemble/MassAssembler.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/OptimisationError.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <map>
#include <string>

namespace oos::design::detail
{

TrimItems::TrimItems(const Inputs& inputs) : m_in(inputs)
{
    if (m_in.trim == nullptr || !m_in.trim->linearisation)
        throw base::OptimisationError(
            "the sensitivities of the SAERO subcases solve on the trim the analysis kept as a function of the "
            "structure, and this analysis kept none; evaluate the point with its factors kept (keep_analysis=True, "
            "the default)");
    m_linearisation = m_in.trim->linearisation.get();
    m_subcases = m_linearisation->subcases();
    base::DiagnosticSink ignored; // the analysis reported the problems of its PARAMs
    for (const base::EntityId label : m_subcases)
    {
        const assembly::MassAssemblyOptions options =
            assembly::MassAssemblyOptions::fromParams(m_in.params, label, ignored);
        elements::MassOptions massOptions;
        massOptions.formulation = options.formulation;
        m_massOptions.push_back(massOptions);
        m_weightToMass.push_back(options.weightToMass);
        m_appliedAccelerations.push_back(m_linearisation->appliedAcceleration(m_appliedAccelerations.size(),
                                                                              *m_in.budget));
    }
}

bool TrimItems::isTrimSubcase(std::int32_t subcase) const
{
    return std::find(m_subcases.begin(), m_subcases.end(), subcase) != m_subcases.end();
}

std::vector<std::int32_t> TrimItems::subcases() const
{
    return {m_subcases.begin(), m_subcases.end()};
}

std::size_t TrimItems::subcaseIndex(std::int32_t label) const
{
    const auto found = std::find(m_subcases.begin(), m_subcases.end(), label);
    if (found == m_subcases.end())
        throw base::OptimisationError(base::concatenate({"the sensitivities: subcase ", std::to_string(label),
                                                         " is not a SAERO subcase of the analysis; analyse it as a "
                                                         "SAERO subcase (AnalysisKind = SAERO)"}));
    return static_cast<std::size_t>(found - m_subcases.begin());
}

std::span<const double> TrimItems::displacementsOf(std::int32_t subcase) const
{
    return m_linearisation->trimmedState(subcaseIndex(subcase)).displacements;
}

std::size_t TrimItems::directionOf(std::size_t subcase, bool isState, std::size_t variable, bool isUnrestrained)
{
    for (std::size_t d = 0; d < m_directions.size(); ++d)
    {
        const Direction& direction = m_directions[d];
        if (direction.subcase == subcase && direction.isState == isState &&
            (isState || (direction.variable == variable && direction.isUnrestrained == isUnrestrained)))
            return d;
    }
    Direction direction;
    direction.subcase = subcase;
    direction.isState = isState;
    direction.variable = variable;
    direction.isUnrestrained = isUnrestrained;
    m_directions.push_back(std::move(direction));
    return m_directions.size() - 1;
}

void TrimItems::add(const ItemKey& key, ResponseType type, const ResponseItem& label)
{
    if (type == ResponseType::Divergence)
    {
        // The item: the root in `entity`, the place of the Mach number on the card (from 1) in `component`.
        const auto machIndex = static_cast<std::size_t>(label.component - 1);
        const auto root = static_cast<std::size_t>(label.entity);
        try
        {
            m_divergenceItems.push_back(
                {key, m_linearisation->divergenceDirections(label.subcase, machIndex, root, *m_in.budget)});
        }
        catch (const base::SolverError& error)
        {
            throw base::OptimisationError(base::concatenate({"the sensitivity of a Divergence item: ", error.what()}));
        }
        m_solves += 2; // the mode and its adjoint
        return;
    }
    Item item;
    item.key = key;
    item.type = type;
    item.subcase = subcaseIndex(label.subcase);
    const solutions::TrimSubcaseResult& result = m_in.trim->subcases.at(item.subcase);
    if (isTrimLoadType(type))
    {
        item.component = m_in.trim->loadIndex(label.entity, type == ResponseType::HingeMoment);
        item.direction = directionOf(item.subcase, true, 0, false);
        m_items.push_back(item);
        return;
    }
    const auto found =
        std::find_if(result.variables.begin(), result.variables.end(),
                     [&](const solutions::TrimVariableValue& value) { return value.id == label.entity; });
    if (found == result.variables.end())
        throw base::OptimisationError(base::concatenate(
            {"the sensitivity of a ", responseTypeName(type),
             " item: AeroRigidTrimVariable, AeroControlSurface or AeroController ", std::to_string(label.entity),
             " is not a variable of the AeroTrim of subcase ",
             std::to_string(label.subcase), "; name a variable of that AeroTrim"}));
    item.variable = static_cast<std::size_t>(found - result.variables.begin());
    if (type == ResponseType::StabilityDerivative)
    {
        item.component = static_cast<std::size_t>(label.component - 1);
        item.isUnrestrained = label.layer == 0;
        item.direction = directionOf(item.subcase, false, item.variable, item.isUnrestrained);
    }
    else
        item.direction = directionOf(item.subcase, true, 0, false);
    m_items.push_back(item);
}

void TrimItems::addStaticItem(const ItemKey& key, std::int32_t subcase)
{
    const std::size_t index = subcaseIndex(subcase);
    (void)directionOf(index, true, 0, false);
    m_staticItems.push_back({key, index});
}

void TrimItems::addPreload(std::int32_t subcase, PreloadRate rate)
{
    const auto s = subcaseIndex(subcase);
    (void)directionOf(s, true, 0, false);
    m_preloadRates.emplace(s, std::move(rate));
}

void TrimItems::prepare()
{
    const std::size_t gSize = m_linearisation->gSetSize();
    for (Direction& direction : m_directions)
    {
        const solutions::TrimLinearisation::Directions vectors =
            direction.isState ? m_linearisation->trimmedState(direction.subcase)
                              : m_linearisation->coefficientState(direction.subcase, direction.variable,
                                                                  direction.isUnrestrained, *m_in.budget);
        if (!direction.isState)
            ++m_solves;
        direction.displacements = vectors.displacements;
        direction.motions = vectors.motions;
        direction.stiffnessLoad = base::BudgetedBuffer<double>(*m_in.budget, gSize, "trim stiffness pseudo-loads");
        direction.inertialLoad = base::BudgetedBuffer<double>(*m_in.budget, gSize, "trim inertial pseudo-loads");
        if (direction.isState && m_linearisation->hasInertialHinges())
            direction.hingeMassLoad =
                base::BudgetedBuffer<double>(*m_in.budget, gSize, "trim hinge inertial pseudo-loads");
    }
}

void TrimItems::addElement(std::size_t quantity, const elements::ElementFamily& family,
                           base::EntityId elementId, const elements::FieldUse& use,
                           const ElementMatrixDerivative& stiffness, const MassOf& massOf)
{
    if (isEmpty())
        return;
    // The pseudo-loads of the element are solved on the interface problem of the condensed path, which knows the
    // interiors of its condensed units by their condensed load patterns only (TrimLinearisation::condensedUnitOf):
    // the static sensitivities condense such loads through the interior factors (BoundaryReducedSensitivity), which
    // the trim does not keep. The units the design drives stay full, as the automatic condensation keeps them.
    if (const std::int64_t unit = m_linearisation->condensedUnitOf(elementId);
        unit != 0 && (!stiffness.isEmpty() || use.changesMass))
        throw base::OptimisationError(base::concatenate(
            {"the gradients of the SAERO subcases on the condensed path: the design moves ", family.card(), " ",
             std::to_string(elementId), ", inside condensed unit ", std::to_string(unit),
             ", and the derivatives of the trim solve on the interface problem only (expected the units the design "
             "drives kept full); keep them full: condensation=\"auto\", or Solver.plan(full=problem.driven_units(), "
             "retain=solver.splineNodes())"}));
    const assembly::DofMap& dofMap = *m_in.dofMap;
    // −dK_e·u_e on the element's DOFs, for every direction.
    if (!stiffness.isEmpty())
    {
        const std::size_t n = stiffness.dofs.size();
        std::vector<base::DofIndex> dofs; // bounded by the element's DOFs
        for (const elements::ElementDof& dof : stiffness.dofs)
            dofs.push_back(dofMap.dofOf(dof));
        for (Direction& direction : m_directions)
        {
            for (std::size_t i = 0; i < n; ++i)
            {
                double product = 0.0;
                for (std::size_t j = 0; j < n; ++j)
                    product += stiffness.values[i * n + j] * direction.displacements[static_cast<std::size_t>(dofs[j])];
                direction.stiffnessLoad[static_cast<std::size_t>(dofs[i])] -= product;
            }
            direction.isTouched = true;
        }
        // scale·v_eᵀ·dK_e·u_e for every divergence pressure.
        for (std::size_t k = 0; k < m_divergenceItems.size(); ++k)
        {
            const solutions::TrimLinearisation::DivergenceDirections& vectors = m_divergenceItems[k].directions;
            double work = 0.0;
            for (std::size_t i = 0; i < n; ++i)
            {
                double product = 0.0;
                for (std::size_t j = 0; j < n; ++j)
                    product += stiffness.values[i * n + j] * vectors.mode[static_cast<std::size_t>(dofs[j])];
                work += vectors.adjoint[static_cast<std::size_t>(dofs[i])] * product;
            }
            m_divergenceByQuantity[{k, quantity}] += vectors.scale * work;
        }
    }
    // −dM_e·w_e, with the mass of each subcase as the trim assembled it (PARAM CoupledMass, WeightToMass); a divergence
    // pressure does not read the mass.
    if (use.changesMass && family.facets().has(elements::Facet::Mass) && !m_directions.empty())
    {
        // The directions of one subcase share its mass: the derivative is taken once per formulation and WeightToMass.
        std::map<std::pair<int, double>, ElementMatrixDerivative> byOptions;
        for (std::size_t s = 0; s < m_subcases.size(); ++s)
        {
            const auto key = std::make_pair(static_cast<int>(m_massOptions[s].formulation), m_weightToMass[s]);
            if (byOptions.count(key) == 0)
                byOptions.emplace(key, massOf(m_massOptions[s]));
        }
        for (Direction& direction : m_directions)
        {
            const std::size_t s = direction.subcase;
            const ElementMatrixDerivative& mass =
                byOptions.at(std::make_pair(static_cast<int>(m_massOptions[s].formulation), m_weightToMass[s]));
            if (mass.isEmpty())
                continue;
            const std::size_t n = mass.dofs.size();
            std::vector<base::DofIndex> dofs; // bounded by the element's DOFs
            for (const elements::ElementDof& dof : mass.dofs)
                dofs.push_back(dofMap.dofOf(dof));
            for (std::size_t i = 0; i < n; ++i)
            {
                double product = 0.0;
                double ofMotion = 0.0; // of the motion alone, for the hinge moments
                for (std::size_t j = 0; j < n; ++j)
                {
                    const auto dof = static_cast<std::size_t>(dofs[j]);
                    double motion = direction.motions[dof];
                    ofMotion += mass.values[i * n + j] * motion;
                    if (direction.isState && !m_appliedAccelerations[s].empty())
                        motion -= m_appliedAccelerations[s][dof];
                    product += mass.values[i * n + j] * motion;
                }
                direction.inertialLoad[static_cast<std::size_t>(dofs[i])] -= m_weightToMass[s] * product;
                if (!direction.hingeMassLoad.empty())
                    direction.hingeMassLoad[static_cast<std::size_t>(dofs[i])] -= m_weightToMass[s] * ofMotion;
            }
            direction.isTouched = true;
        }
    }
}

void TrimItems::addAppliedLoad(std::int32_t subcase, std::span<const base::DofIndex> dofs,
                               std::span<const double> values)
{
    const std::size_t index = subcaseIndex(subcase);
    for (Direction& direction : m_directions)
    {
        if (!direction.isState || direction.subcase != index)
            continue;
        for (std::size_t i = 0; i < dofs.size(); ++i)
            direction.inertialLoad[static_cast<std::size_t>(dofs[i])] += values[i];
        direction.isTouched = true;
    }
}

void TrimItems::addTransferRate(const solutions::TrimLinearisation::Velocity& velocity,
                               std::span<const assembly::LocalConstraintRows> spiders, bool movesElements)
{
    // A divergence pressure reads the splines in its slopes E and in the loads of its pressures: a shape that moves
    // none of their grid points changes its stiffness only (the element terms, addElement); one that moves them is
    // refused.
    if (!m_divergenceItems.empty() && m_linearisation->movesSplinePoints(velocity))
        throw base::OptimisationError(
            "the sensitivity of a Divergence item along a shape that moves grid points of the splines: the rate of the "
            "splines in the slopes and loads of a divergence pressure is not taken in this version; keep the spline "
            "grid points out of the shape, give property, material or connection variables, or evaluate the shape "
            "design without gradients");
    if (m_directions.empty()) // divergence items only
        return;
    if (!m_linearisation->supportsTransferRates(movesElements))
        throw base::OptimisationError("moving spline supports require a restrained full-path trim with fixed formulation constraints");
    // The rate of the splines of each aerodynamic model (below and above Mach 1), made for the first subcase on it.
    std::map<std::size_t, aero::SplineMatrix> rates;
    for (auto& direction : m_directions)
    {
        if (!direction.isState)
            throw base::OptimisationError("stability coefficient shape derivatives require full trim differences");
        const std::size_t model = m_linearisation->aerodynamicModelOf(direction.subcase);
        if (rates.find(model) == rates.end())
            rates.emplace(model, m_linearisation->splineRate(direction.subcase, velocity, *m_in.budget));
        direction.transfer = m_linearisation->transferRate(direction.subcase, rates.at(model), spiders, *m_in.budget);
        direction.isTouched = true;
    }
}

void TrimItems::addPressureRate(std::int32_t trimSet)
{
    for (Direction& direction : m_directions)
    {
        const auto& base = m_in.trim->subcases.at(direction.subcase);
        if (base.trimSet != trimSet)
            continue;
        const std::optional<std::size_t> column = direction.isState ? std::nullopt : std::optional(direction.variable);
        const auto loads = m_linearisation->dynamicPressureLoad(direction.subcase, column, direction.isUnrestrained);
        // An applied load enters the support equilibrium as well as the elastic equations.
        for (std::size_t i = 0; i < loads.size(); ++i)
            direction.inertialLoad[i] += loads[i];
        direction.isTouched = true;
        direction.changesPressure = true;
    }
}

void TrimItems::finishQuantity(std::size_t quantity, const LinearisedItems& linearised)
{
    for (std::size_t d = 0; d < m_directions.size(); ++d)
    {
        Direction& direction = m_directions[d];
        if (!direction.isTouched)
            continue;
        if (direction.isState)
        {
            const auto preload = m_preloadRates.find(direction.subcase);
            bool hasStatic = preload != m_preloadRates.end();
            for (const StaticItem& item : m_staticItems)
                hasStatic = hasStatic || item.subcase == direction.subcase;
            solutions::TrimLinearisation::StateDerivative derivative =
                m_linearisation->stateDerivative(direction.subcase, direction.stiffnessLoad.span(),
                                                 direction.inertialLoad.span(), hasStatic, *m_in.budget,
                                                 direction.transfer ? &*direction.transfer : nullptr);
            if (std::any_of(m_items.begin(), m_items.end(),
                            [d](const Item& item)
                            {
                                return item.direction == d && isTrimLoadType(item.type) &&
                                       item.type != ResponseType::AeroPressureCoefficient &&
                                       item.type != ResponseType::AeroPressure;
                            }))
            {
                m_linearisation->recoverLoadDerivative(direction.subcase, derivative,
                                                       m_in.trim->subcases[direction.subcase].dynamicPressure);
                // the hinge moments less the inertia of the structural grid points of the control surfaces
                if (!direction.hingeMassLoad.empty())
                    m_linearisation->addInertialHingeDerivative(direction.subcase, derivative,
                                                                direction.hingeMassLoad.span());
            }
            if (preload != m_preloadRates.end())
                preload->second(quantity, derivative.displacements);
            m_solves += hasStatic ? 2 : 1;
            for (std::size_t k = 0; k < m_items.size(); ++k)
                if (m_items[k].direction == d)
                {
                    const auto& item = m_items[k];
                    m_byQuantity[{k, quantity}] +=
                        isTrimLoadType(item.type)
                            ? trimLoadValue(item.type, derivative, item.component,
                                            m_in.trim->subcases[direction.subcase].dynamicPressure)
                            : derivative.variables.at(item.variable);
                    if (direction.changesPressure && isTrimLoadType(item.type) &&
                        item.type != ResponseType::AeroPressureCoefficient)
                    {
                        const auto& base = m_in.trim->subcases[direction.subcase];
                        // d(q Cp)/dq = Cp + q dCp/dq. The same product rule holds for every resultant of the air: a
                        // hinge moment less its inertia, which is no product of q (its change is in the derivative).
                        double value = trimLoadValue(item.type, base, item.component, base.dynamicPressure);
                        if (item.type == ResponseType::HingeMoment && item.component < base.inertialHingeMoments.size())
                            value += base.inertialHingeMoments[item.component];
                        m_byQuantity[{k, quantity}] += value / base.dynamicPressure;
                    }
                }
            for (std::size_t k = 0; k < m_staticItems.size(); ++k)
            {
                if (m_staticItems[k].subcase != direction.subcase)
                    continue;
                double value = 0.0;
                for (const auto& [dof, weight] : linearised.at(m_staticItems[k].key).weights)
                    value += weight * derivative.displacements[static_cast<std::size_t>(dof)];
                m_byQuantity[{m_items.size() + k, quantity}] += value;
            }
        }
        else
        {
            const std::array<double, 6> coefficients = m_linearisation->coefficientDerivative(
                direction.subcase, direction.variable, direction.isUnrestrained, direction.stiffnessLoad.span(),
                direction.inertialLoad.span(), *m_in.budget);
            ++m_solves;
            for (std::size_t k = 0; k < m_items.size(); ++k)
                if (m_items[k].direction == d)
                    m_byQuantity[{k, quantity}] += coefficients[m_items[k].component];
        }
        std::fill(direction.stiffnessLoad.data(), direction.stiffnessLoad.data() + direction.stiffnessLoad.size(), 0.0);
        std::fill(direction.inertialLoad.data(), direction.inertialLoad.data() + direction.inertialLoad.size(), 0.0);
        std::fill(direction.hingeMassLoad.data(), direction.hingeMassLoad.data() + direction.hingeMassLoad.size(), 0.0);
        direction.isTouched = false;
        direction.changesPressure = false;
        direction.transfer.reset();
    }
}

void TrimItems::addExplicitParts(const std::vector<FieldValue>& quantities, LinearisedItems& linearised) const
{
    for (const auto& [entry, derivative] : m_byQuantity)
    {
        const auto [item, quantity] = entry;
        const ItemKey& key = item < m_items.size() ? m_items[item].key : m_staticItems[item - m_items.size()].key;
        VariableRow& row = linearised.at(key).explicitPart;
        for (const auto& [column, gradient] : quantities[quantity].gradient)
            row.emplace_back(column, derivative * gradient);
    }
    for (const auto& [entry, derivative] : m_divergenceByQuantity)
    {
        const auto [item, quantity] = entry;
        VariableRow& row = linearised.at(m_divergenceItems[item].key).explicitPart;
        for (const auto& [column, gradient] : quantities[quantity].gradient)
            row.emplace_back(column, derivative * gradient);
    }
    // The static items of the SAERO subcases have their whole derivative: no solve of their own, and an equation that
    // reads them chains their explicit part only.
    for (const StaticItem& item : m_staticItems)
        linearised.at(item.key).weights = SparseVector{};
}

} // namespace oos::design::detail
