#pragma once

// The items of the SAERO subcases in the sensitivities: TRIM, STABDER and the static items of those
// subcases, a part of the internal computation of SensitivityComputation (not a public header; included by the
// sources of the design module only).

#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/design/model/DesignRelations.hpp"
#include "oos/design/responses/ResponseDefinitions.hpp"
#include "oos/design/responses/ResponseValues.hpp"
#include "oos/design/sensitivity/ElementDerivatives.hpp"
#include "oos/design/sensitivity/ResponseLinearisation.hpp"
#include "oos/elements/core/ElementFamily.hpp"
#include "oos/input/tables/ParamTable.hpp"
#include "oos/solutions/sol144/TrimSolution.hpp"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <span>
#include <utility>
#include <vector>

namespace oos::design::detail
{

// The derivatives of the responses of the SAERO subcases with respect to the design: the trim and stability
// derivatives, by the derivative of the trim system, on the trim the analysis kept as a function of the structure
// (solutions::TrimLinearisation, whose class comment derives the equations).
//
// For every designed quantity v (a field, or a shape basis) and every direction d of the trim — the trimmed state of
// each SAERO subcase (u, w = D_r·ü_r), and the elastic coefficients of each variable a STABDER item reads (u_x, w_x)
// — the pseudo-loads −∂K/∂v·u_d and −∂M/∂v·w_d are formed element by element on the elements v reaches (the
// semi-analytic differences of their stiffness and mass facets, ElementDerivatives; the mass with the
// formulation and WeightToMass the trim assembled it with), then the linearisation gives
//     the trimmed state: dx (TRIM items), du (the static items of the subcase: dr = cᵀ·du, c their displacement
//     weights, the explicit part at fixed u being the static linearisation's);
//     the elastic coefficients of a variable (STABDER items).
// Each quantity costs one structural solve per SAERO subcase (two with static items) and one per coefficient read, on
// the factor of the analysis. The derivatives are added to the explicit parts of the items through d(v)/dx (the
// static items' weights are then cleared: their derivative is complete), so that the solves of the static subcases
// and the equations that read the items see complete rows.
// For an applied inertial load P = M*a, the trimmed state's pseudo-load also includes dM*a.
// A divergence pressure of a subcase (with a trim or alone) is an eigenvalue of the slopes of the structure in the
// space of the boxes: its derivative is the sum over the elements of scale·vᵀ·∂K_e·u, u and v the deformations of its
// right and left vectors solved once (TrimLinearisation::divergenceDirections).
//
// Determinism: the directions, the quantities and the elements in a fixed order, every sum serial.
//
// Thread-safety: none (filled while the sensitivities are linearised). Ownership: borrows the trim results (and solves
// on their linearisation), the DOF map and the budget, which must outlive it.
class TrimItems
{
public:
    struct Inputs
    {
        const solutions::TrimResults* trim = nullptr; // with its linearisation
        const assembly::DofMap* dofMap = nullptr;
        const input::ParamTable* params = nullptr; // the design point's PARAMs (CoupledMass, WeightToMass)
        base::MemoryBudget* budget = nullptr;
    };

    // Throws OptimisationError when the trim kept no linearisation (an analysis made without the gradients' option).
    explicit TrimItems(const Inputs& inputs);

    // Whether `subcase` is a SAERO subcase of the analysis, and its trimmed displacements (g set).
    [[nodiscard]] bool isTrimSubcase(std::int32_t subcase) const;
    [[nodiscard]] std::span<const double> displacementsOf(std::int32_t subcase) const;
    [[nodiscard]] std::vector<std::int32_t> subcases() const;

    // Registers a TRIM or STABDER item (`label` as DesignRespStructuralResponse gives it: the subcase, the variable's
    // ID, the component, the restraint flag), a load of the trim, or a divergence pressure (the subcase, the root, the
    // place of the Mach number on the card): its vectors are solved here (TrimLinearisation::divergenceDirections), and
    // its derivative is the element sums scale·vᵀ·∂K_e·u, no solve per quantity. Throws OptimisationError for a
    // variable the trim does not have, a root the analysis did not find or one without a derivative of its own.
    void add(const ItemKey& key, ResponseType type, const ResponseItem& label);
    // Registers a static item of a SAERO subcase whose displacement weights the static linearisation gave.
    void addStaticItem(const ItemKey& key, std::int32_t subcase);
    using PreloadRate = std::function<void(std::size_t, std::span<const double>)>;
    void addPreload(std::int32_t subcase, PreloadRate rate);
    [[nodiscard]] bool isEmpty() const noexcept { return m_directions.empty() && m_divergenceItems.empty(); }
    [[nodiscard]] std::size_t itemCount() const noexcept
    {
        return m_items.size() + m_staticItems.size() + m_divergenceItems.size();
    }

    // The vectors of the directions; call once every item is added.
    void prepare();
    // The contribution of element `elementId` a designed quantity reaches: `stiffness` is dK/dv (empty when none),
    // `massOf` its closed mass rate or its lazy numerical fallback. Throws
    // OptimisationError for an element of a condensed unit: the derivatives of the trim need the units the design
    // drives kept full.
    using MassOf = std::function<ElementMatrixDerivative(const elements::MassOptions&)>;
    void addElement(std::size_t quantity, const elements::ElementFamily& family, base::EntityId elementId,
                    const elements::FieldUse& use, const ElementMatrixDerivative& stiffness, const MassOf& massOf);
    // The rate ∂P/∂v of the applied loads of SAERO subcase `subcase` on an element's DOFs (its thermal loads, its
    // pressures and line loads): a load of the trimmed state alone (the coefficients of the variables do not depend
    // on it), which enters the support equilibrium as well as the elastic equations.
    void addAppliedLoad(std::int32_t subcase, std::span<const base::DofIndex> dofs, std::span<const double> values);
    // Once every element of the quantity is added: the derivatives of every item along it.
    void addTransferRate(const solutions::TrimLinearisation::Velocity& velocity, std::span<const assembly::LocalConstraintRows> spiders, bool movesElements);
    void addPressureRate(std::int32_t trimSet);
    void finishQuantity(std::size_t quantity, const LinearisedItems& linearised);
    // The derivatives into the explicit parts of the items, the static items' weights cleared.
    void addExplicitParts(const std::vector<FieldValue>& quantities, LinearisedItems& linearised) const;
    // The structural solves the derivatives made.
    [[nodiscard]] std::int64_t solveCount() const noexcept { return m_solves; }

private:
    // A direction of the trim: the trimmed state of a subcase, or the elastic coefficients of one of its variables.
    struct Direction
    {
        std::size_t subcase = 0; // index into the linearisation's subcases
        bool isState = true;
        std::size_t variable = 0;
        bool isUnrestrained = false;
        std::span<const double> displacements;      // u
        std::span<const double> motions;            // w
        base::BudgetedBuffer<double> stiffnessLoad; // −∂K/∂v·u of the current quantity (g set)
        base::BudgetedBuffer<double> inertialLoad;  // −∂M/∂v·w
        // −∂M/∂v·w alone, for the inertial part of the hinge moments (a state direction of a model whose control
        // surfaces have structural grid points; empty otherwise): w less no applied acceleration, no other load.
        base::BudgetedBuffer<double> hingeMassLoad;
        bool isTouched = false;
        bool changesPressure = false;
        std::optional<solutions::TrimLinearisation::TransferRate> transfer;
    };
    struct Item
    {
        ItemKey key;
        ResponseType type = ResponseType::TrimVariable;
        std::size_t subcase = 0;
        std::size_t variable = 0;  // index into the trim case's variables
        std::size_t component = 0; // STABDER: 0 ... 5
        bool isUnrestrained = false;
        std::size_t direction = 0;
    };
    struct StaticItem
    {
        ItemKey key;
        std::size_t subcase = 0;
    };
    // A divergence pressure: dq_D = scale·vᵀ·∂K·u (TrimLinearisation::DivergenceDirections).
    struct DivergenceItem
    {
        ItemKey key;
        solutions::TrimLinearisation::DivergenceDirections directions;
    };

    [[nodiscard]] std::size_t subcaseIndex(std::int32_t label) const;
    [[nodiscard]] std::size_t directionOf(std::size_t subcase, bool isState, std::size_t variable, bool isUnrestrained);

    Inputs m_in;
    solutions::TrimLinearisation* m_linearisation = nullptr;
    std::vector<base::EntityId> m_subcases; // the linearisation's, in order
    std::vector<Direction> m_directions;
    std::vector<Item> m_items;
    std::vector<StaticItem> m_staticItems;
    std::vector<DivergenceItem> m_divergenceItems;
    // Per divergence item and quantity: d(q_D)/dv.
    std::map<std::pair<std::size_t, std::size_t>, double> m_divergenceByQuantity;
    std::map<std::size_t, PreloadRate> m_preloadRates;
    std::vector<elements::MassOptions> m_massOptions; // per subcase
    std::vector<double> m_weightToMass;               // per subcase
    std::vector<std::vector<double>> m_appliedAccelerations; // a in the applied inertial load M*a; empty without one
    // Per item (m_items, then m_staticItems at m_items.size() + k) and quantity: d(item)/dv.
    std::map<std::pair<std::size_t, std::size_t>, double> m_byQuantity;
    std::int64_t m_solves = 0;
};

} // namespace oos::design::detail
