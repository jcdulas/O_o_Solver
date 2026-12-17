#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/assemble/NonStructuralMassShares.hpp"
#include "oos/assembly/assemble/PreloadState.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/design/responses/DesignRespStructuralResponse.hpp"
#include "oos/design/sensitivity/AffectedElements.hpp"
#include "oos/design/sensitivity/ElementDerivatives.hpp"
#include "oos/design/sensitivity/ElementItemFunction.hpp"
#include "oos/design/sensitivity/LazyFieldPerturbation.hpp"
#include "oos/design/sensitivity/ResponseLinearisation.hpp"
#include "oos/linalg/dense/DenseKernels.hpp"
#include "oos/solutions/sol103/ModesSolution.hpp"

#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace oos::design::detail
{

// Vibration field responses of a simple mode. Their complete gradients become explicit rows in the response
// linearisation, so equations, gradient streaming and Jacobian products use the same modal derivatives.
// One bordered adjoint per field item replaces a perturbed eigensolution for every design variable.
class ModalItems
{
public:
    struct Inputs
    {
        std::shared_ptr<const input::ModelSnapshot> snapshot;
        const solutions::ModesResults* results;
        const assembly::ElementSet* set;
        const assembly::DofMap* dofMap;
        linalg::KernelKind kernel;
        base::ThreadPool* pool;
        base::MemoryBudget* budget;
        // The prestress of the solves by static subcase (filled before prepare()), and the DOF map and element set it
        // was solved on: those of the modes but for the interior fields of the solids.
        const std::map<std::int32_t, assembly::PreloadState>* preloads = nullptr;
        const assembly::ElementSet* staticSet = nullptr;
        const assembly::DofMap* staticDofMap = nullptr;
    };

    explicit ModalItems(Inputs inputs);
    [[nodiscard]] bool isEmpty() const noexcept { return m_items.empty(); }
    void add(const ItemKey& key, const DesignRespStructuralResponse& response, const ResponseItem& label, double value);
    void prepare();

    using MassOf = std::function<ElementMatrixDerivative(const elements::MassOptions&)>;
    // The derivatives of the differential stiffness of the element under the preload of a static subcase, at fixed
    // displacements (EigenItems::DifferentialOf).
    using DifferentialOf = std::function<std::vector<ElementMatrixDerivative>(std::int32_t)>;
    // The static subcase that prestresses the modes of a MODES subcase, or nothing.
    [[nodiscard]] std::optional<std::int32_t> preloadOf(std::int32_t subcase) const;
    // The preload rates, as EigenItems': whether an item reads du/dx of a prestress, and its part for one column.
    [[nodiscard]] bool needsPreloadRate(std::int32_t subcase) const;
    void projectPreloadRate(std::int32_t subcase, std::span<const double> displacements, std::size_t column,
                            bool byQuantity);
    void addElement(std::size_t quantity, const ElementRef& element, const elements::FieldUse& use,
                    const ElementMatrixDerivative& stiffness, const MassOf& massOf,
                    const DifferentialOf& differentialOf, const elements::DesignedField* field,
                    const LazyFieldPerturbation& perturbation);
    void addExplicitParts(const std::vector<FieldValue>& quantities, LinearisedItems& linearised) const;

    [[nodiscard]] std::int64_t solveCount() const noexcept { return static_cast<std::int64_t>(m_items.size()); }
    [[nodiscard]] std::int64_t factorisationCount() const noexcept { return static_cast<std::int64_t>(m_modes.size()); }

private:
    struct Mode
    {
        std::size_t solve;
        std::size_t column;
        elements::MassOptions massOptions;
        double weightToMass = 1.0;
    };
    struct Item
    {
        ItemKey key;
        ResponseItem label;
        std::size_t mode;
        double value;
        std::optional<ElementRef> element;
        std::unique_ptr<ElementItemFunction> function;
        base::BudgetedBuffer<double> adjoint;
        double multiplier = 0.0;
        std::map<std::size_t, double> byQuantity;
        std::map<std::size_t, double> byVariable; // the preload rates
    };

    [[nodiscard]] std::span<const double> shapeOf(const Mode& mode) const;
    [[nodiscard]] elements::NodalDisplacements nodal(std::span<const double> vector) const;
    [[nodiscard]] double product(const ElementMatrixDerivative& matrix, std::span<const double> left,
                                  std::span<const double> right) const;
    [[nodiscard]] double explicitRate(Item& item, const ElementRef& element, const elements::DesignedField* field,
                                       const LazyFieldPerturbation& perturbation) const;
    // The mass options of `element` for a mode: the formulation of its solve and the mass the selected non-structural
    // mass set adds to the rows of the element's batch (per unit length or area: the same on every side of a
    // perturbation, each side multiplying it by its own length or area).
    [[nodiscard]] elements::MassOptions massOptionsOf(const Mode& mode, const ElementRef& element) const;

    Inputs m_in;
    linalg::DenseKernels m_kernels;
    std::vector<Mode> m_modes;
    std::vector<Item> m_items;
    // By solve whose subcases select a non-structural mass set: the mass it adds to the rows of each batch of
    // m_in.set, which the element mass rates of that solve's modes take as its pencil's mass does (addElement).
    std::map<std::size_t, assembly::NonStructuralMassShares> m_addedMass;
};

} // namespace oos::design::detail
