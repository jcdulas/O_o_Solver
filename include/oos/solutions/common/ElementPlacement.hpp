#pragma once

#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/sparse/DofSelection.hpp"
#include "oos/linalg/symbolic/SymbolicFactor.hpp"
#include "oos/solutions/common/AnalysisModel.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace oos::solutions
{

// The g-set DOFs of an element carried onto the equations of a pencil from the elements:
// u_dof = Σ coefficient · x_equation, the independent DOFs one term each, a DOF of the m set its row of Gm on
// the n set (u_m = Gm·u_n, so K_red = Tᵀ·K·T gives the usual
// Knn = K̄nn + K̄nm·Gm + Gmᵀ·K̄mn + Gmᵀ·K̄mm·Gm element by element), the held DOFs without a term. `equations` are the
// distinct equations reached, ascending; each term names the position of its DOF in the caller's list and the
// position of its equation in `equations`.
struct EquationReduction
{
    struct Term
    {
        std::int32_t dof = 0;      // position in the DOFs reduced
        std::int32_t equation = 0; // position in `equations`
        double coefficient = 0.0;
    };
    std::vector<std::int32_t> equations; // bounded by the element's DOFs and their relations
    std::vector<Term> terms;
};

// Where the fronts of a pencil from the elements take the elements (ElementPencil): every element of the model at the
// supernode that eliminates its first equation (through the relations: an element on the reference point of a spider
// is placed by the legs its Gm row reaches). Every equation the element reaches is then in the front of that supernode
// (the element's nodes, extended by the relations' couplings, are a clique of the node graph the symbolic factor was
// made on, MsetCouplings), so the front takes the whole element (linalg::FrontSource).
//
// The elements are numbered over the batches of the element set (batch b's rows from batchFirst(b)); an element whose
// DOFs reach no equation (every DOF held) is placed at the root.
//
// Thread-safety: immutable once built; const methods are safe concurrently. Ownership: owns its placement (budgeted);
// borrows the model, Gm, the selection and the symbolic factor, which must outlive it.
class ElementPlacement
{
public:
    struct Inputs
    {
        const AnalysisModel* model = nullptr;
        const assembly::RigidElimination* gm = nullptr;
        const linalg::DofSelection* selection = nullptr; // the equations (the l set, in the factor's order)
        const linalg::SymbolicFactor* symbolic = nullptr;
    };
    // An element's batch (an index of ElementSet::batches()) and row.
    struct Place
    {
        std::size_t batch = 0;
        std::int64_t row = 0;
    };

    // Throws MemoryBudgetError.
    ElementPlacement(const Inputs& inputs, base::MemoryBudget& budget);

    [[nodiscard]] std::int64_t batchFirst(std::size_t batch) const noexcept { return m_batchFirst[batch]; }
    [[nodiscard]] Place placeOf(std::int32_t element) const noexcept;
    // The elements placed at supernode s, increasing.
    [[nodiscard]] std::span<const std::int32_t> elementsAt(std::int32_t s) const noexcept;
    // EquationReduction of g-set DOFs.
    void reduce(std::span<const base::DofIndex> dofs, EquationReduction& out) const;

    [[nodiscard]] const linalg::SymbolicFactor& symbolic() const noexcept { return *m_inputs.symbolic; }

private:
    // The supernode whose columns hold an equation.
    [[nodiscard]] std::int32_t supernodeOf(std::int32_t equation) const noexcept;

    Inputs m_inputs;
    std::vector<std::int64_t> m_batchFirst;              // batches + 1 (bounded by the card types)
    base::BudgetedBuffer<std::int64_t> m_elementOffsets; // supernodes + 1
    base::BudgetedBuffer<std::int32_t> m_elements;
};

} // namespace oos::solutions
