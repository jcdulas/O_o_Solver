#pragma once

#include "oos/assembly/constraints/MsetCouplings.hpp"
#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/SavedBlocks.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"

#include <cstdint>
#include <span>
#include <string>

namespace oos::assembly
{

// The reduction of the g-set stiffness to the n set by the elimination of the dependent DOFs (linear elimination of
// the multipoint constraints): with u_m = Gm·u_n,
//     Knn = K̄nn + K̄nm·Gm + Gmᵀ·K̄mn + Gmᵀ·K̄mm·Gm,
// computed on the node-block structure: for each m DOF d with its Gm row (c_j on n DOFs j),
//     K(i, j) += K(i, d)·c_j and K(j, i) += K(i, d)·c_j for every n DOF i coupled to d,
//     K(j, k) += c_j·K(d, e)·c_k for every m DOF e coupled to d (e = d included) and every term c_k of e's row
//     (summed over e first, for each d: the rows of an element formulation have hundreds of terms).
// The rows and columns of the m DOFs keep their Kgg values: the DofSelection of the f set removes them.
//
// In place: Knn is written over Kgg. The terms read are those of the columns of the m DOFs, K(i, d) and K(d, e); the
// terms written are those of two n DOFs (the rows of Gm are on n DOFs only, RigidElimination): no term is read after
// it was written, so the sums are those of a reduction into a copy, to the bit, without the copy.
//
// PERFORMANCE: what reads Kgg afterwards (the forces of constraint K·u, the residuals) reads Knn with the blocks the
// elimination changed, saved before it (changedBlocks, linalg::SavedBlocks, linalg::OriginalMatrix), in place of a
// second matrix. Measured on a square plate of ShellQuad4 with rigid stars on 3 × 3 grid points (36 stars at
// 100 000 DOFs, 144 at 400 000): 0.7 % of the blocks change.
//
// Determinism: one serial pass in a fixed order (the m DOFs increasing, their neighbours by node and component), so the
// bits do not depend on the threads.
class MsetElimination
{
public:
    // One flag per block of `pattern`: not zero for a block reduce() may change, those that couple a node of the row
    // of a dependent DOF with a node coupled to that DOF, or with a node of the row of a dependent DOF coupled to it
    // (found node by node, not term by term: some of the flagged blocks hold terms that do not change). No flag is
    // set without an m set. Throws MemoryBudgetError.
    [[nodiscard]] static base::BudgetedBuffer<std::uint8_t> changedBlocks(const linalg::SparsePattern& pattern,
                                                                          const linalg::NodeGraph& graph,
                                                                          const RigidElimination& gm,
                                                                          const DofMap& dofMap,
                                                                          base::MemoryBudget& budget);

    // Writes Knn over the Kgg that `matrix` holds. Preconditions: the pattern of the matrix has `graph` for graph and
    // holds the couplings of MsetCouplings for `gm` (std::invalid_argument otherwise: a term outside the pattern).
    // `changedBlocks`: the flags of changedBlocks() when the blocks were saved from them; a term written in a block
    // they do not flag is then refused (base::InternalError: the saved blocks would not give Kgg back). Empty: no
    // check.
    static void reduce(linalg::BlockSparseMatrix& matrix, const linalg::NodeGraph& graph, const RigidElimination& gm,
                       const DofMap& dofMap, std::span<const std::uint8_t> changedBlocks = {});

    // reduce() with the blocks it may change saved before it (changedBlocks; none without an m set, and the matrix is
    // then left as it is): the matrix before the reduction is linalg::OriginalMatrix(matrix, the saved blocks).
    // Throws MemoryBudgetError when the saved blocks or their flags do not fit; the matrix is then unchanged.
    [[nodiscard]] static linalg::SavedBlocks reduceSaving(linalg::BlockSparseMatrix& matrix,
                                                          const linalg::NodeGraph& graph, const RigidElimination& gm,
                                                          const DofMap& dofMap, base::MemoryBudget& budget,
                                                          const std::string& label);
};

} // namespace oos::assembly
