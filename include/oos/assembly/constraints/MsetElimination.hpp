#pragma once

#include "oos/assembly/constraints/RigidElimination.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/SavedBlocks.hpp"

#include <string>

namespace oos::assembly
{

// The reduction of the g-set stiffness to the n set by the elimination of the dependent DOFs (linear elimination of
// the multipoint constraints): with u_m = Gm·u_n,
//     Knn = K̄nn + K̄nm·Gm + Gmᵀ·K̄mn + Gmᵀ·K̄mm·Gm,
// computed on the node-block structure, one node with dependent DOFs at a time, on several threads (MsetProducts).
// The rows and columns of the m DOFs keep their Kgg values: the DofSelection of the f set removes them.
//
// In place: Knn is written over Kgg. The terms read are those of the columns of the m DOFs, K(i, d) and K(d, e); the
// terms written are those of two n DOFs (the rows of Gm are on n DOFs only, RigidElimination): no term is read after
// it was written, so the result is that of a reduction into a copy, without the copy.
//
// PERFORMANCE: what reads Kgg afterwards (the forces of constraint K·u, the residuals) reads Knn with the blocks the
// elimination changed, saved before it (linalg::SavedBlocks, linalg::OriginalMatrix), in place of a second matrix.
// Measured on a square plate of ShellQuad4 with rigid stars on 3 × 3 grid points (36 stars at 100 000 DOFs, 144 at
// 400 000): 0.7 % of the blocks change.
//
// Determinism: the bits do not depend on the threads (MsetProducts).
class MsetElimination
{
public:
    // Writes Knn over the Kgg that `matrix` holds; nothing without an m set. Preconditions: the pattern of the matrix
    // has `graph` for graph and holds the couplings of MsetCouplings for `gm` (std::invalid_argument otherwise: a term
    // outside the pattern). `pool` may be null. Throws MemoryBudgetError; the matrix is then unchanged.
    static void reduce(linalg::BlockSparseMatrix& matrix, const linalg::NodeGraph& graph, const RigidElimination& gm,
                       base::MemoryBudget& budget, base::ThreadPool* pool);

    // reduce() with the blocks it may change saved before it (MsetProducts::changedBlocks; none without an m set): the
    // matrix before the reduction is linalg::OriginalMatrix(matrix, the saved blocks).
    // Throws MemoryBudgetError when the saved blocks or their flags do not fit; the matrix is then unchanged.
    [[nodiscard]] static linalg::SavedBlocks reduceSaving(linalg::BlockSparseMatrix& matrix,
                                                          const linalg::NodeGraph& graph, const RigidElimination& gm,
                                                          base::MemoryBudget& budget, const std::string& label,
                                                          base::ThreadPool* pool);
};

} // namespace oos::assembly
