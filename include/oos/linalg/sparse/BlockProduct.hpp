#pragma once

#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/CancellationToken.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/dense/DenseMatrixView.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/DofSelection.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace oos::linalg
{

// The products of a symmetric matrix in node blocks with vectors on the equations of a DofSelection, read from the
// blocks: Y = A·X for the kept DOFs, without the scalar copy of the matrix (SymmetricCsc::fromBlocks).
//
// The blocks are read in the order they are stored in (the columns of the pattern, node after node), so the matrix
// is read from one end to the other, and each row of Y receives its terms in that order whatever the threads and
// the grouping of the columns: the same bits on every run. It is not the order of the product of the scalar copy
// (ascending equations): the two products differ by rounding, in their last bits.
//
// PERFORMANCE: a pencil that makes its products from the blocks holds no scalar copy of the matrix (12 bytes a term
// beside the blocks). Measured on one thread on a grid of quadrilaterals with 6 DOFs a node in a fill-reducing
// order, at 240 000 equations (6.6 M terms): one vector 4.2 ms against the 4.9 ms of the scalar copy, a block of 8
// vectors 19 ms against 29 ms; at 960 000 equations 18 ms against 21 ms and 78 ms against 171 ms (the scalar copy is
// read once too, but its 12 bytes a term against 8, and each of its terms looks its row up). Reading the blocks in
// the order of the equations instead, which gives the bits of the scalar copy, takes the blocks out of their order
// in memory: 15 ms for one vector and 44 ms for 8 at 240 000 equations, 184 ms for 8 at 960 000.
//
// Thread-safety: the products only read; several may run at once. Ownership: references the matrix (with its
// pattern) and the selection, which must outlive it; owns the equations of the nodes (budgeted: 5 bytes a node).
// Movable, not copyable.
class BlockProduct
{
public:
    // Throws std::invalid_argument when the selection was not made for the pattern of the matrix (other node DOF
    // counts), MemoryBudgetError when the equations of the nodes do not fit.
    BlockProduct(const BlockSparseMatrix& matrix, const DofSelection& selection, base::MemoryBudget& budget);

    // The equations of the selection: the rows of X and of Y.
    [[nodiscard]] std::int32_t dimension() const noexcept { return m_selection->keptDofCount(); }

    // y = A·x, serial. Throws std::invalid_argument when a size is not dimension().
    void multiply(std::span<const double> x, std::span<double> y) const;

    // Y = A·X for a block of vectors (X and Y dimension() × r, distinct storage): each column as multiply() makes it,
    // whatever the block and the pool. The columns are made by groups of at most SymmetricCsc::MULTIPLY_GROUP_COLUMNS
    // in one pass over the blocks, and the groups are the pieces of the parallel work. Throws std::invalid_argument
    // when a size differs; OperationCancelledError between pieces.
    void multiply(ConstDenseMatrixView x, DenseMatrixView y, base::ThreadPool* pool = nullptr,
                  const base::CancellationToken* cancellation = nullptr) const;

private:
    // Columns [first, first + count) of Y = A·X in one pass over the blocks.
    void multiplyGroup(ConstDenseMatrixView x, DenseMatrixView y, std::size_t first, std::size_t count) const;

    const BlockSparseMatrix* m_matrix;
    const DofSelection* m_selection;
    // Per node: its first equation, and the components it keeps, one bit each (the kept DOFs of a node are
    // consecutive equations in the order of the components: the product finds the rows of a node in a vector
    // without looking each equation up in the selection).
    base::BudgetedBuffer<std::int32_t> m_firstEquation;
    base::BudgetedBuffer<std::uint8_t> m_keptComponents;
};

} // namespace oos::linalg
