#pragma once

#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/dense/DenseMatrixView.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/SavedBlocks.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"

#include <cstdint>
#include <span>

namespace oos::linalg
{

// A BlockSparseMatrix as it was before a change made in place: the changed matrix, read with the values its changed
// blocks had (SavedBlocks). Kgg is read this way once the elimination of the dependent DOFs has written Knn over it
// (assembly::MsetElimination): one matrix and the blocks the elimination changed, in place of two matrices.
//
// A matrix that was not changed is its own original: the view is made from it alone, and what takes an
// OriginalMatrix takes a BlockSparseMatrix.
//
// The products visit the blocks in the order of BlockSparseMatrix::multiply, each block with the values it had: they
// have the bits of the products of a copy of the matrix made before the change.
//
// Thread-safety: immutable; the products only read. Ownership: a view (two pointers): the matrix and the saved blocks
// must outlive it. Copyable.
class OriginalMatrix
{
public:
    // `matrix` itself: nothing of it was changed.
    // NOLINTNEXTLINE(google-explicit-constructor)
    OriginalMatrix(const BlockSparseMatrix& matrix) noexcept : m_matrix(&matrix) {}
    // `matrix` before the change that `saved` was made for: `saved` holds the values of every block changed since.
    OriginalMatrix(const BlockSparseMatrix& matrix, const SavedBlocks& saved) noexcept
        : m_matrix(&matrix), m_saved(&saved)
    {
    }

    [[nodiscard]] const SparsePattern& pattern() const noexcept { return m_matrix->pattern(); }
    // The values of a block, as BlockSparseMatrix::blockValues gives them. O(log of the saved blocks).
    [[nodiscard]] std::span<const double> blockValues(std::int64_t block) const noexcept;

    // y = A·x and Y = A·X, as BlockSparseMatrix::multiply makes them (the same order of the terms, the groups of
    // columns on the pool, the same bits whatever the threads). Throw std::invalid_argument for a shape that does
    // not match.
    void multiply(std::span<const double> x, std::span<double> y) const;
    void multiply(ConstDenseMatrixView x, DenseMatrixView y, base::ThreadPool* pool = nullptr) const;

private:
    const BlockSparseMatrix* m_matrix;   // not owned
    const SavedBlocks* m_saved = nullptr; // not owned; null: nothing was changed
};

} // namespace oos::linalg
