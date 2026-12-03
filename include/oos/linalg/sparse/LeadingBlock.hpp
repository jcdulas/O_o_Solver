#pragma once

#include "oos/base/threading/CancellationToken.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/dense/DenseMatrixView.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace oos::linalg
{

// The leading principal block of a SymmetricCsc, its first equations, read where it is: the interior block K_oo of a
// unit whose boundary equations come last (the fixed-interface modes of Craig-Bampton), without a copy of its terms.
//
// The rows of a column ascend, so the terms of the block are the first of each of its columns: the view is the
// matrix with an end for each column (SymmetricCsc::leadingColumnEnds, 8 bytes a column, in place of the 12 bytes a
// term of SymmetricCsc::leadingBlock). The whole matrix is its own leading block, with the ends it has. What reads a
// matrix by its columns (a product, a front source, the copy of its terms that are not zero) reads a leading block
// the same way, and has the bits it has on the copy of the block: the same terms in the same order.
//
// Thread-safety: immutable; the products only read. Ownership: a view (four spans): the matrix and the column ends
// must outlive it. Copyable.
class LeadingBlock
{
public:
    // An empty block (dimension 0).
    LeadingBlock() = default;
    // The whole of `matrix`.
    // NOLINTNEXTLINE(google-explicit-constructor)
    LeadingBlock(const SymmetricCsc& matrix) noexcept;
    // The first columnEnds.size() equations of `matrix`, column j ending before the term columnEnds[j]
    // (SymmetricCsc::leadingColumnEnds; two matrices of one structure share them). Throws std::invalid_argument when
    // there are more ends than columns.
    LeadingBlock(const SymmetricCsc& matrix, std::span<const std::int64_t> columnEnds);

    [[nodiscard]] std::int32_t dimension() const noexcept { return static_cast<std::int32_t>(m_ends.size()); }
    // The terms of column j are [columnBegins()[j], columnEnds()[j]) of rowIndices() and values(), the arrays of the
    // matrix; the rows ascend from the diagonal on.
    [[nodiscard]] std::span<const std::int64_t> columnBegins() const noexcept { return m_begins; }
    [[nodiscard]] std::span<const std::int64_t> columnEnds() const noexcept { return m_ends; }
    [[nodiscard]] std::span<const std::int32_t> rowIndices() const noexcept { return m_rows; }
    [[nodiscard]] std::span<const double> values() const noexcept { return m_values; }

    // The stored terms of the block, and those whose value is zero.
    [[nodiscard]] std::int64_t termCount() const noexcept;
    [[nodiscard]] std::int64_t zeroTermCount() const noexcept;
    // True when `other` has the same dimension and the same rows in every column.
    [[nodiscard]] bool hasSameStructure(const LeadingBlock& other) const noexcept;

    // y = A·x for the block, serial; Y = A·X for a block of vectors, as SymmetricCsc::multiply makes them (the groups
    // of columns, the pool, the same bits whatever both). Throw std::invalid_argument when a size is not
    // dimension(); OperationCancelledError between pieces.
    void multiply(std::span<const double> x, std::span<double> y) const;
    void multiply(ConstDenseMatrixView x, DenseMatrixView y, base::ThreadPool* pool = nullptr,
                  const base::CancellationToken* cancellation = nullptr) const;

private:
    // Columns [first, first + count) of Y = A·X, count at most SymmetricCsc::MULTIPLY_GROUP_COLUMNS, in one pass.
    void multiplyGroup(ConstDenseMatrixView x, DenseMatrixView y, std::size_t first, std::size_t count) const;

    std::span<const std::int64_t> m_begins;
    std::span<const std::int64_t> m_ends;
    std::span<const std::int32_t> m_rows;
    std::span<const double> m_values;
};

} // namespace oos::linalg
