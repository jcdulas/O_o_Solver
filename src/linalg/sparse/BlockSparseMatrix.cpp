#include "oos/linalg/sparse/BlockSparseMatrix.hpp"

#include "oos/base/threading/ParallelFor.hpp"
#include "oos/linalg/sparse/OriginalMatrix.hpp"

#include <algorithm>
#include <cstddef>
#include <string>

namespace oos::linalg
{

BlockSparseMatrix::BlockSparseMatrix(const SparsePattern& pattern, base::MemoryBudget& budget, const std::string& label)
    : m_pattern(&pattern), m_values(budget, static_cast<std::size_t>(pattern.valueCount()), label)
{
}

BlockSparseMatrix::BlockSparseMatrix(const SparsePattern& pattern, base::MemoryBudget& budget, const std::string& label,
                                     base::ThreadPool* pool)
    : m_pattern(&pattern), m_values(budget, static_cast<std::size_t>(pattern.valueCount()), label, base::FOR_OVERWRITE)
{
    base::fillOnPool(pool, m_values.span(), 0.0);
}

std::span<double> BlockSparseMatrix::blockValues(std::int64_t block) noexcept
{
    const std::int64_t begin = m_pattern->blockValueOffset(block);
    return m_values.span().subspan(static_cast<std::size_t>(begin),
                                   static_cast<std::size_t>(m_pattern->blockValueOffset(block + 1) - begin));
}

std::span<const double> BlockSparseMatrix::blockValues(std::int64_t block) const noexcept
{
    const std::int64_t begin = m_pattern->blockValueOffset(block);
    return m_values.span().subspan(static_cast<std::size_t>(begin),
                                   static_cast<std::size_t>(m_pattern->blockValueOffset(block + 1) - begin));
}

void BlockSparseMatrix::setZero() noexcept
{
    std::fill_n(m_values.data(), m_values.size(), 0.0);
}

// The products are those of the matrix read as its own original (OriginalMatrix: no block saved), which holds the
// loops for both.
void BlockSparseMatrix::multiply(std::span<const double> x, std::span<double> y) const
{
    OriginalMatrix(*this).multiply(x, y);
}

void BlockSparseMatrix::multiply(ConstDenseMatrixView x, DenseMatrixView y, base::ThreadPool* pool) const
{
    OriginalMatrix(*this).multiply(x, y, pool);
}

} // namespace oos::linalg
