#include "oos/linalg/sparse/OriginalMatrix.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace oos::linalg
{

namespace
{

// The DOFs of one node in a vector: the first and how many (1 to SparsePattern::MAX_NODE_DOFS).
struct NodeDofs
{
    std::size_t first;
    std::size_t count;
};

// y += V*x for one stored block V (column-major, the DOFs of the node `rows` by those of the node `columns`) and, off
// the diagonal (isTransposed), y += transpose(V)*x for the upper block it stands for. Each element of y receives the
// block's terms in the order of the textbook loops (for c, for r: y(rows + r) += V(r, c)*x(columns + c), and off the
// diagonal y(columns + c) += V(r, c)*x(rows + r)): an element of the lower part by c increasing, one of the transpose
// by r increasing, each product rounded before it is added (linalg: -ffp-contract=off). The two parts write the DOFs
// of different nodes, so applying the transpose apart keeps the order of every element's terms (the same bits).
// PERFORMANCE: each part sums in local accumulators, where the interleaved loops read and wrote y through memory the
// compiler had to assume aliased (the products of the stiffness with the basis vectors of every static analysis: its
// SPC forces and EPSILON residuals).
// Measured on a stiffened barrel panel model.
void applyBlock(const double* values, NodeDofs rows, NodeDofs columns, bool isTransposed, const double* x,
                double* y) noexcept
{
    constexpr auto MAX_DOFS = static_cast<std::size_t>(SparsePattern::MAX_NODE_DOFS);
    std::array<double, MAX_DOFS> lower{};
    for (std::size_t r = 0; r < rows.count; ++r)
        lower[r] = y[rows.first + r];
    for (std::size_t c = 0; c < columns.count; ++c)
    {
        const double xc = x[columns.first + c];
        const double* column = values + c * rows.count;
        for (std::size_t r = 0; r < rows.count; ++r)
            lower[r] += column[r] * xc;
    }
    for (std::size_t r = 0; r < rows.count; ++r)
        y[rows.first + r] = lower[r];
    if (!isTransposed)
        return;
    for (std::size_t c = 0; c < columns.count; ++c)
    {
        const double* column = values + c * rows.count;
        double sum = y[columns.first + c];
        for (std::size_t r = 0; r < rows.count; ++r)
            sum += column[r] * x[rows.first + r];
        y[columns.first + c] = sum;
    }
}

// The values of the blocks of an original matrix, asked block after block in ascending order: those of the matrix,
// but for a saved block, whose saved values are found by a position that moves on with the blocks (no search).
class BlockReader
{
public:
    BlockReader(const BlockSparseMatrix& matrix, const SavedBlocks* saved) noexcept
        : m_values(matrix.values().data()), m_pattern(&matrix.pattern()), m_saved(saved)
    {
        if (saved != nullptr)
            m_savedBlocks = saved->blocks();
    }

    // The values of `block`; the blocks must be asked in ascending order.
    [[nodiscard]] const double* valuesOf(std::int64_t block) noexcept
    {
        if (m_next < m_savedBlocks.size() && m_savedBlocks[m_next] == block)
            return m_saved->valuesAt(m_next++);
        return m_values + m_pattern->blockValueOffset(block);
    }

private:
    const double* m_values;
    const SparsePattern* m_pattern;
    const SavedBlocks* m_saved;
    std::span<const std::int64_t> m_savedBlocks;
    std::size_t m_next = 0; // the first saved block not passed yet
};

// The most columns one task of the block product takes: the 6 × 6 block of the matrix stays in the first-level cache
// while it is applied to them, and the accesses to the columns' rows stay few enough for the cache too.
constexpr std::size_t MAX_COLUMNS_PER_TASK = 16;

} // namespace

std::span<const double> OriginalMatrix::blockValues(std::int64_t block) const noexcept
{
    if (m_saved != nullptr)
    {
        const std::size_t position = m_saved->positionOf(block);
        if (position < m_saved->blocks().size())
            return {m_saved->valuesAt(position), m_matrix->blockValues(block).size()};
    }
    return m_matrix->blockValues(block);
}

void OriginalMatrix::multiply(std::span<const double> x, std::span<double> y) const
{
    const SparsePattern& pattern = m_matrix->pattern();
    const auto dofs = static_cast<std::size_t>(pattern.dofCount());
    if (x.size() != dofs || y.size() != dofs)
        throw std::invalid_argument(
            base::concatenate({"BlockSparseMatrix::multiply: expected vectors of ", std::to_string(dofs),
                               " values, found ", std::to_string(x.size()), " and ", std::to_string(y.size())}));
    std::fill(y.begin(), y.end(), 0.0);
    BlockReader reader(*m_matrix, m_saved);
    for (std::int32_t column = 0; column < pattern.nodeCount(); ++column)
    {
        const NodeDofs columnDofs{static_cast<std::size_t>(pattern.firstDof(column)),
                                  static_cast<std::size_t>(pattern.nodeDofCount(column))};
        for (std::int64_t block = pattern.columnBegin(column); block < pattern.columnBegin(column + 1); ++block)
        {
            const std::int32_t row = pattern.blockRow(block);
            const NodeDofs rowDofs{static_cast<std::size_t>(pattern.firstDof(row)),
                                   static_cast<std::size_t>(pattern.nodeDofCount(row))};
            applyBlock(reader.valuesOf(block), rowDofs, columnDofs, row != column, x.data(), y.data());
        }
    }
}

// PERFORMANCE: the products of a symmetric stiffness with many vectors (the SPC forces and the EPSILON residuals of the
// basis vectors of a static analysis) read the matrix once per group of columns instead of once per column, and the
// groups run on the pool; each column's terms come in the order of multiply(), with the same separately rounded
// operations (linalg is compiled with -ffp-contract=off), so the bits are those of the products one by one.
// Measured on the output recovery of large models.
void OriginalMatrix::multiply(ConstDenseMatrixView x, DenseMatrixView y, base::ThreadPool* pool) const
{
    const SparsePattern& pattern = m_matrix->pattern();
    const auto dofs = static_cast<std::size_t>(pattern.dofCount());
    if (x.rows != dofs || y.rows != dofs || x.columns != y.columns)
        throw std::invalid_argument(base::concatenate(
            {"BlockSparseMatrix::multiply: expected blocks of ", std::to_string(dofs),
             " rows with as many columns, found ", std::to_string(x.rows), " × ", std::to_string(x.columns), " and ",
             std::to_string(y.rows), " × ", std::to_string(y.columns)}));
    const std::size_t columns = x.columns;
    if (columns == 0)
        return;
    const std::size_t threads = pool != nullptr ? pool->threadCount() : 1;
    const std::size_t perTask = std::clamp<std::size_t>((columns + threads - 1) / threads, 1, MAX_COLUMNS_PER_TASK);
    const std::size_t tasks = (columns + perTask - 1) / perTask;
    const auto group = [&](std::size_t task)
    {
        const std::size_t first = task * perTask;
        const std::size_t last = std::min(columns, first + perTask);
        for (std::size_t j = first; j < last; ++j)
            std::fill_n(&y(0, j), dofs, 0.0);
        BlockReader reader(*m_matrix, m_saved);
        for (std::int32_t column = 0; column < pattern.nodeCount(); ++column)
        {
            const NodeDofs columnDofs{static_cast<std::size_t>(pattern.firstDof(column)),
                                      static_cast<std::size_t>(pattern.nodeDofCount(column))};
            for (std::int64_t block = pattern.columnBegin(column); block < pattern.columnBegin(column + 1); ++block)
            {
                const std::int32_t row = pattern.blockRow(block);
                const NodeDofs rowDofs{static_cast<std::size_t>(pattern.firstDof(row)),
                                       static_cast<std::size_t>(pattern.nodeDofCount(row))};
                const double* values = reader.valuesOf(block);
                // The block of multiply() on each column, so that each column receives its terms in the same order.
                for (std::size_t j = first; j < last; ++j)
                    applyBlock(values, rowDofs, columnDofs, row != column, x.pointer(0, j), &y(0, j));
            }
        }
    };
    if (pool != nullptr && tasks > 1)
        pool->runBatch(tasks, group);
    else
        for (std::size_t task = 0; task < tasks; ++task)
            group(task);
}

} // namespace oos::linalg
