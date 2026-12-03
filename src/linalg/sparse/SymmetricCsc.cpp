#include "oos/linalg/sparse/SymmetricCsc.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/linalg/sparse/LeadingBlock.hpp"
#include "oos/linalg/sparse/OwnedBlocks.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace oos::linalg
{
namespace
{

// The owners of columns per piece of the parallel conversion (fromBlocks), some 6 equations each.
constexpr std::size_t OWNERS_PER_PIECE = 1024;
// The most DOFs of a node (a grid point's six).
constexpr std::size_t MAX_NODE_DOFS = 6;

} // namespace

SymmetricCsc SymmetricCsc::fromBlocks(const BlockSparseMatrix& matrix, const DofSelection& selection,
                                      base::MemoryBudget& budget, base::ThreadPool* pool,
                                      const base::OperationControl& control)
{
    const SparsePattern& pattern = matrix.pattern();
    SymmetricCsc result;
    result.m_dimension = selection.keptDofCount();
    const auto dimension = static_cast<std::size_t>(result.m_dimension);
    // PERFORMANCE: the terms gathered by the node that owns their columns (OwnedBlocks), on the pool: each column is
    // written by its owner alone; every column is then sorted by row, so the result is the serial conversion's
    // whatever the threads (each (row, column) appears once). The two passes over the blocks ran on one thread: 0.15
    // of the 0.18 s of the conversion of the 1 M DOF plate.
    // Measured on the 1 M DOF plate.
    const OwnedBlocks owned(pattern, selection, budget);
    const std::span<const std::int32_t> owners = owned.owners();
    const std::size_t ownerCount = owners.size();
    result.m_columnOffsets = base::BudgetedBuffer<std::int64_t>(budget, dimension + 1, "symmetric CSC: offsets");
    base::parallelFor(
        pool, ownerCount, OWNERS_PER_PIECE,
        [&](std::size_t first, std::size_t end)
        {
            for (std::size_t k = first; k < end; ++k)
                owned.forEachTerm(matrix, owners[k], [&](std::int32_t, std::int32_t column, double)
                                  { ++result.m_columnOffsets[static_cast<std::size_t>(column) + 1]; });
        },
        control.cancellation);
    for (std::size_t j = 0; j < dimension; ++j)
        result.m_columnOffsets[j + 1] += result.m_columnOffsets[j];
    const auto nonZeros = static_cast<std::size_t>(result.m_columnOffsets[dimension]);
    result.m_rows = base::BudgetedBuffer<std::int32_t>(budget, nonZeros, "symmetric CSC: rows", base::FOR_OVERWRITE);
    result.m_values = base::BudgetedBuffer<double>(budget, nonZeros, "symmetric CSC: values", base::FOR_OVERWRITE);
    base::parallelFor(
        pool, ownerCount, OWNERS_PER_PIECE,
        [&](std::size_t first, std::size_t end)
        {
            std::vector<std::pair<std::int32_t, double>> column; // bounded by a column
            for (std::size_t k = first; k < end; ++k)
            {
                const std::int32_t owner = owners[k];
                const auto firstColumn = static_cast<std::size_t>(owned.firstEquation(owner));
                // The owner's columns: its consecutive equations (at most a node's DOFs).
                std::array<std::int64_t, MAX_NODE_DOFS> cursor{};
                std::size_t columns = 0;
                for (int c = 0; c < pattern.nodeDofCount(owner); ++c)
                    columns += selection.equation(owner, c) != DofSelection::ELIMINATED ? 1 : 0;
                for (std::size_t j = 0; j < columns; ++j)
                    cursor[j] = result.m_columnOffsets[firstColumn + j];
                owned.forEachTerm(matrix, owner,
                                  [&](std::int32_t row, std::int32_t columnEquation, double value)
                                  {
                                      const auto at = static_cast<std::size_t>(
                                          cursor[static_cast<std::size_t>(columnEquation) - firstColumn]++);
                                      result.m_rows[at] = row;
                                      result.m_values[at] = value;
                                  });
                // Each (row, column) appears once (one block per node pair, one term per DOF pair): sorting by row is
                // total.
                for (std::size_t j = firstColumn; j < firstColumn + columns; ++j)
                {
                    const auto begin = static_cast<std::size_t>(result.m_columnOffsets[j]);
                    const auto stop = static_cast<std::size_t>(result.m_columnOffsets[j + 1]);
                    column.clear();
                    for (std::size_t t = begin; t < stop; ++t)
                        column.emplace_back(result.m_rows[t], result.m_values[t]);
                    std::sort(column.begin(), column.end(),
                              [](const auto& a, const auto& b) { return a.first < b.first; });
                    for (std::size_t t = begin; t < stop; ++t)
                    {
                        result.m_rows[t] = column[t - begin].first;
                        result.m_values[t] = column[t - begin].second;
                    }
                }
                control.advance(columns);
            }
        },
        control.cancellation);
    return result;
}

SymmetricCsc SymmetricCsc::combine(double alpha, const SymmetricCsc& a, double beta, const SymmetricCsc& b,
                                   base::MemoryBudget& budget)
{
    if (!a.hasSameStructure(b))
        throw std::invalid_argument(base::concatenate(
            {"SymmetricCsc::combine: the matrices must have the same structure, found dimensions ",
             std::to_string(a.m_dimension), " and ", std::to_string(b.m_dimension), " with ",
             std::to_string(a.nonZeroCount()), " and ", std::to_string(b.nonZeroCount()),
             " terms or other rows; assemble both on one sparse pattern and convert them with one DOF selection"}));
    SymmetricCsc result;
    result.m_dimension = a.m_dimension;
    const auto dimension = static_cast<std::size_t>(a.m_dimension);
    const std::size_t nonZeros = a.m_rows.size();
    result.m_columnOffsets =
        base::BudgetedBuffer<std::int64_t>(budget, dimension + 1, "symmetric CSC: offsets", base::FOR_OVERWRITE);
    result.m_rows = base::BudgetedBuffer<std::int32_t>(budget, nonZeros, "symmetric CSC: rows", base::FOR_OVERWRITE);
    result.m_values = base::BudgetedBuffer<double>(budget, nonZeros, "symmetric CSC: values", base::FOR_OVERWRITE);
    std::copy_n(a.m_columnOffsets.data(), dimension + 1, result.m_columnOffsets.data());
    std::copy_n(a.m_rows.data(), nonZeros, result.m_rows.data());
    for (std::size_t k = 0; k < nonZeros; ++k)
    {
        // Two products and a sum, each rounded (no fused multiply-add is allowed by -ffp-contract=off): the same bits
        // on every machine.
        const double left = alpha * a.m_values[k];
        const double right = beta * b.m_values[k];
        result.m_values[k] = left + right;
    }
    return result;
}

void SymmetricCsc::scaleSymmetric(std::span<const double> scale)
{
    if (scale.size() != static_cast<std::size_t>(m_dimension))
        throw std::invalid_argument(
            base::concatenate({"SymmetricCsc::scaleSymmetric: expected ", std::to_string(m_dimension),
                               " scales (one per equation), found ", std::to_string(scale.size())}));
    for (std::size_t j = 0; j < scale.size(); ++j)
        for (auto k = m_columnOffsets[j]; k < m_columnOffsets[j + 1]; ++k)
        {
            const auto term = static_cast<std::size_t>(k);
            m_values[term] = scale[static_cast<std::size_t>(m_rows[term])] * m_values[term] * scale[j];
        }
}

SymmetricCsc SymmetricCsc::leadingBlock(const SymmetricCsc& matrix, std::int32_t size, base::MemoryBudget& budget)
{
    if (size < 0 || size > matrix.m_dimension)
        throw std::invalid_argument(
            base::concatenate({"SymmetricCsc::leadingBlock: expected a size in [0, ",
                               std::to_string(matrix.m_dimension), "], found ", std::to_string(size)}));
    const auto columns = static_cast<std::size_t>(size);
    // The rows of a column are ascending: those of the block are a prefix of each column.
    std::size_t nonZeros = 0;
    for (std::size_t j = 0; j < columns; ++j)
        for (auto k = matrix.m_columnOffsets[j]; k < matrix.m_columnOffsets[j + 1]; ++k)
            nonZeros += matrix.m_rows[static_cast<std::size_t>(k)] < size ? 1 : 0;
    SymmetricCsc result;
    result.m_dimension = size;
    result.m_columnOffsets =
        base::BudgetedBuffer<std::int64_t>(budget, columns + 1, "symmetric CSC: offsets", base::FOR_OVERWRITE);
    result.m_rows = base::BudgetedBuffer<std::int32_t>(budget, nonZeros, "symmetric CSC: rows", base::FOR_OVERWRITE);
    result.m_values = base::BudgetedBuffer<double>(budget, nonZeros, "symmetric CSC: values", base::FOR_OVERWRITE);
    std::size_t next = 0;
    result.m_columnOffsets[0] = 0;
    for (std::size_t j = 0; j < columns; ++j)
    {
        for (auto k = matrix.m_columnOffsets[j]; k < matrix.m_columnOffsets[j + 1]; ++k)
        {
            const auto entry = static_cast<std::size_t>(k);
            if (matrix.m_rows[entry] >= size)
                continue;
            result.m_rows[next] = matrix.m_rows[entry];
            result.m_values[next] = matrix.m_values[entry];
            ++next;
        }
        result.m_columnOffsets[j + 1] = static_cast<std::int64_t>(next);
    }
    return result;
}

SymmetricCsc SymmetricCsc::fromCompressedColumns(std::int32_t dimension, std::span<const std::int64_t> offsets,
                                                 std::span<const std::int32_t> rows, std::span<const double> values,
                                                 base::MemoryBudget& budget)
{
    const auto columns = static_cast<std::size_t>(std::max(dimension, 0));
    if (dimension < 0 || offsets.size() != columns + 1 || offsets.front() != 0 ||
        static_cast<std::size_t>(offsets.back()) != rows.size() || rows.size() != values.size())
        throw std::invalid_argument(base::concatenate(
            {"SymmetricCsc::fromCompressedColumns: expected ", std::to_string(columns + 1), " offsets from 0 to the ",
             std::to_string(rows.size()), " rows and as many values, found ", std::to_string(offsets.size()),
             " offsets and ", std::to_string(values.size()), " values; give the lower triangle by columns"}));
    for (std::size_t j = 0; j < columns; ++j)
    {
        for (auto k = offsets[j]; k < offsets[j + 1]; ++k)
        {
            const std::int32_t row = rows[static_cast<std::size_t>(k)];
            const bool isAscending = k == offsets[j] || rows[static_cast<std::size_t>(k) - 1] < row;
            if (row < static_cast<std::int32_t>(j) || row >= dimension || !isAscending)
                throw std::invalid_argument(base::concatenate(
                    {"SymmetricCsc::fromCompressedColumns: column ", std::to_string(j), " has the row ",
                     std::to_string(row), "; give each column's rows of the lower triangle, ascending and below ",
                     std::to_string(dimension)}));
        }
    }
    SymmetricCsc result;
    result.m_dimension = dimension;
    result.m_columnOffsets =
        base::BudgetedBuffer<std::int64_t>(budget, columns + 1, "symmetric CSC: offsets", base::FOR_OVERWRITE);
    result.m_rows = base::BudgetedBuffer<std::int32_t>(budget, rows.size(), "symmetric CSC: rows", base::FOR_OVERWRITE);
    result.m_values = base::BudgetedBuffer<double>(budget, values.size(), "symmetric CSC: values", base::FOR_OVERWRITE);
    std::copy(offsets.begin(), offsets.end(), result.m_columnOffsets.data());
    std::copy(rows.begin(), rows.end(), result.m_rows.data());
    std::copy(values.begin(), values.end(), result.m_values.data());
    return result;
}

base::BudgetedBuffer<std::int64_t> SymmetricCsc::leadingColumnEnds(std::int32_t size,
                                                                   base::MemoryBudget& budget) const
{
    if (size < 0 || size > m_dimension)
        throw std::invalid_argument(
            base::concatenate({"SymmetricCsc::leadingColumnEnds: expected a size in [0, ",
                               std::to_string(m_dimension), "], found ", std::to_string(size)}));
    const auto columns = static_cast<std::size_t>(size);
    base::BudgetedBuffer<std::int64_t> ends(budget, columns, "symmetric CSC: leading column ends",
                                            base::FOR_OVERWRITE);
    const std::int32_t* rows = m_rows.data();
    for (std::size_t j = 0; j < columns; ++j)
        ends[j] = std::lower_bound(rows + m_columnOffsets[j], rows + m_columnOffsets[j + 1], size) - rows;
    return ends;
}

SymmetricCsc SymmetricCsc::withoutZeroTerms(const SymmetricCsc& matrix, base::MemoryBudget& budget)
{
    return withoutZeroTerms(LeadingBlock(matrix), budget);
}

SymmetricCsc SymmetricCsc::withoutZeroTerms(const LeadingBlock& block, base::MemoryBudget& budget)
{
    const auto columns = static_cast<std::size_t>(block.dimension());
    const auto kept = static_cast<std::size_t>(block.termCount() - block.zeroTermCount());
    const std::span<const std::int64_t> begins = block.columnBegins();
    const std::span<const std::int64_t> ends = block.columnEnds();
    const std::span<const std::int32_t> rows = block.rowIndices();
    const std::span<const double> values = block.values();
    SymmetricCsc result;
    result.m_dimension = block.dimension();
    result.m_columnOffsets =
        base::BudgetedBuffer<std::int64_t>(budget, columns + 1, "symmetric CSC: offsets", base::FOR_OVERWRITE);
    result.m_rows = base::BudgetedBuffer<std::int32_t>(budget, kept, "symmetric CSC: rows", base::FOR_OVERWRITE);
    result.m_values = base::BudgetedBuffer<double>(budget, kept, "symmetric CSC: values", base::FOR_OVERWRITE);
    std::size_t next = 0;
    result.m_columnOffsets[0] = 0;
    for (std::size_t j = 0; j < columns; ++j)
    {
        for (auto k = static_cast<std::size_t>(begins[j]); k < static_cast<std::size_t>(ends[j]); ++k)
        {
            if (values[k] == 0.0)
                continue;
            result.m_rows[next] = rows[k];
            result.m_values[next] = values[k];
            ++next;
        }
        result.m_columnOffsets[j + 1] = static_cast<std::int64_t>(next);
    }
    return result;
}

std::int64_t SymmetricCsc::zeroTermCount() const noexcept
{
    return std::count(m_values.data(), m_values.data() + m_values.size(), 0.0);
}

bool SymmetricCsc::hasSameStructure(const SymmetricCsc& other) const noexcept
{
    if (m_dimension != other.m_dimension || m_rows.size() != other.m_rows.size())
        return false;
    const auto offsets = static_cast<std::size_t>(m_dimension) + (m_columnOffsets.empty() ? 0 : 1);
    return std::equal(m_columnOffsets.data(), m_columnOffsets.data() + offsets, other.m_columnOffsets.data()) &&
           std::equal(m_rows.data(), m_rows.data() + m_rows.size(), other.m_rows.data());
}

void SymmetricCsc::multiply(ConstDenseMatrixView x, DenseMatrixView y, base::ThreadPool* pool,
                            const base::CancellationToken* cancellation) const
{
    const auto dimension = static_cast<std::size_t>(m_dimension);
    if (x.rows != dimension || y.rows != dimension || x.columns != y.columns)
        throw std::invalid_argument(base::concatenate(
            {"SymmetricCsc::multiply: expected blocks of ", std::to_string(dimension),
             " rows with the same columns, found ", std::to_string(x.rows), " × ", std::to_string(x.columns), " and ",
             std::to_string(y.rows), " × ", std::to_string(y.columns)}));
    // The whole matrix is its own leading block: the product by groups of columns is there.
    LeadingBlock(*this).multiply(x, y, pool, cancellation);
}

void SymmetricCsc::multiply(std::span<const double> x, std::span<double> y) const
{
    const auto dimension = static_cast<std::size_t>(m_dimension);
    if (x.size() != dimension || y.size() != dimension)
        throw std::invalid_argument(
            base::concatenate({"SymmetricCsc::multiply: expected vectors of ", std::to_string(dimension),
                               " values, found ", std::to_string(x.size()), " and ", std::to_string(y.size())}));
    std::fill(y.begin(), y.end(), 0.0);
    for (std::size_t j = 0; j < dimension; ++j)
    {
        for (auto k = static_cast<std::size_t>(m_columnOffsets[j]);
             k < static_cast<std::size_t>(m_columnOffsets[j + 1]); ++k)
        {
            const auto i = static_cast<std::size_t>(m_rows[k]);
            y[i] += m_values[k] * x[j];
            if (i != j)
                y[j] += m_values[k] * x[i];
        }
    }
}

} // namespace oos::linalg
