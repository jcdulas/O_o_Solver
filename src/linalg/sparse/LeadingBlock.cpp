#include "oos/linalg/sparse/LeadingBlock.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/base/threading/ParallelFor.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>
#include <string>

namespace oos::linalg
{

namespace
{

// Columns [first, first + Width) of Y = A·X in one pass over the terms of A (its lower triangle by columns: column j
// holds the terms [begins[j], ends[j]) of rows and values). Each column of Y gets the sums
// SymmetricCsc::multiply(span, span) makes, in the same order: a value of row j is first added to by the columns
// before j (their term of row j), then by column j.
template <std::size_t Width>
void multiplyColumnsTogether(std::span<const std::int64_t> begins, std::span<const std::int64_t> ends,
                             std::span<const std::int32_t> rows, std::span<const double> values,
                             ConstDenseMatrixView x, DenseMatrixView y, std::size_t first)
{
    std::array<const double*, Width> xColumns;
    std::array<double*, Width> yColumns;
    for (std::size_t c = 0; c < Width; ++c)
    {
        xColumns[c] = x.pointer(0, first + c);
        yColumns[c] = &y(0, first + c);
        std::fill_n(yColumns[c], y.rows, 0.0);
    }
    for (std::size_t j = 0; j < begins.size(); ++j)
    {
        // Row j of X, and row j of Y while column j adds to it (no other row of this column is row j).
        std::array<double, Width> xOfColumn;
        std::array<double, Width> yOfColumn;
        for (std::size_t c = 0; c < Width; ++c)
        {
            xOfColumn[c] = xColumns[c][j];
            yOfColumn[c] = yColumns[c][j];
        }
        for (auto k = static_cast<std::size_t>(begins[j]); k < static_cast<std::size_t>(ends[j]); ++k)
        {
            const auto i = static_cast<std::size_t>(rows[k]);
            const double value = values[k];
            if (i == j)
            {
                for (std::size_t c = 0; c < Width; ++c)
                    yOfColumn[c] += value * xOfColumn[c];
                continue;
            }
            for (std::size_t c = 0; c < Width; ++c)
            {
                yColumns[c][i] += value * xOfColumn[c];
                yOfColumn[c] += value * xColumns[c][i];
            }
        }
        for (std::size_t c = 0; c < Width; ++c)
            yColumns[c][j] = yOfColumn[c];
    }
}

} // namespace

LeadingBlock::LeadingBlock(const SymmetricCsc& matrix) noexcept
    : m_rows(matrix.rowIndices()), m_values(matrix.values())
{
    // A matrix made by default has no offsets: an empty block.
    const std::span<const std::int64_t> offsets = matrix.columnOffsets();
    const auto columns = static_cast<std::size_t>(matrix.dimension());
    if (offsets.size() == columns + 1)
    {
        m_begins = offsets.first(columns);
        m_ends = offsets.subspan(1);
    }
}

LeadingBlock::LeadingBlock(const SymmetricCsc& matrix, std::span<const std::int64_t> columnEnds)
    : m_ends(columnEnds), m_rows(matrix.rowIndices()), m_values(matrix.values())
{
    if (columnEnds.size() > static_cast<std::size_t>(matrix.dimension()))
        throw std::invalid_argument(
            base::concatenate({"LeadingBlock: ", std::to_string(columnEnds.size()), " column ends for a matrix of ",
                               std::to_string(matrix.dimension()),
                               " equations; give the ends of SymmetricCsc::leadingColumnEnds of this matrix"}));
    m_begins = matrix.columnOffsets().first(columnEnds.size());
}

std::int64_t LeadingBlock::termCount() const noexcept
{
    std::int64_t count = 0;
    for (std::size_t j = 0; j < m_ends.size(); ++j)
        count += m_ends[j] - m_begins[j];
    return count;
}

std::int64_t LeadingBlock::zeroTermCount() const noexcept
{
    std::int64_t count = 0;
    for (std::size_t j = 0; j < m_ends.size(); ++j)
        count += std::count(m_values.begin() + m_begins[j], m_values.begin() + m_ends[j], 0.0);
    return count;
}

bool LeadingBlock::hasSameStructure(const LeadingBlock& other) const noexcept
{
    if (m_ends.size() != other.m_ends.size())
        return false;
    for (std::size_t j = 0; j < m_ends.size(); ++j)
    {
        const std::int64_t count = m_ends[j] - m_begins[j];
        if (count != other.m_ends[j] - other.m_begins[j] ||
            !std::equal(m_rows.begin() + m_begins[j], m_rows.begin() + m_ends[j],
                        other.m_rows.begin() + other.m_begins[j]))
            return false;
    }
    return true;
}

void LeadingBlock::multiply(std::span<const double> x, std::span<double> y) const
{
    const auto equations = static_cast<std::size_t>(dimension());
    if (x.size() != equations || y.size() != equations)
        throw std::invalid_argument(
            base::concatenate({"LeadingBlock::multiply: expected vectors of ", std::to_string(equations),
                               " values, found ", std::to_string(x.size()), " and ", std::to_string(y.size())}));
    if (equations == 0)
        return;
    multiplyGroup(ConstDenseMatrixView(x.data(), equations, 1, equations),
                  DenseMatrixView{y.data(), equations, 1, equations}, 0, 1);
}

void LeadingBlock::multiply(ConstDenseMatrixView x, DenseMatrixView y, base::ThreadPool* pool,
                            const base::CancellationToken* cancellation) const
{
    const auto equations = static_cast<std::size_t>(dimension());
    if (x.rows != equations || y.rows != equations || x.columns != y.columns)
        throw std::invalid_argument(base::concatenate(
            {"LeadingBlock::multiply: expected blocks of ", std::to_string(equations),
             " rows with the same columns, found ", std::to_string(x.rows), " x ", std::to_string(x.columns), " and ",
             std::to_string(y.rows), " x ", std::to_string(y.columns)}));
    // PERFORMANCE: the columns of a group in one pass over the terms. A pass per column reads the whole matrix for
    // each (12 bytes per term, far more than the caches hold) and makes one sum after the other; a pass per group
    // reads it once, and the sums of its columns, independent of each other, go side by side. The bits of a column do
    // not depend on its group. Measured on one thread: the mass products of the eigenvalue solve of 1 024 shells of
    // the mixed hybrid formulation (89 859 equations, 8.1 M terms, blocks of 7 columns), 15.8 s by column and 6.3 s
    // by groups, of a solve of 36.5 s then 26.5 s.
    const std::size_t threads = pool != nullptr ? std::max<std::size_t>(pool->threadCount(), 1) : 1;
    const std::size_t groupColumns =
        std::clamp<std::size_t>(base::pieceCount(x.columns, threads), 1, SymmetricCsc::MULTIPLY_GROUP_COLUMNS);
    base::parallelFor(
        pool, base::pieceCount(x.columns, groupColumns), 1,
        [&](std::size_t firstGroup, std::size_t endGroup)
        {
            for (std::size_t group = firstGroup; group < endGroup; ++group)
            {
                const std::size_t first = group * groupColumns;
                multiplyGroup(x, y, first, std::min(groupColumns, x.columns - first));
            }
        },
        cancellation);
}

void LeadingBlock::multiplyGroup(ConstDenseMatrixView x, DenseMatrixView y, std::size_t first,
                                 std::size_t count) const
{
    // One function per width, so that the sums of the columns of a group are written side by side.
    switch (count)
    {
    case 1:
        return multiplyColumnsTogether<1>(m_begins, m_ends, m_rows, m_values, x, y, first);
    case 2:
        return multiplyColumnsTogether<2>(m_begins, m_ends, m_rows, m_values, x, y, first);
    case 3:
        return multiplyColumnsTogether<3>(m_begins, m_ends, m_rows, m_values, x, y, first);
    case 4:
        return multiplyColumnsTogether<4>(m_begins, m_ends, m_rows, m_values, x, y, first);
    case 5:
        return multiplyColumnsTogether<5>(m_begins, m_ends, m_rows, m_values, x, y, first);
    case 6:
        return multiplyColumnsTogether<6>(m_begins, m_ends, m_rows, m_values, x, y, first);
    case 7:
        return multiplyColumnsTogether<7>(m_begins, m_ends, m_rows, m_values, x, y, first);
    default:
        OOS_ASSERT(count == SymmetricCsc::MULTIPLY_GROUP_COLUMNS);
        return multiplyColumnsTogether<8>(m_begins, m_ends, m_rows, m_values, x, y, first);
    }
}

} // namespace oos::linalg
