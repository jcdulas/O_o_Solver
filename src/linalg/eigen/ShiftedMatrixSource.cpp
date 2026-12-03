#include "oos/linalg/eigen/ShiftedMatrixSource.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace oos::linalg
{

ShiftedMatrixSource::ShiftedMatrixSource(double alpha, const LeadingBlock& a, double beta, const LeadingBlock& b,
                                         std::span<const double> scale, const SymbolicFactor& symbolic)
    : m_alpha(alpha), m_a(a), m_beta(beta), m_b(b), m_scale(scale), m_symbolic(symbolic)
{
    if (!a.hasSameStructure(b))
        throw std::invalid_argument(base::concatenate(
            {"ShiftedMatrixSource: the matrices must have the same structure, found dimensions ",
             std::to_string(a.dimension()), " and ", std::to_string(b.dimension()), " with ",
             std::to_string(a.termCount()), " and ", std::to_string(b.termCount()),
             " terms or other rows; assemble both on one sparse pattern and convert them with one DOF selection"}));
    if (scale.size() != static_cast<std::size_t>(a.dimension()))
        throw std::invalid_argument(
            base::concatenate({"ShiftedMatrixSource: expected ", std::to_string(a.dimension()),
                               " scales (one per equation), found ", std::to_string(scale.size())}));
}

void ShiftedMatrixSource::addTerms(FrontTerms& front)
{
    const auto begins = m_a.columnBegins();
    const auto ends = m_a.columnEnds();
    const auto rows = m_a.rowIndices();
    const std::int32_t endColumn = front.firstColumn + front.columnCount;
    for (std::int32_t j = 0; j < front.columnCount; ++j)
    {
        const auto column = static_cast<std::size_t>(front.firstColumn + j);
        // The rows of a column ascend, as the rows of the front do: each is looked up after the one before.
        auto searchFrom = front.rows.begin();
        for (auto k = static_cast<std::size_t>(begins[column]); k < static_cast<std::size_t>(ends[column]); ++k)
        {
            const std::int32_t row = rows[k];
            std::int32_t position = row - front.firstColumn;
            if (row >= endColumn)
            {
                searchFrom = std::lower_bound(searchFrom, front.rows.end(), row);
                if (searchFrom == front.rows.end() || *searchFrom != row)
                    throw base::InternalError(base::concatenate(
                        {"ShiftedMatrixSource: row ", std::to_string(row), " of column ", std::to_string(column),
                         " is not in the front of supernode ", std::to_string(front.supernode),
                         " (a matrix outside its symbolic factor's structure: a bug of O_o_Solver, report it)"}));
                position = front.columnCount + static_cast<std::int32_t>(searchFrom - front.rows.begin());
            }
            front.at(position, j) += termOf(k, static_cast<std::size_t>(row), column);
        }
    }
}

void ShiftedMatrixSource::diagonal(std::int32_t supernode, std::span<double> values) const
{
    const auto begins = m_a.columnBegins();
    const auto ends = m_a.columnEnds();
    const auto first = static_cast<std::size_t>(m_symbolic.firstColumn(supernode));
    for (std::size_t j = 0; j < values.size(); ++j)
    {
        // The diagonal term of a column is its first, when it is stored (the rows of a column ascend).
        const std::size_t column = first + j;
        const auto begin = static_cast<std::size_t>(begins[column]);
        const bool hasDiagonal = begin < static_cast<std::size_t>(ends[column]) &&
                                 static_cast<std::size_t>(m_a.rowIndices()[begin]) == column;
        values[j] = hasDiagonal ? termOf(begin, column, column) : 0.0;
    }
}

} // namespace oos::linalg
